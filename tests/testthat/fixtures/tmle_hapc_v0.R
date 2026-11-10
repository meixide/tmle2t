## TMLE longitudinal de dos tiempos para reglas dinámicas, con hapc como único learner
## (sin ltmle ni SuperLearner).
##
## Nodos, en orden temporal (los mismos que se pasaban a ltmle):
##   W  : covariables basales (sexo + V1)
##   C2 : 1 = sigue observado en V2        A1 : tratamiento observado en V2
##   L2 : covariables de V2
##   C3 : 1 = sigue observado en V3        A2 : tratamiento observado en V3
##   Y  : desenlace binario en V3
## Para cada regla d = (a1, a2), con a2 función de W y L2:
##   g:  P(C2=1|W), P(A1=1|W, C2=1), P(C3=1|W,A1,L2, C2=1), P(A2=1|W,A1,L2, C3=1)
##   Q2 = E[Y | W, A1, L2, A2] (con C3=1), predicho en (A1, A2) = (a1, a2)
##   Q1 = E[Q2* | W, A1] (con C2=1), predicho en A1 = a1
## Fluctuaciones logísticas con intercepto y pesos 1/g acumulada (como ltmle), g acotada
## por abajo en G_MIN. Varianza por la curva de influencia, contraste entre reglas incluido.
##
## `learner(X, Y, nuevos)` ajusta P(Y=1|X) (Y en [0,1]) y devuelve una lista de predicciones,
## una por cada matriz de `nuevos`. Así cada regresión se ajusta UNA vez y predice bajo
## las dos reglas a la vez.

G_MIN <- 0.01      # cota inferior de la g acumulada (gbounds de ltmle)
Q_LIM <- 1e-4      # Q se acota a [Q_LIM, 1 - Q_LIM] antes del logit

## ---- learners ------------------------------------------------------------------------
learner_glm <- function(X, Y, nuevos) {   # para validar contra ltmle(SL.library = "glm")
  d <- data.frame(Y = Y, X)
  f <- suppressWarnings(glm(Y ~ ., data = d, family = quasibinomial()))
  lapply(nuevos, \(N) as.numeric(predict(f, newdata = data.frame(N), type = "response")))
}

.tmle_log <- new.env(); .tmle_log$ajustes <- list()

learner_hapc <- function(X, Y, nuevos, max_degree = 2L, npc_pot = 0.7, nfolds = 5L,
                         log_lambda_min = -8, log_lambda_max = -1, grid_length = 15L,
                         extend_grid = 3L, etiqueta = "") {
  X <- as.matrix(X); storage.mode(X) <- "double"
  cons <- apply(X, 2, \(x) length(unique(x)) <= 1)        # columnas constantes fuera
  X <- X[, !cons, drop = FALSE]
  nuevos <- lapply(nuevos, \(N) { N <- as.matrix(N)[, !cons, drop = FALSE]; storage.mode(N) <- "double"; N })
  if (sd(Y) < 1e-12 || ncol(X) == 0) return(lapply(nuevos, \(N) rep(mean(Y), nrow(N))))
  todos <- do.call(rbind, nuevos)
  t0 <- Sys.time()
  ## si el ajuste falla (p. ej. glmnet sin converger con etiquetas casi deterministas), se usa
  ## la media y se anota como error_media en el diagnóstico, en vez de abortar la ejecución
  cv <- tryCatch(withCallingHandlers(
    hapc::cv.hapc(X, Y, family = "binomial", norm = "1", max_degree = max_degree,
                  npcs = max(1L, floor(nrow(X)^npc_pot)), nfolds = nfolds,
                  log_lambda_min = log_lambda_min, log_lambda_max = log_lambda_max,
                  grid_length = grid_length, extend_grid = extend_grid, predict = todos),
    warning = function(w) if (grepl("Non-binary labels", conditionMessage(w))) invokeRestart("muffleWarning")),
    error = function(e) list(best_lambda = NA_real_, lambda_position = "error_media", n_extend = NA_integer_,
                             predictions = rep(mean(Y), nrow(todos))))
  .tmle_log$ajustes[[length(.tmle_log$ajustes) + 1]] <- data.frame(
    modelo = etiqueta, n = nrow(X), p = ncol(X), lambda = cv$best_lambda,
    posicion = cv$lambda_position, ampliaciones = cv$n_extend, edf = NA_real_, pen_trat = NA_real_, media_Y = mean(Y),
    segundos = round(as.numeric(Sys.time() - t0, units = "secs")))
  trozos <- rep(seq_along(nuevos), vapply(nuevos, nrow, 1L))
  unname(split(as.numeric(cv$predictions), trozos))
}
diagnostico_hapc <- function() do.call(rbind, .tmle_log$ajustes)

## Learner intermedio entre glm (lineal) y hapc: glm con splines penalizados (mgcv, REML) e
## interacciones tratamiento x LDL. Las columnas con >= 10 valores distintos entran como
## s(x, k = 5) con select = TRUE, así que cada spline puede encogerse hasta lo lineal o hasta
## desaparecer (importa en los modelos de tratamiento, con pocos inicios). El resto, lineal.
## Interacciones lineales de cada columna de tratamiento (A1, A2) con cada columna de LDL
## (el efecto puede depender del nivel de LDL). Si gam falla, se usa glm y se anota fallo_glm.
## Diagnóstico en diagnostico_hapc(): posicion = "gam" o "fallo_glm", edf = grados de libertad.
learner_gam <- function(X, Y, nuevos, k = 5L, trat = "^A[0-9]+$", modif = "ldl", etiqueta = "") {
  X <- as.data.frame(X)
  cons <- vapply(X, \(x) length(unique(x)) <= 1, TRUE)
  X <- X[, !cons, drop = FALSE]
  nuevos <- lapply(nuevos, \(N) as.data.frame(N)[, names(X), drop = FALSE])
  if (sd(Y) < 1e-12 || ncol(X) == 0) return(lapply(nuevos, \(N) rep(mean(Y), nrow(N))))
  cont <- vapply(X, \(x) length(unique(x)) >= 10, TRUE)
  ta <- names(X)[grepl(trat, names(X))]
  md <- names(X)[grepl(modif, names(X)) & cont]
  terminos <- c(sprintf("s(%s, k = %d, bs = \"cr\")", names(X)[cont], k), names(X)[!cont],
                if (length(ta) && length(md)) as.vector(outer(ta, md, paste, sep = ":")))
  f <- reformulate(terminos, response = "Y")
  d <- data.frame(Y = Y, X)
  t0 <- Sys.time()
  m <- tryCatch(suppressWarnings(mgcv::gam(f, data = d, family = quasibinomial(), method = "REML",
                                           select = TRUE)),
                error = function(e) NULL)
  pos <- if (is.null(m)) "fallo_glm" else "gam"
  if (is.null(m)) m <- suppressWarnings(glm(Y ~ ., data = d, family = quasibinomial()))
  .tmle_log$ajustes[[length(.tmle_log$ajustes) + 1]] <- data.frame(
    modelo = etiqueta, n = nrow(X), p = ncol(X), lambda = NA_real_, posicion = pos,
    ampliaciones = NA_integer_, edf = if (pos == "gam") round(sum(m$edf), 1) else NA_real_, pen_trat = NA_real_,
    media_Y = mean(Y), segundos = round(as.numeric(Sys.time() - t0, units = "secs")))
  lapply(nuevos, \(N) as.numeric(suppressWarnings(predict(m, newdata = N, type = "response"))))
}

## Variante de learner_hapc para los tratamientos raros. En el núcleo HAL, una columna binaria
## rara vive en componentes de varianza pequeña, que el lasso sobre
## U diag(d) penaliza mucho: Q acaba ignorando el tratamiento y g2 infraestima la continuación
## Aquí las columnas de tratamiento (trat) salen del núcleo y entran aparte,
## sin penalizar (glmnet con penalty.factor = pen_trat = 0), junto a las componentes del núcleo
## de las demás covariables. Hace falta 0 de verdad: con un tratamiento raro el gradiente de su
## coeficiente es del orden de la prevalencia por el efecto, así que incluso un factor
## 0,1 lo deja en 0. Con una separación casi perfecta (p. ej. A1 -> A2 sin estratificar) glmnet
## no converge y devuelve un modelo vacío; entonces se reintenta con 0,01, 0,03, 0,1, 0,3 y 1, y
## se anota el factor usado en la columna `pen_trat` del diagnóstico. El efecto del tratamiento
## queda aditivo en el logit, como en glm; la parte de las covariables es la de hapc. Misma CV
## (5 folds, semilla de folds 12345, como cv.hapc), misma rejilla de lambda que learner_hapc y la
## misma ampliación cuando el óptimo cae en un borde (extend_grid = 3; hacia arriba, hasta
## lambda_max, el modelo sin componentes). Usa funciones internas de hapc 2.7.1
## (.hapc_kernel_basis, .hapc_basis_xtilde, .hapc_basis_predictor).
learner_hapc_trat <- function(X, Y, nuevos, trat = "^A[0-9]+$", pen_trat = 0, max_degree = 2L, npc_pot = 0.7,
                              nfolds = 5L, log_lambda_min = -8, log_lambda_max = -1,
                              grid_length = 15L, extend_grid = 3L, etiqueta = "") {
  X <- as.matrix(X); storage.mode(X) <- "double"
  cons <- apply(X, 2, \(x) length(unique(x)) <= 1)
  X <- X[, !cons, drop = FALSE]; rownames(X) <- NULL   # el diseño de glmnet va sin nombres
  nuevos <- lapply(nuevos, \(N) { N <- as.matrix(N)[, colnames(X), drop = FALSE]; storage.mode(N) <- "double"; rownames(N) <- NULL; N })
  es_t <- grepl(trat, colnames(X))
  if (!any(es_t)) return(learner_hapc(X, Y, nuevos, max_degree = max_degree, npc_pot = npc_pot,
                                      nfolds = nfolds, log_lambda_min = log_lambda_min,
                                      log_lambda_max = log_lambda_max, grid_length = grid_length,
                                      extend_grid = extend_grid, etiqueta = etiqueta))
  if (sd(Y) < 1e-12 || all(es_t)) return(learner_glm(X, Y, nuevos))
  ns <- asNamespace("hapc")
  base_f <- get(".hapc_kernel_basis", ns); xt_f <- get(".hapc_basis_xtilde", ns)
  pred_f <- get(".hapc_basis_predictor", ns)
  npcs <- max(1L, floor(nrow(X)^npc_pot))
  lambdas <- exp(seq(log_lambda_min, log_lambda_max, length.out = grid_length))
  diseno <- function(Xc, Tt) { b <- base_f(Xc, max_degree, npcs, TRUE); list(base = b, Z = unname(cbind(xt_f(b), Tt))) }
  lasso <- function(Z, q, lams, pf = pen_trat) {
    f <- suppressWarnings(glmnet::glmnet(
      Z, cbind(1 - q, q), family = "binomial", alpha = 1, lambda = sort(lams, decreasing = TRUE),
      penalty.factor = c(rep(1, ncol(Z) - sum(es_t)), rep(pf, sum(es_t))),
      intercept = TRUE, standardize = FALSE))
    if (length(f$lambda) < length(lams) && pf < 1) {
      sig <- c(0.01, 0.03, 0.1, 0.3, 1); lasso(Z, q, lams, sig[sig > pf][1])
    } else { attr(f, "pf") <- pf; f }
  }
  t0 <- Sys.time()
  ## CV: mismos folds que cv.hapc (bloques barajados con la semilla 12345). Cada fold guarda su
  ## diseño, así que ampliar la rejilla solo reajusta glmnet.
  n <- nrow(X); tam <- n %/% nfolds
  folds <- pmin(((seq_len(n) - 1L) %/% tam) + 1L, nfolds)
  set.seed(12345L); folds <- sample(folds)
  fd <- lapply(seq_len(nfolds), function(k) {
    tr <- folds != k; te <- !tr
    D <- diseno(X[tr, !es_t, drop = FALSE], X[tr, es_t, drop = FALSE])
    list(Z = D$Z, q = Y[tr], q_te = Y[te],
         Zte = unname(cbind(pred_f(D$base, X[te, !es_t, drop = FALSE]), X[te, es_t, drop = FALSE])))
  })
  cv_dev <- function(lams) rowMeans(vapply(fd, function(f) {
    m <- lasso(f$Z, f$q, lams)
    p <- pmin(pmax(predict(m, f$Zte, s = lams, type = "response"), 1e-15), 1 - 1e-15)
    colMeans(-(f$q_te * log(p) + (1 - f$q_te) * log(1 - p)))
  }, numeric(length(lams))))
  ## lambda_max: el menor lambda con todas las componentes a 0 (modelo con solo intercepto y
  ## tratamiento). Gradiente de la pérdida media en ese ajuste, con el reescalado de
  ## penalty.factor de glmnet (suman el número de columnas).
  k_pc <- ncol(fd[[1]]$Z) - sum(es_t)
  lambda_max <- max(vapply(fd, function(f) {
    Tt <- f$Z[, -seq_len(k_pc), drop = FALSE]
    r <- f$q - suppressWarnings(glm.fit(cbind(1, Tt), f$q, family = quasibinomial()))$fitted.values
    max(abs(crossprod(f$Z[, seq_len(k_pc), drop = FALSE], r))) / length(r) / (ncol(f$Z) / k_pc)
  }, numeric(1)))
  dev <- cv_dev(lambdas)
  ## ampliación de la rejilla en el borde donde cae el óptimo, como cv.hapc(extend_grid): hacia
  ## abajo, otros grid_length puntos; hacia arriba, sin pasar de lambda_max
  L0 <- length(lambdas); paso <- log(lambdas[2]) - log(lambdas[1]); n_amp <- 0L
  while (n_amp < extend_grid) {
    b <- which.min(dev); L <- length(lambdas)
    if (b == 1L) {
      extra <- exp(log(lambdas[1]) - paso * rev(seq_len(L0)))
      dev <- c(cv_dev(extra), dev); lambdas <- c(extra, lambdas)
    } else if (b == L && lambdas[L] < lambda_max) {
      extra <- exp(log(lambdas[L]) + paso * seq_len(L0))
      extra <- c(extra[extra < lambda_max], lambda_max)
      dev <- c(dev, cv_dev(extra)); lambdas <- c(lambdas, extra)
    } else break
    n_amp <- n_amp + 1L
  }
  b <- which.min(dev); L <- length(lambdas)
  D <- diseno(X[, !es_t, drop = FALSE], X[, es_t, drop = FALSE])
  f <- lasso(D$Z, Y, lambdas[lambdas >= lambdas[b]])
  .tmle_log$ajustes[[length(.tmle_log$ajustes) + 1]] <- data.frame(
    modelo = etiqueta, n = n, p = ncol(X), lambda = lambdas[b],
    posicion = if (lambdas[b] >= lambda_max * (1 - 1e-8)) "null_model" else
      if (b == 1) "lower_edge" else if (b == L) "upper_edge" else "interior",
    ampliaciones = n_amp, edf = NA_real_, pen_trat = attr(f, "pf"), media_Y = mean(Y),
    segundos = round(as.numeric(Sys.time() - t0, units = "secs")))
  lapply(nuevos, \(N) as.numeric(predict(f, unname(cbind(pred_f(D$base, N[, !es_t, drop = FALSE]), N[, es_t, drop = FALSE])),
                                         s = lambdas[b], type = "response")))
}

## ---- TMLE -------------------------------------------------------------------------------
## datos: data.frame con columnas W, C2 (0/1, 1 = observado), A1, L2, C3, A2, Y
##        (NA permitido después de la censura).
## reglas: lista con nombre de funciones function(datos) -> matriz n x 2 (a1, a2); a2 puede
##        depender de L2 (se evalúa donde L2 se observa). Una regla con dos argumentos,
##        function(datos, g), recibe además el tratamiento estimado, para reglas realistas:
##          g$g1        P(A1 = 1 | W), longitud n;
##          g$g2(a1)    P(A2 = 1 | W, A1 = a1, L2), longitud n (NA donde no hay V2).
##        Ver regla_umbral().
## Los modelos de g y Q2 se ajustan una vez y se predicen en las cuatro combinaciones de
## (a1, a2); cada regla solo añade un ajuste de Q1.
tmle_2t <- function(datos, W, L2, reglas, learner = learner_hapc, g_min = G_MIN, g2_por_A1 = FALSE) {
  n <- nrow(datos)
  c2 <- datos$C2 == 1
  c3 <- c2 & datos$C3 == 1
  stopifnot(!anyNA(datos[, W]), !anyNA(datos$A1[c2]), !anyNA(datos[c2, L2]),
            !anyNA(datos$A2[c3]), !anyNA(datos$Y[c3]))
  set_a <- function(d, a1, a2 = NULL) { d$A1 <- a1; if (!is.null(a2)) d$A2 <- a2; d }
  vW <- W; v1 <- c(W, "A1"); v2 <- c(W, "A1", L2); v2a <- c(v2, "A2")
  et <- \(s) if ("etiqueta" %in% names(formals(learner))) list(etiqueta = s) else list()
  fit <- function(X, Y, nuevos, s) do.call(learner, c(list(X, Y, nuevos), et(s)))
  en_c2 <- function(x) { v <- rep(NA_real_, n); v[c2] <- x; v }   # predicción en C2 = 1 -> longitud n
  elige <- function(a, p1, p0) ifelse(a == 1, p1, p0)               # predicción en el a de cada fila

  ## --- g: censura y tratamiento (cada modelo una vez; predicción en A1 = 1 y A1 = 0) -----
  gC2 <- fit(datos[, vW, drop = FALSE], as.numeric(c2), list(datos[, vW, drop = FALSE]), "C2")[[1]]
  pA1 <- fit(datos[c2, vW, drop = FALSE], datos$A1[c2], list(datos[, vW, drop = FALSE]), "A1")[[1]]
  h2 <- datos[c2, v2, drop = FALSE]
  nuevos_c3 <- list(set_a(h2, 1), set_a(h2, 0))
  gC3 <- lapply(fit(datos[c2, v2, drop = FALSE], as.numeric(c3[c2]), nuevos_c3, "C3"), en_c2)
  if (g2_por_A1) {
    ## g2 por estratos de A1: con A1 = 1 la continuación es casi determinista y se usa la media
    ## observada; con A1 = 0, el learner sin la columna A1
    s0 <- c3 & datos$A1 %in% 0; s1 <- c3 & datos$A1 %in% 1; v2s <- setdiff(v2, "A1")
    p0 <- en_c2(fit(datos[s0, v2s, drop = FALSE], datos$A2[s0], list(h2[, v2s, drop = FALSE]), "A2_A1=0")[[1]])
    p1 <- en_c2(rep(if (any(s1)) mean(datos$A2[s1]) else 1, sum(c2)))
    pA2 <- list(p1, p0)
  } else {
    pA2 <- lapply(fit(datos[c3, v2, drop = FALSE], datos$A2[c3], nuevos_c3, "A2"), en_c2)
  }

  g_est <- list(g1 = pA1, g2 = function(a1) elige(a1, pA2[[1]], pA2[[2]]))
  A <- lapply(reglas, \(r) if (length(formals(r)) >= 2) r(datos, g_est) else r(datos))

  ## --- Q2 = E[Y | W, A1, L2, A2]: una vez, predicho en (a1, a2) = 11, 10, 01, 00 ----------
  h2a <- datos[c2, v2a, drop = FALSE]
  Q2_ab <- lapply(fit(datos[c3, v2a, drop = FALSE], datos$Y[c3],
                      list(set_a(h2a, 1, 1), set_a(h2a, 1, 0), set_a(h2a, 0, 1), set_a(h2a, 0, 0)), "Q2"),
                  en_c2)

  res <- lapply(seq_along(reglas), function(r) {
    a1 <- A[[r]][, 1]; a2 <- A[[r]][, 2]
    ## g acumulada en t = 1 (C2, A1) y en t = 2 (C3, A2), con la cota de ltmle
    g1 <- gC2 * ifelse(a1 == 1, pA1, 1 - pA1)
    pC3_r <- elige(a1, gC3[[1]], gC3[[2]]); pA2_r <- elige(a1, pA2[[1]], pA2[[2]])
    g2 <- rep(NA_real_, n)
    g2[c2] <- (g1 * pC3_r * ifelse(a2 == 1, pA2_r, 1 - pA2_r))[c2]
    g1b <- pmax(g1, g_min); g2b <- pmax(g2, g_min)
    sigue1 <- c2 & datos$A1 == a1                       # observado y siguiendo la regla en t = 1
    sigue2 <- c3 & sigue1 & datos$A2 == a2               # ... y en t = 2
    sigue1[is.na(sigue1)] <- FALSE; sigue2[is.na(sigue2)] <- FALSE

    ## --- paso 2: fluctuación de Q2 con pesos 1/g2 en quienes siguen la regla ------------
    Q2_r <- elige(a1, elige(a2, Q2_ab[[1]], Q2_ab[[2]]), elige(a2, Q2_ab[[3]], Q2_ab[[4]]))
    q2 <- rep(NA_real_, n); q2[c2] <- pmin(pmax(Q2_r[c2], Q_LIM), 1 - Q_LIM)
    e2 <- suppressWarnings(glm(datos$Y[sigue2] ~ 1, offset = qlogis(q2[sigue2]),
                               weights = 1 / g2b[sigue2], family = quasibinomial()))$coef
    q2s <- plogis(qlogis(q2) + e2)                       # Q2* en (a1, a2), para C2 = 1

    ## --- paso 1: Q1 = E[Q2* | W, A1] (etiquetas blandas), una vez por regla ------------
    Q1 <- fit(datos[c2, v1, drop = FALSE], q2s[c2],
              list(set_a(datos, a1)[, v1, drop = FALSE]), paste0("Q1_", names(reglas)[r]))[[1]]
    q1 <- pmin(pmax(Q1, Q_LIM), 1 - Q_LIM)
    e1 <- suppressWarnings(glm(q2s[sigue1] ~ 1, offset = qlogis(q1[sigue1]),
                               weights = 1 / g1b[sigue1], family = quasibinomial()))$coef
    q1s <- plogis(qlogis(q1) + e1)

    psi <- mean(q1s)
    ic <- q1s - psi
    ic[sigue1] <- ic[sigue1] + (q2s[sigue1] - q1s[sigue1]) / g1b[sigue1]
    ic[sigue2] <- ic[sigue2] + (datos$Y[sigue2] - q2s[sigue2]) / g2b[sigue2]
    list(psi = psi, ic = ic, eps = c(e2, e1), plugin = mean(q1),
         cambios = attr(A[[r]], "cambios"),
         sigue = sum(sigue2), g_trunc = mean(g2[c2] < g_min, na.rm = TRUE),
         g_cuantiles = quantile(g2[sigue2], c(0, .01, .05, .5), na.rm = TRUE))
  })
  names(res) <- names(reglas)

  ic_ate <- res[[1]]$ic - res[[2]]$ic
  est <- c(sapply(res, `[[`, "psi"), ATE = res[[1]]$psi - res[[2]]$psi)
  se <- c(sapply(res, \(x) sd(x$ic)), sd(ic_ate)) / sqrt(n)
  resumen <- data.frame(estimador = names(est), estimacion = est, se = se,
                        inf95 = est - qnorm(.975) * se, sup95 = est + qnorm(.975) * se,
                        row.names = NULL)
  list(resumen = resumen, por_regla = res)
}

## ---- reglas de umbral, puras o realistas ------------------------------------------------
## d_theta: empezar en la primera visita con x >= theta y mantener (x1 en V1, x2 en V2).
## Con alpha > 0, regla realista d^alpha_theta: en cada visita se sigue d_theta salvo donde la
## acción que pide tiene probabilidad estimada g(acción | historia) < alpha; ahí se hace la
## contraria (en la práctica: no empezar donde casi nadie empieza). Así g(d | h) >= alpha en
## cada visita y el estimando queda identificado, a cambio de depender de g_n: se estima
## psi(d^alpha_{theta, g_n}) tratando la regla como fija (sin propagar la incertidumbre de g_n).
## attr "cambios": cuántas personas cambian de acción por alpha en V2 (A1) y en V3 (A2).
regla_umbral <- function(x1, x2, theta, alpha = 0) function(d, g) {
  realista <- function(a, p) { pa <- ifelse(a == 1, p, 1 - p); ifelse(!is.na(pa) & pa < alpha, 1L - a, a) }
  d1 <- as.integer(d[[x1]] >= theta)
  a1 <- if (alpha > 0) realista(d1, g$g1) else d1
  d2 <- as.integer(a1 == 1 | (!is.na(d[[x2]]) & d[[x2]] >= theta))
  a2 <- if (alpha > 0) realista(d2, g$g2(a1)) else d2
  structure(cbind(a1, a2), cambios = c(V2 = sum(a1 != d1), V3 = sum(a2 != d2 & !is.na(d[[x2]]))))
}

## ---- MSM sobre el umbral: proyección de las estimaciones de cada regla --------------------
## Modelo de trabajo logit psi(theta) = b0 + b1 (theta - centro) / escala, ajustado a las
## estimaciones TMLE de cada regla con pesos h(theta) (uniformes por defecto). Es la
## proyección del vector (psi_theta) sobre el modelo: si el modelo es falso, beta sigue siendo
## un parámetro bien definido (el mejor ajuste en ese sentido). Su función de influencia es
##   IC_beta = M^{-1} sum_k h_k x_k IC_k,   M = sum_k h_k m_k (1 - m_k) x_k x_k'.
## OJO: proyectar no identifica nada nuevo. Si una regla no tiene soporte, beta hereda el
## problema; para eso, aplicarlo a reglas realistas (alpha > 0).
## fit: salida de tmle_2t; reglas: nombres (en fit$por_regla) de las reglas de la familia, en el
## orden de theta.
msm_theta <- function(fit, reglas, theta, h = rep(1, length(theta)), centro = max(theta), escala = 10) {
  psi <- sapply(fit$por_regla[reglas], `[[`, "psi")
  IC  <- sapply(fit$por_regla[reglas], `[[`, "ic")              # n x K
  n <- nrow(IC)
  X <- cbind(1, (theta - centro) / escala)
  b <- suppressWarnings(glm.fit(X, psi, weights = h, family = quasibinomial()))$coefficients
  m <- as.numeric(plogis(X %*% b))
  M <- crossprod(X * (h * m * (1 - m)), X)
  ic_b <- IC %*% (X * h) %*% solve(M)                          # n x 2
  se_b <- sqrt(colSums(ic_b^2)) / n
  z <- qnorm(.975)
  coef <- data.frame(parametro = c("b0 (logit en theta = centro)", sprintf("b1 (por %g mg/dL)", escala)),
                     estimacion = b, se = se_b, inf95 = b - z * se_b, sup95 = b + z * se_b,
                     p = 2 * pnorm(-abs(b / se_b)), row.names = NULL)
  ## curva ajustada con IC por el método delta, junto a las estimaciones de cada regla
  ic_m <- (ic_b %*% t(X)) * rep(m * (1 - m), each = n)
  se_m <- sqrt(colSums(ic_m^2)) / n
  se_psi <- sqrt(colSums(IC^2)) / n
  curva <- data.frame(theta = theta, psi = psi, se_psi = se_psi, msm = m,
                      msm_inf95 = m - z * se_m, msm_sup95 = m + z * se_m, row.names = NULL)
  list(coef = coef, curva = curva, ic = ic_b, centro = centro, escala = escala)
}

## ---- IPSI de odds (Kennedy 2019) solo donde LDL >= theta ----------------------------------
## En la visita t, quien es elegible (elig_t, p. ej. LDL_t >= theta) pasa a empezar con
##   q_t = delta g_t / (delta g_t + 1 - g_t)     (odds de empezar multiplicadas por delta);
## el resto sigue su curso natural (q_t = g_t). La censura se interviene a C = 1.
## Los pesos q/g valen delta/(delta g + 1 - g) <= delta si A = 1 y 1/(delta g + 1 - g) <= 1 si
## A = 0: no hace falta positividad del tratamiento.
## Estimador one-step con la función de influencia eficiente. Mismo orden de nodos que tmle_2t
## (C antes de A). Como q depende de g, se añade en cada t el término
##   w_{t-1} (C_t / pi_t) dq/dg (A_t - g_t) (Q_t(1) - Q_t(0)),  dq/dg = delta / (delta g + 1 - g)^2;
## con delta = 1 (curso natural) el estimador se reduce al AIPW con IPCW.
## Cada delta solo reajusta Q1; los modelos de g, censura y Q2 se ajustan una vez.
## Con por_tratado = TRUE estima además T(delta) = P(en tratamiento en V3 bajo la intervención)
## y el efecto por persona tratada tau = (psi(delta) - psi(1)) / (T(delta) - T(1)): el cambio en
## el riesgo por cada persona adicional en tratamiento en V3. T usa los mismos g y censura; su
## Q2 es conocido (Q2(a) = a), así que solo añade un ajuste de Q1 por delta. IC de tau por el
## método delta con las funciones de influencia de psi y T.
ipsi_2t <- function(datos, W, L2, elig1, elig2, deltas = c(1, 2, 5), learner = learner_hapc,
                    c_min = 0.01, por_tratado = TRUE, g2_por_A1 = FALSE) {
  stopifnot(1 %in% deltas, all(deltas >= 1))
  n <- nrow(datos)
  c2 <- datos$C2 == 1
  c3 <- c2 & datos$C3 == 1
  stopifnot(!anyNA(datos[, W]), !anyNA(datos$A1[c2]), !anyNA(datos[c2, L2]),
            !anyNA(datos$A2[c3]), !anyNA(datos$Y[c3]), !anyNA(elig1))
  elig2 <- !is.na(elig2) & elig2
  set_a <- function(d, col, a) { d[[col]] <- a; d }
  vW <- W; v1 <- c(W, "A1"); v2 <- c(W, "A1", L2); v2a <- c(v2, "A2")
  et <- \(s) if ("etiqueta" %in% names(formals(learner))) list(etiqueta = s) else list()
  fit <- function(X, Y, nuevos, s) do.call(learner, c(list(X, Y, nuevos), et(s)))
  vacio <- rep(NA_real_, n)

  ## --- censura, tratamiento y Q2 (una vez para todos los delta) ---------------------------
  pC2 <- pmax(fit(datos[, vW, drop = FALSE], as.numeric(c2), list(datos[, vW, drop = FALSE]), "C2")[[1]], c_min)
  g1  <- fit(datos[c2, vW, drop = FALSE], datos$A1[c2], list(datos[, vW, drop = FALSE]), "A1")[[1]]
  pC3 <- vacio; pC3[c2] <- pmax(fit(datos[c2, v2, drop = FALSE], as.numeric(c3[c2]),
                                    list(datos[c2, v2, drop = FALSE]), "C3")[[1]], c_min)
  g2  <- vacio
  if (g2_por_A1) {   # como en tmle_2t: media con A1 = 1, learner sin A1 con A1 = 0
    s0 <- c3 & datos$A1 %in% 0; s1 <- c3 & datos$A1 %in% 1; v2s <- setdiff(v2, "A1")
    g2[c2] <- fit(datos[s0, v2s, drop = FALSE], datos$A2[s0], list(datos[c2, v2s, drop = FALSE]), "A2_A1=0")[[1]]
    g2[c2 & datos$A1 %in% 1] <- if (any(s1)) mean(datos$A2[s1]) else 1
  } else {
    g2[c2] <- fit(datos[c3, v2, drop = FALSE], datos$A2[c3], list(datos[c2, v2, drop = FALSE]), "A2")[[1]]
  }
  h2 <- datos[c2, v2a, drop = FALSE]; h2$A2 <- 0
  q2fit <- fit(datos[c3, v2a, drop = FALSE], datos$Y[c3],
               list(set_a(h2, "A2", 1), set_a(h2, "A2", 0)), "Q2")
  Q2_1 <- vacio; Q2_1[c2] <- q2fit[[1]]
  Q2_0 <- vacio; Q2_0[c2] <- q2fit[[2]]

  qf    <- function(g, d, e) ifelse(e, d * g / (d * g + 1 - g), g)
  dqf   <- function(g, d, e) ifelse(e, d / (d * g + 1 - g)^2, 1)
  razon <- function(a, g, d, e) ifelse(e, ifelse(a == 1, d, 1) / (d * g + 1 - g), 1)
  A1 <- ifelse(c2, datos$A1, 0); A2 <- ifelse(c3, datos$A2, 0); Y <- ifelse(c3, datos$Y, 0)

  res <- lapply(deltas, function(d) {
    q2  <- qf(g2, d, elig2)
    Qq2 <- q2 * Q2_1 + (1 - q2) * Q2_0                   # E[Y | H2] bajo la intervención en t = 2
    h1 <- datos[, v1, drop = FALSE]
    q1fit <- fit(datos[c2, v1, drop = FALSE], Qq2[c2],
                 list(set_a(h1, "A1", 1), set_a(h1, "A1", 0)), paste0("Q1_d", d))
    Q1_1 <- q1fit[[1]]; Q1_0 <- q1fit[[2]]
    q1  <- qf(g1, d, elig1)
    Qq1 <- q1 * Q1_1 + (1 - q1) * Q1_0

    w1 <- ifelse(c2, razon(A1, g1, d, elig1) / pC2, 0)  # peso acumulado hasta A1
    w2 <- ifelse(c3, w1 * razon(A2, g2, d, elig2) / pC3, 0)
    t1_g <- ifelse(c2, dqf(g1, d, elig1) * (A1 - g1) * (Q1_1 - Q1_0) / pC2, 0)
    t1_Q <- ifelse(c2, w1 * (Qq2 - ifelse(A1 == 1, Q1_1, Q1_0)), 0)
    t2_g <- ifelse(c3, w1 * dqf(g2, d, elig2) * (A2 - g2) * (Q2_1 - Q2_0) / pC3, 0)
    t2_Q <- ifelse(c3, w2 * (Y - ifelse(A2 == 1, Q2_1, Q2_0)), 0)
    phi <- Qq1 + t1_g + t1_Q + t2_g + t2_Q

    ## --- T(delta): mismo esquema con Y = A2 y Q2(a) = a, luego E[A2 | H2] bajo q2 es q2 -----
    phiT <- rep(NA_real_, n)
    if (por_tratado) {
      ## por estratos de A1: con A1 = 1, q2 está pegado a 1 y A1 separa casi perfectamente;
      ## allí basta la media (son pocos). Con A1 = 0, hapc sobre W.
      s0 <- c2 & datos$A1 %in% 0; s1 <- c2 & datos$A1 %in% 1
      T1_0 <- fit(datos[s0, vW, drop = FALSE], q2[s0], list(datos[, vW, drop = FALSE]),
                  paste0("T1_d", d))[[1]]
      T1_1 <- rep(if (any(s1)) mean(q2[s1]) else 1, n)
      Tq1 <- q1 * T1_1 + (1 - q1) * T1_0
      phiT <- Tq1 +
        ifelse(c2, dqf(g1, d, elig1) * (A1 - g1) * (T1_1 - T1_0) / pC2, 0) +
        ifelse(c2, w1 * (q2 - ifelse(A1 == 1, T1_1, T1_0)), 0) +
        ifelse(c3, w1 * dqf(g2, d, elig2) * (A2 - g2) / pC3, 0)
    }
    list(psi = mean(phi), ic = phi - mean(phi), plugin = mean(Qq1),
         trat = mean(phiT), ic_trat = phiT - mean(phiT),
         max_peso = max(w2), n_efectivo = sum(w2)^2 / sum(w2^2),
         p_inicio_V2 = c(natural = mean(g1[elig1]), intervencion = mean(q1[elig1])),
         p_inicio_V3 = c(natural = mean(g2[c2 & elig2 & A1 == 0]),
                         intervencion = mean(q2[c2 & elig2 & A1 == 0])))
  })
  names(res) <- paste0("delta", deltas)
  nat <- res[[which(deltas == 1)]]
  resumen <- do.call(rbind, lapply(seq_along(deltas), function(k) {
    r <- res[[k]]; dif <- r$ic - nat$ic
    data.frame(delta = deltas[k], psi = r$psi, se = sd(r$ic) / sqrt(n),
               dif_natural = r$psi - nat$psi, se_dif = sd(dif) / sqrt(n),
               plugin = r$plugin, max_peso = r$max_peso, n_efectivo = r$n_efectivo,
               inicio_V2 = r$p_inicio_V2[["intervencion"]], inicio_V3 = r$p_inicio_V3[["intervencion"]],
               trat_V3 = r$trat, dif_trat = r$trat - nat$trat,
               se_dif_trat = sd(r$ic_trat - nat$ic_trat) / sqrt(n))
  }))
  ## efecto por persona tratada (no definido con delta = 1)
  resumen$tau <- resumen$se_tau <- NA_real_
  if (por_tratado) for (k in which(deltas != 1)) {
    r <- res[[k]]; dT <- r$trat - nat$trat; tau <- (r$psi - nat$psi) / dT
    ic_tau <- ((r$ic - nat$ic) - tau * (r$ic_trat - nat$ic_trat)) / dT
    resumen$tau[k] <- tau; resumen$se_tau[k] <- sd(ic_tau) / sqrt(n)
  }
  resumen$tau_inf95 <- resumen$tau - qnorm(.975) * resumen$se_tau
  resumen$tau_sup95 <- resumen$tau + qnorm(.975) * resumen$se_tau
  resumen$inf95 <- resumen$psi - qnorm(.975) * resumen$se
  resumen$sup95 <- resumen$psi + qnorm(.975) * resumen$se
  resumen$dif_inf95 <- resumen$dif_natural - qnorm(.975) * resumen$se_dif
  resumen$dif_sup95 <- resumen$dif_natural + qnorm(.975) * resumen$se_dif
  list(resumen = resumen, por_delta = res)
}

## ---- Modified treatment policy con tratamiento continuo (LMTP; Díaz et al. 2023) ----------
## Orden de nodos distinto del de tmle_2t / ipsi_2t: el tratamiento se mide en la visita y la
## censura es si se acude a la siguiente (p. ej. urato de V1 -> ¿acude a V2?):
##   W -> A1 -> C2 -> L2 -> A2 -> C3 -> Y,   A1 siempre observado, L2 y A2 solo si C2 = 1.
## Intervención: d_t(a, h) = desplazar(a, h, delta), aplicada al valor natural bajo la historia
## intervenida; la censura se elimina. delta = 0 debe ser el curso natural (desplazar = identidad).
## Estimador one-step con la función de influencia eficiente:
##   phi = Q1(W, d(A1)) + w1 (Q2^d - Q1(W, A1)) + w2 (Y - Q2(H2, A2)),
##   Q2^d = Q2(H2, d(A2)),  Q1 = E[Q2^d | W, A1, C2 = 1],
##   w1 = r1 C2 / pi2,  w2 = w1 r2 C3 / pi3,  r_t = g_t(d^-1(a) | h) |Jac| / g_t(a | h).
## r_t se estima por clasificación: se apilan (h, A_t) con etiqueta 0 y (h, d(A_t)) con
## etiqueta 1, y r = odds en el punto observado. No necesita invertir d ni el jacobiano, y vale
## para shifts con umbral (d no inyectiva).
## rasgos(X, delta): transforma cada matriz antes del learner, igual en filas observadas y
## desplazadas (p. ej. indicadores del umbral, que hacen saltar r). delta = NULL en las
## regresiones de Q y de censura; el delta de cada intervención en los clasificadores de r.
## Y en [0, 1] (reescalar los continuos y deshacer con reescalar_resumen). Q2 y la censura se
## ajustan una vez; cada delta añade Q1 y los dos clasificadores.
mtp_2t <- function(datos, W, L2, desplazar, deltas = c(0, 0.5, 1), learner = learner_hapc,
                   rasgos = function(X, delta) X, c_min = 0.01) {
  stopifnot(0 %in% deltas)
  n <- nrow(datos)
  c2 <- datos$C2 == 1
  c3 <- c2 & datos$C3 == 1
  stopifnot(!anyNA(datos[, c(W, "A1")]), !anyNA(datos[c2, c(L2, "A2")]), !anyNA(datos$Y[c3]),
            all(datos$Y[c3] >= 0 & datos$Y[c3] <= 1))
  v1 <- c(W, "A1"); v2a <- c(W, "A1", L2, "A2")
  et <- \(s) if ("etiqueta" %in% names(formals(learner))) list(etiqueta = s) else list()
  fit <- function(X, Y, nuevos, s, delta = NULL)
    do.call(learner, c(list(rasgos(X, delta), Y, lapply(nuevos, rasgos, delta = delta)), et(s)))
  set_col <- function(d, col, a) { d[[col]] <- a; d }
  vacio <- rep(NA_real_, n)

  ## cociente de densidades por clasificación, evaluado en las filas observadas
  cociente <- function(X, col, a_d, s, delta) {
    if (delta == 0) return(rep(1, nrow(X)))
    p <- fit(rbind(X, set_col(X, col, a_d)), rep(0:1, each = nrow(X)), list(X), s, delta)[[1]]
    p <- pmin(pmax(p, 1e-6), 1 - 1e-6)
    p / (1 - p)
  }

  ## --- censura y Q2 (una vez para todos los delta) ---------------------------------------
  h1 <- datos[, v1, drop = FALSE]
  h2 <- datos[c2, v2a, drop = FALSE]
  pC2 <- pmax(fit(h1, as.numeric(c2), list(h1), "C2")[[1]], c_min)
  pC3 <- vacio; pC3[c2] <- pmax(fit(h2, as.numeric(c3[c2]), list(h2), "C3")[[1]], c_min)
  a2_d <- lapply(deltas, \(dl) desplazar(h2$A2, h2, dl))
  q2fit <- fit(datos[c3, v2a, drop = FALSE], datos$Y[c3],
               c(list(h2), lapply(a2_d, \(a) set_col(h2, "A2", a))), "Q2")
  Q2_obs <- vacio; Q2_obs[c2] <- q2fit[[1]]
  Y <- ifelse(c3, datos$Y, 0)

  res <- lapply(seq_along(deltas), function(k) {
    dl <- deltas[k]
    Q2d <- vacio; Q2d[c2] <- q2fit[[k + 1]]
    a1_d <- desplazar(h1$A1, h1, dl)
    q1fit <- fit(datos[c2, v1, drop = FALSE], Q2d[c2], list(h1, set_col(h1, "A1", a1_d)), paste0("Q1_d", dl))
    Q1_obs <- q1fit[[1]]; Q1d <- q1fit[[2]]
    r1 <- cociente(h1, "A1", a1_d, paste0("r1_d", dl), dl)
    r2 <- vacio; r2[c2] <- cociente(h2, "A2", a2_d[[k]], paste0("r2_d", dl), dl)
    w1 <- ifelse(c2, r1 / pC2, 0)
    w2 <- ifelse(c3, w1 * r2 / pC3, 0)
    phi <- Q1d + ifelse(c2, w1 * (Q2d - Q1_obs), 0) + ifelse(c3, w2 * (Y - Q2_obs), 0)
    list(psi = mean(phi), ic = phi - mean(phi), plugin = mean(Q1d), r = cbind(r1, r2), w2 = w2,
         max_peso = max(w2), n_efectivo = sum(w2)^2 / sum(w2^2),
         media_r = c(r1 = mean(r1), r2 = mean(r2[c2])),
         desplazados = c(V1 = mean(a1_d != h1$A1), V2 = mean(a2_d[[k]] != h2$A2)))
  })
  names(res) <- paste0("delta", deltas)
  nat <- res[[which(deltas == 0)]]
  z <- qnorm(.975)
  resumen <- do.call(rbind, lapply(seq_along(deltas), function(k) {
    r <- res[[k]]; dif <- r$ic - nat$ic
    data.frame(delta = deltas[k], psi = r$psi, se = sd(r$ic) / sqrt(n),
               dif_natural = r$psi - nat$psi, se_dif = sd(dif) / sqrt(n), plugin = r$plugin,
               max_peso = r$max_peso, n_efectivo = r$n_efectivo,
               media_r1 = r$media_r[["r1"]], media_r2 = r$media_r[["r2"]],
               desplazados_V1 = r$desplazados[["V1"]], desplazados_V2 = r$desplazados[["V2"]])
  }))
  resumen$inf95 <- resumen$psi - z * resumen$se
  resumen$sup95 <- resumen$psi + z * resumen$se
  resumen$dif_inf95 <- resumen$dif_natural - z * resumen$se_dif
  resumen$dif_sup95 <- resumen$dif_natural + z * resumen$se_dif
  list(resumen = resumen, por_delta = res)
}

## Deshace el reescalado de un desenlace continuo (Y_RANGO de datos_v1.R) en el resumen de
## ipsi_2t o mtp_2t: medias en la escala original; diferencias, EE y tau multiplicados por el rango.
reescalar_resumen <- function(resumen, rango) {
  if (is.null(rango)) return(resumen)
  a <- rango[1]; b <- diff(rango)
  for (k in intersect(c("psi", "inf95", "sup95", "plugin"), names(resumen)))
    resumen[[k]] <- a + b * resumen[[k]]
  for (k in intersect(c("se", "dif_natural", "se_dif", "dif_inf95", "dif_sup95",
                        "tau", "se_tau", "tau_inf95", "tau_sup95"), names(resumen)))
    resumen[[k]] <- b * resumen[[k]]
  resumen
}
