## TMLE longitudinal de dos tiempos para reglas dinámicas (sin ltmle ni SuperLearner).
##
## Nodos, en orden temporal (los mismos que se pasaban a ltmle):
##   W  : covariables basales             C2 : 1 = sigue observado en V2
##   A1 : tratamiento observado en V2     L2 : covariables de V2
##   C3 : 1 = sigue observado en V3       A2 : tratamiento observado en V3
##   Y  : desenlace en V3, en [0, 1]
## Para cada regla d = (a1, a2), con a2 función de W y L2:
##   g:  P(C2=1|W), P(A1=1|W, C2=1), P(C3=1|W,A1,L2, C2=1), P(A2=1|W,A1,L2, C3=1)
##   Q2 = E[Y | W, A1, L2, A2] (con C3=1), predicho en (A1, A2) = (a1, a2)
##   Q1 = E[Q2* | W, A1] (con C2=1), predicho en A1 = a1
## Fluctuaciones logísticas con intercepto y pesos 1/g acumulada (como ltmle), g acotada por
## abajo en g_min. Varianza por la curva de influencia, contraste entre reglas incluido.

G_MIN <- 0.01      # cota inferior de la g acumulada (gbounds de ltmle)
Q_LIM <- 1e-4      # Q se acota a [Q_LIM, 1 - Q_LIM] antes del logit

#' @rdname tmle2t_es
#' @export
tmle_2t <- function(datos, W, L2, reglas, learner = learner_hapc, g_min = G_MIN, g2_por_A1 = FALSE,
                    cv = 1L, folds = NULL, semilla_cv = 1L) {
  n <- nrow(datos)
  c2 <- datos$C2 == 1
  c3 <- c2 & datos$C3 == 1
  stopifnot(!anyNA(datos[, W]), !anyNA(datos$A1[c2]), !anyNA(datos[c2, L2]),
            !anyNA(datos$A2[c3]), !anyNA(datos$Y[c3]), length(reglas) >= 1)
  folds <- .pliegues(datos, cv, folds, semilla_cv)
  aj <- .ajustador(learner, folds)
  oof <- function(M, id) .oof(M, folds, id)
  todos <- seq_len(n); i2 <- which(c2); i3 <- which(c3)
  set_a <- function(d, a1, a2 = NULL) { d$A1 <- a1; if (!is.null(a2)) d$A2 <- a2; d }
  vW <- W; v1 <- c(W, "A1"); v2 <- c(W, "A1", L2); v2a <- c(v2, "A2")
  en_c2 <- function(x) { v <- rep(NA_real_, n); v[c2] <- x; v }   # predicción en C2 = 1 -> longitud n
  elige <- function(a, p1, p0) ifelse(a == 1, p1, p0)               # predicción en el a de cada fila

  ## --- g: censura y tratamiento (cada modelo una vez; predicción en A1 = 1 y A1 = 0) -----
  gC2 <- oof(aj(datos[, vW, drop = FALSE], as.numeric(c2), list(datos[, vW, drop = FALSE]), "C2", todos, todos)[[1]], todos)
  pA1 <- oof(aj(datos[c2, vW, drop = FALSE], datos$A1[c2], list(datos[, vW, drop = FALSE]), "A1", i2, todos)[[1]], todos)
  h2 <- datos[c2, v2, drop = FALSE]
  nuevos_c3 <- list(set_a(h2, 1), set_a(h2, 0))
  gC3 <- lapply(aj(datos[c2, v2, drop = FALSE], as.numeric(c3[c2]), nuevos_c3, "C3", i2, i2),
                \(M) en_c2(oof(M, i2)))
  if (g2_por_A1) {
    ## g2 por estratos de A1: con A1 = 1 la continuación es casi determinista y se usa la media
    ## observada; con A1 = 0, el learner sin la columna A1
    s0 <- c3 & datos$A1 %in% 0; s1 <- c3 & datos$A1 %in% 1; v2s <- setdiff(v2, "A1")
    p0 <- en_c2(oof(aj(datos[s0, v2s, drop = FALSE], datos$A2[s0], list(h2[, v2s, drop = FALSE]),
                       "A2_A1=0", which(s0), i2)[[1]], i2))
    p1 <- en_c2(.media_por_fold(datos$A2, s1, folds, defecto = 1)[folds[i2]])
    pA2 <- list(p1, p0)
  } else {
    pA2 <- lapply(aj(datos[c3, v2, drop = FALSE], datos$A2[c3], nuevos_c3, "A2", i3, i2),
                  \(M) en_c2(oof(M, i2)))
  }

  g_est <- list(g1 = pA1, g2 = function(a1) elige(a1, pA2[[1]], pA2[[2]]))
  A <- lapply(reglas, \(r) if (length(formals(r)) >= 2) r(datos, g_est) else r(datos))

  ## --- Q2 = E[Y | W, A1, L2, A2]: una vez, predicho en (a1, a2) = 11, 10, 01, 00 ----------
  ## Q2M: una columna por pliegue (para los pseudo-desenlaces de Q1); Q2_ab: fuera de pliegue
  h2a <- datos[c2, v2a, drop = FALSE]
  Q2M <- aj(datos[c3, v2a, drop = FALSE], datos$Y[c3],
            list(set_a(h2a, 1, 1), set_a(h2a, 1, 0), set_a(h2a, 0, 1), set_a(h2a, 0, 0)), "Q2", i3, i2)
  Q2_ab <- lapply(Q2M, \(M) en_c2(oof(M, i2)))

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
    e2 <- suppressWarnings(stats::glm(datos$Y[sigue2] ~ 1, offset = stats::qlogis(q2[sigue2]),
                                      weights = 1 / g2b[sigue2], family = stats::quasibinomial()))$coef
    q2s <- stats::plogis(stats::qlogis(q2) + e2)          # Q2* en (a1, a2), para C2 = 1

    ## --- paso 1: Q1 = E[Q2* | W, A1] (etiquetas blandas), una vez por regla ------------
    ## en cada pliegue, con el Q2* que dan los modelos de ese pliegue
    a1c <- a1[c2]; a2c <- a2[c2]
    Q2_rM <- .elige_m(a1c, .elige_m(a2c, Q2M[[1]], Q2M[[2]]), .elige_m(a2c, Q2M[[3]], Q2M[[4]]))
    q2sM <- stats::plogis(stats::qlogis(pmin(pmax(Q2_rM, Q_LIM), 1 - Q_LIM)) + e2)
    Q1 <- oof(aj(datos[c2, v1, drop = FALSE], q2sM, list(set_a(datos, a1)[, v1, drop = FALSE]),
                 paste0("Q1_", names(reglas)[r]), i2, todos)[[1]], todos)
    q1 <- pmin(pmax(Q1, Q_LIM), 1 - Q_LIM)
    e1 <- suppressWarnings(stats::glm(q2s[sigue1] ~ 1, offset = stats::qlogis(q1[sigue1]),
                                      weights = 1 / g1b[sigue1], family = stats::quasibinomial()))$coef
    q1s <- stats::plogis(stats::qlogis(q1) + e1)

    psi <- mean(q1s)
    ic <- q1s - psi
    ic[sigue1] <- ic[sigue1] + (q2s[sigue1] - q1s[sigue1]) / g1b[sigue1]
    ic[sigue2] <- ic[sigue2] + (datos$Y[sigue2] - q2s[sigue2]) / g2b[sigue2]
    list(psi = psi, ic = ic, eps = c(e2, e1), plugin = mean(q1),
         cambios = if (!is.null(attr(A[[r]], "cambios"))) attr(A[[r]], "cambios") else attr(A[[r]], "changes"),
         sigue = sum(sigue2), g_trunc = mean(g2[c2] < g_min, na.rm = TRUE),
         g_cuantiles = stats::quantile(g2[sigue2], c(0, .01, .05, .5), na.rm = TRUE))
  })
  names(res) <- names(reglas)

  est <- sapply(res, `[[`, "psi"); se <- sapply(res, \(x) stats::sd(x$ic)) / sqrt(n)
  if (length(res) >= 2) {
    ic_ate <- res[[1]]$ic - res[[2]]$ic
    est <- c(est, ATE = res[[1]]$psi - res[[2]]$psi)
    se <- c(se, stats::sd(ic_ate) / sqrt(n))
  }
  z <- stats::qnorm(.975)
  resumen <- data.frame(estimador = names(est), estimacion = est, se = se,
                        inf95 = est - z * se, sup95 = est + z * se, row.names = NULL)
  list(resumen = resumen, por_regla = res, folds = folds)
}

#' @rdname tmle2t_es
#' @export
contrastes_2t <- function(fit, reglas, referencia) {
  pr <- fit$por_regla
  referencia <- rep_len(referencia, length(reglas))
  n <- length(pr[[1]]$ic); z <- stats::qnorm(.975)
  dif <- vapply(seq_along(reglas), \(k) pr[[reglas[k]]]$psi - pr[[referencia[k]]]$psi, 1)
  se <- vapply(seq_along(reglas), \(k) stats::sd(pr[[reglas[k]]]$ic - pr[[referencia[k]]]$ic), 1) / sqrt(n)
  data.frame(regla = reglas, referencia = referencia, dif = dif, se = se,
             inf95 = dif - z * se, sup95 = dif + z * se, row.names = NULL)
}
