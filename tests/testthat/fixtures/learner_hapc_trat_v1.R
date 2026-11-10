## learner_hapc_trat de tmle2t 1.0.1 (motor dentro de tmle2t, con funciones internas de hapc 2.7.1).
## Referencia para comprobar que la versión que llama a hapc::cv.hapc.treat() da lo mismo.
## Se evalúa en un entorno cuyo padre es el namespace de tmle2t (learner_hapc, learner_glm, .tmle_log).
learner_hapc_trat_v1 <- function(X, Y, nuevos, trat = "^A[0-9]+$", pen_trat = 0, lineal = NULL, max_degree = 2L, npc_pot = 0.7,
                              nfolds = 5L, log_lambda_min = -8, log_lambda_max = -1,
                              grid_length = 15L, extend_grid = 3L, etiqueta = "") {
  X <- as.matrix(X); storage.mode(X) <- "double"
  cons <- apply(X, 2, \(x) length(unique(x)) <= 1)
  X <- X[, !cons, drop = FALSE]; rownames(X) <- NULL   # el diseño de glmnet va sin nombres
  nuevos <- lapply(nuevos, \(N) { N <- as.matrix(N)[, colnames(X), drop = FALSE]; storage.mode(N) <- "double"; rownames(N) <- NULL; N })
  es_t <- grepl(trat, colnames(X))
  es_l <- if (is.null(lineal)) rep(FALSE, ncol(X)) else grepl(lineal, colnames(X)) & !es_t
  if (!any(es_t) && !any(es_l)) return(learner_hapc(X, Y, nuevos, max_degree = max_degree, npc_pot = npc_pot,
                                      nfolds = nfolds, log_lambda_min = log_lambda_min,
                                      log_lambda_max = log_lambda_max, grid_length = grid_length,
                                      extend_grid = extend_grid, etiqueta = etiqueta))
  if (sd(Y) < 1e-12 || all(es_t)) return(learner_glm(X, Y, nuevos))
  ns <- asNamespace("hapc")
  base_f <- get(".hapc_kernel_basis", ns); xt_f <- get(".hapc_basis_xtilde", ns)
  pred_f <- get(".hapc_basis_predictor", ns)
  npcs <- max(1L, floor(nrow(X)^npc_pot))
  lambdas <- exp(seq(log_lambda_min, log_lambda_max, length.out = grid_length))
  ## columnas fuera de la penalización: tratamiento (factor pen_trat) y, con `lineal`, covariables
  ## en escala tipificada (factor 0), que siguen también dentro del núcleo
  mu_l <- colMeans(X[, es_l, drop = FALSE]); sd_l <- apply(X[, es_l, drop = FALSE], 2, sd)
  libre <- function(M) cbind(M[, es_t, drop = FALSE], scale(M[, es_l, drop = FALSE], mu_l, sd_l))
  diseno <- function(Xc, Tt) { b <- base_f(Xc, max_degree, npcs, TRUE); list(base = b, Z = unname(cbind(xt_f(b), Tt))) }
  lasso <- function(Z, q, lams, pf = pen_trat) {
    f <- suppressWarnings(glmnet::glmnet(
      Z, cbind(1 - q, q), family = "binomial", alpha = 1, lambda = sort(lams, decreasing = TRUE),
      penalty.factor = c(rep(1, ncol(Z) - sum(es_t) - sum(es_l)), rep(pf, sum(es_t)), rep(0, sum(es_l))),
      intercept = TRUE, standardize = FALSE))
    if (length(f$lambda) < length(lams) && pf < 1 && any(es_t)) {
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
    D <- diseno(X[tr, !es_t, drop = FALSE], libre(X[tr, , drop = FALSE]))
    list(Z = D$Z, q = Y[tr], q_te = Y[te],
         Zte = unname(cbind(pred_f(D$base, X[te, !es_t, drop = FALSE]), libre(X[te, , drop = FALSE]))))
  })
  ## matrix(): con un solo lambda (ampliación hacia arriba junto a lambda_max) vapply da un vector
  cv_dev <- function(lams) rowMeans(matrix(vapply(fd, function(f) {
    m <- lasso(f$Z, f$q, lams)
    p <- pmin(pmax(predict(m, f$Zte, s = lams, type = "response"), 1e-15), 1 - 1e-15)
    colMeans(-(f$q_te * log(p) + (1 - f$q_te) * log(1 - p)))
  }, numeric(length(lams))), nrow = length(lams)))
  ## lambda_max: el menor lambda con todas las componentes a 0 (modelo con solo intercepto y
  ## tratamiento). Gradiente de la pérdida media en ese ajuste, con el reescalado de
  ## penalty.factor de glmnet (suman el número de columnas).
  k_pc <- ncol(fd[[1]]$Z) - sum(es_t) - sum(es_l)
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
  D <- diseno(X[, !es_t, drop = FALSE], libre(X))
  f <- lasso(D$Z, Y, lambdas[lambdas >= lambdas[b]])
  .tmle_log$ajustes[[length(.tmle_log$ajustes) + 1]] <- data.frame(
    modelo = etiqueta, n = n, p = ncol(X), lambda = lambdas[b],
    posicion = if (lambdas[b] >= lambda_max * (1 - 1e-8)) "null_model" else
      if (b == 1) "lower_edge" else if (b == L) "upper_edge" else "interior",
    ampliaciones = n_amp, edf = NA_real_, pen_trat = attr(f, "pf"), media_Y = mean(Y),
    segundos = round(as.numeric(Sys.time() - t0, units = "secs")))
  lapply(nuevos, \(N) as.numeric(predict(f, unname(cbind(pred_f(D$base, N[, !es_t, drop = FALSE]), libre(N))),
                                         s = lambdas[b], type = "response")))
}

