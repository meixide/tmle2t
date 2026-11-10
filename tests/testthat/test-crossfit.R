test_that("crear_folds reparte equilibrado, por estratos, sin tocar la semilla global", {
  d <- datos_raro(2000)
  set.seed(5); a <- runif(1)
  set.seed(5); f <- crear_folds(d, 5); b <- runif(1)
  expect_identical(a, b)
  expect_true(max(table(f)) - min(table(f)) <= 1)
  empiezan <- d$C2 %in% 1 & d$A1 %in% 1
  expect_true(max(table(f[empiezan])) - min(table(f[empiezan])) <= 1)
  expect_identical(crear_folds(d, 1), rep(1L, nrow(d)))
  expect_identical(crear_folds(d, 5, semilla = 3), crear_folds(d, 5, semilla = 3))
})

test_that("el ajustador nunca predice a una persona con un modelo que la vio", {
  n <- 200; folds <- rep(1:4, length.out = n)
  espia <- function(X, Y, nuevos) lapply(nuevos, \(N) as.numeric(N$id_ %in% X$id_))
  X <- data.frame(id_ = seq_len(n), z = rnorm(n))
  aj <- tmle2t:::.ajustador(espia, folds)
  M <- aj(X, rbinom(n, 1, .5), list(X), "espia", seq_len(n), seq_len(n))[[1]]
  expect_true(all(tmle2t:::.oof(M, folds, seq_len(n)) == 0))   # fuera de pliegue: no la vio
  expect_true(all(M[cbind(seq_len(n), (folds %% 4) + 1)] == 1)) # otro pliegue: sí la vio
  ## filas apiladas (dos por persona, como en mtp_2t): el mismo pliegue para las dos
  ids <- c(seq_len(n), seq_len(n))
  M2 <- aj(rbind(X, X), rbinom(2 * n, 1, .5), list(X), "espia", ids, seq_len(n))[[1]]
  expect_true(all(tmle2t:::.oof(M2, folds, seq_len(n)) == 0))
  ## con un solo pliegue, el ajuste las ve a todas
  aj1 <- tmle2t:::.ajustador(espia, rep(1L, n))
  expect_true(all(aj1(X, rbinom(n, 1, .5), list(X), "espia", seq_len(n), seq_len(n))[[1]] == 1))
})

test_that("con cross-fitting los tres estimadores corren y se parecen al ajuste sin él", {
  d <- datos_raro(2000)
  r0 <- tmle_2t(d, W_sim, L2_sim, reglas_prueba(), learner = learner_glm)
  r5 <- tmle_2t(d, W_sim, L2_sim, reglas_prueba(), learner = learner_glm, cv = 5)
  expect_equal(max(r5$folds), 5L)
  expect_lt(max(abs(r5$resumen$estimacion - r0$resumen$estimacion) / r0$resumen$se), 1)
  i0 <- ipsi_2t(d, W_sim, L2_sim, d$ldl1 >= 130, d$ldl2 >= 130, deltas = c(1, 5), learner = learner_glm, g2_por_A1 = TRUE)
  i5 <- ipsi_2t(d, W_sim, L2_sim, d$ldl1 >= 130, d$ldl2 >= 130, deltas = c(1, 5), learner = learner_glm, g2_por_A1 = TRUE, cv = 5)
  expect_lt(max(abs(i5$resumen$dif_natural - i0$resumen$dif_natural) / pmax(i0$resumen$se_dif, 1e-8)), 1)
  dc <- datos_continuo()
  m0 <- mtp_2t(dc, c("w1", "w2"), "l2", desplazar_prueba, deltas = c(0, 1), learner = learner_glm, rasgos = rasgos_prueba)
  m5 <- mtp_2t(dc, c("w1", "w2"), "l2", desplazar_prueba, deltas = c(0, 1), learner = learner_glm, rasgos = rasgos_prueba, cv = 5)
  expect_lt(abs(m5$resumen$dif_natural[2] - m0$resumen$dif_natural[2]) / m0$resumen$se_dif[2], 1)
})

test_that("los ajustes con cross-fitting quedan anotados por pliegue", {
  skip_if_not_installed("mgcv")
  reiniciar_diagnostico()
  d <- datos_raro(800)
  ipsi_2t(d, W_sim, L2_sim, d$ldl1 >= 130, d$ldl2 >= 130, deltas = c(1, 2), learner = learner_gam,
          por_tratado = FALSE, cv = 2)
  m <- diagnostico_hapc()$modelo
  expect_true(all(c("A1_f1", "A1_f2", "Q2_f1", "Q1_d2_f2") %in% m))
})

test_that("learner_gam no extrapola fuera del rango de entrenamiento", {
  skip_if_not_installed("mgcv")
  set.seed(4); n <- 600
  X <- data.frame(ldl = rnorm(n, 130, 20), z = rnorm(n))
  Y <- rbinom(n, 1, plogis(-2 + 0.03 * (X$ldl - 130)))
  fuera <- data.frame(ldl = c(max(X$ldl) + 80, min(X$ldl) - 80), z = 0)
  borde <- data.frame(ldl = range(X$ldl)[2:1], z = 0)
  p <- learner_gam(X, Y, list(fuera, borde))
  expect_equal(p[[1]], p[[2]])
})

test_that("learner_gam no mete interacciones con tratamiento sin eventos entre los tratados", {
  skip_if_not_installed("mgcv")
  set.seed(6); n <- 1500
  X <- data.frame(ldl1 = rnorm(n, 130, 25), A1 = rbinom(n, 1, 0.015))
  Y <- ifelse(X$A1 == 1, 1, rbinom(n, 1, plogis(2 + 0.01 * (X$ldl1 - 130))))
  Y[which(X$A1 == 1)[1]] <- 0                       # un solo censurado entre los tratados
  nuevo <- data.frame(ldl1 = max(X$ldl1[X$A1 == 1]) + 40, A1 = 1)
  expect_gt(learner_gam(X, Y, list(nuevo))[[1]], 0.5)
})

test_that("learner_estrat ajusta por separado cada combinación de tratamiento", {
  set.seed(3); n <- 400
  X <- data.frame(w = rnorm(n), A1 = rbinom(n, 1, .3), A2 = rbinom(n, 1, .5))
  Y <- rbinom(n, 1, plogis(X$w * (1 + X$A1) - X$A2))
  N <- list(transform(X, A1 = 1, A2 = 1), transform(X, A1 = 0, A2 = 0))
  p <- learner_estrat(X, Y, N, base = learner_glm, min_n = 10)
  s11 <- X$A1 == 1 & X$A2 == 1; s00 <- X$A1 == 0 & X$A2 == 0
  expect_equal(p[[1]], learner_glm(X[s11, "w", drop = FALSE], Y[s11], list(N[[1]]["w"]))[[1]], tolerance = 1e-12)
  expect_equal(p[[2]], learner_glm(X[s00, "w", drop = FALSE], Y[s00], list(N[[2]]["w"]))[[1]], tolerance = 1e-12)
  ## estrato sin filas de entrenamiento: ajuste conjunto con el tratamiento dentro
  Xb <- X[!(X$A1 == 1 & X$A2 == 0), ]; Yb <- Y[!(X$A1 == 1 & X$A2 == 0)]
  Nb <- list(transform(Xb, A1 = 1, A2 = 0))
  expect_equal(learner_estrat(Xb, Yb, Nb, base = learner_glm, min_n = 10)[[1]],
               learner_glm(Xb, Yb, Nb)[[1]], tolerance = 1e-12)
  ## sin columnas de tratamiento es el learner base
  expect_identical(learner_estrat(X["w"], Y, list(X["w"]), base = learner_glm),
                   learner_glm(X["w"], Y, list(X["w"])))
})
