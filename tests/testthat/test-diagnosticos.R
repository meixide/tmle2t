test_that("soporte_por_banda agrega y oculta los recuentos pequeños", {
  d <- datos_raro(2000)
  s <- soporte_por_banda(d, W_sim, L2_sim, "ldl1", "ldl2", cortes = c(130, 150, 170))
  expect_s3_class(s, "soporte_2t")
  expect_equal(sum(s$tabla$n[s$tabla$paso == levels(s$tabla$paso)[1]]), sum(d$C2 == 1))
  expect_true(all(abs(rowSums(s$tabla[, grep("^menor_", names(s$tabla))] >= 0) - 4) == 0))
  f <- formatear_soporte(s)
  expect_true(all(f$empiezan[s$tabla$n_empieza < 10] == "<10"))
  expect_false(any(grepl("[^ -~]", unlist(f))))                # ASCII
  skip_if_not_installed("ggplot2")
  expect_s3_class(grafico_soporte(s), "ggplot")
})

test_that("diagnostico_learners da una fila observada y una por learner", {
  d <- datos_raro(1500)
  t <- diagnostico_learners(d, W_sim, L2_sim, list(glm = learner_glm), elig = d$ldl1 >= 130)
  expect_identical(t$learner, c("observado", "glm"))
  expect_equal(t$g1_media[1], t$g1_media[2], tolerance = 1e-6)   # glm con intercepto: media exacta
  expect_lt(t$Q2_dif[2], 0)                                       # el tratamiento protege en la simulación
})

test_that("msm_theta recupera una recta logística exacta", {
  th <- c(130, 150, 170, 190); b <- c(-1, 0.2)
  psi <- plogis(b[1] + b[2] * (th - 190) / 10)
  fit <- list(por_regla = setNames(lapply(psi, \(p) list(psi = p, ic = rnorm(100, 0, 0.1))), paste0("t", th)))
  expect_equal(msm_theta(fit, names(fit$por_regla), th)$coef$estimacion, b, tolerance = 1e-6)
})

test_that("contrastes_2t coincide con el ATE del resumen", {
  d <- datos_raro(1000)
  f <- tmle_2t(d, W_sim, L2_sim, reglas_prueba(), learner = learner_glm)
  k <- contrastes_2t(f, "t130", "t190")
  expect_equal(k$dif, f$resumen$estimacion[f$resumen$estimador == "ATE"])
  expect_equal(k$se, f$resumen$se[f$resumen$estimador == "ATE"])
})
