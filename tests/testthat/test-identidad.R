## Con cv = 1 el paquete reproduce exactamente el estimador anterior (tmle_hapc.R del 28-oct)
compara <- function(a, b) expect_equal(a, b, tolerance = 1e-12)

test_that("tmle_2t sin cross-fitting = versión de referencia (glm)", {
  d <- datos_raro()
  for (g2s in c(FALSE, TRUE)) {
    nuevo <- tmle_2t(d, W_sim, L2_sim, reglas_prueba(), learner = learner_glm, g2_por_A1 = g2s)
    viejo <- v0$tmle_2t(d, W_sim, L2_sim, reglas_prueba(), learner = learner_glm, g2_por_A1 = g2s)
    compara(nuevo$resumen, viejo$resumen)
    for (r in names(viejo$por_regla)) {
      compara(nuevo$por_regla[[r]]$ic, viejo$por_regla[[r]]$ic)
      compara(nuevo$por_regla[[r]]$plugin, viejo$por_regla[[r]]$plugin)
      expect_identical(nuevo$por_regla[[r]]$cambios, viejo$por_regla[[r]]$cambios)
    }
  }
})

## learner_gam cambió el 29-oct (interacciones penalizadas y acotado al rango de entrenamiento):
## la identidad con la versión de referencia se comprueba con glm
test_that("ipsi_2t sin cross-fitting = versión de referencia (glm)", {
  d <- datos_raro()
  for (lrn in list(learner_glm)) for (g2s in c(FALSE, TRUE)) {
    nuevo <- ipsi_2t(d, W_sim, L2_sim, d$ldl1 >= 130, d$ldl2 >= 130, deltas = c(1, 2, 5),
                     learner = lrn, g2_por_A1 = g2s)
    viejo <- v0$ipsi_2t(d, W_sim, L2_sim, d$ldl1 >= 130, d$ldl2 >= 130, deltas = c(1, 2, 5),
                        learner = lrn, g2_por_A1 = g2s)
    compara(nuevo$resumen, viejo$resumen)
    compara(nuevo$por_delta$delta5$ic_trat, viejo$por_delta$delta5$ic_trat)
  }
})

test_that("mtp_2t sin cross-fitting = versión de referencia (glm)", {
  d <- datos_continuo()
  args <- list(d, c("w1", "w2"), "l2", desplazar_prueba, deltas = c(0, 0.5, 1), learner = learner_glm,
               rasgos = rasgos_prueba)
  nuevo <- do.call(mtp_2t, args); viejo <- do.call(v0$mtp_2t, args)
  compara(nuevo$resumen, viejo$resumen)
  compara(nuevo$por_delta$delta1$ic, viejo$por_delta$delta1$ic)
})

test_that("mtp_2t con shift solo en V1: r2 = 1 exacto y coincide con la referencia", {
  d <- datos_continuo()
  solo_v1 <- function(a, h, delta) if ("A2" %in% names(h)) a else desplazar_prueba(a, h, delta)
  args <- list(d, c("w1", "w2"), "l2", solo_v1, deltas = c(0, 1), learner = learner_glm, rasgos = rasgos_prueba)
  nuevo <- do.call(mtp_2t, args); viejo <- do.call(v0$mtp_2t, args)   # la referencia estima r2 ≈ 1
  expect_true(all(nuevo$por_delta$delta1$r[d$C2 == 1, "r2"] == 1))
  expect_equal(nuevo$resumen$desplazados_V2, c(0, 0))
  expect_equal(nuevo$resumen$psi, viejo$resumen$psi, tolerance = 1e-6)
})

test_that("msm_theta y regla_umbral = versión de referencia", {
  d <- datos_raro()
  th <- c(130, 160, 190)
  reglas <- setNames(lapply(th, \(t) regla_umbral("ldl1", "ldl2", t, 0.05)), paste0("t", th))
  f <- tmle_2t(d, W_sim, L2_sim, reglas, learner = learner_glm)
  compara(msm_theta(f, names(reglas), th)$coef, v0$msm_theta(f, names(reglas), th)$coef)
})
