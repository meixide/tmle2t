## Comprobación rápida de sesgo por simulación (glm, bien especificado para g). La validación
## completa, con cobertura y todos los learners, se hace aparte, por simulación.
test_that("IPSI sin sesgo con glm, con y sin cross-fitting", {
  v <- verdad_ipsi(c(1, 5), N = 4e5)
  dif0 <- v$psi[2] - v$psi[1]
  est <- sapply(1:12, function(r) {
    set.seed(1000 + r); d <- simular_tratamiento_raro(2000)
    sapply(c(1, 5), \(k) ipsi_2t(d, W_sim, L2_sim, d$ldl1 >= 130, d$ldl2 >= 130, deltas = c(1, 5),
                                 learner = learner_glm, g2_por_A1 = TRUE, cv = k)$resumen$dif_natural[2])
  })
  for (j in 1:2) expect_lt(abs(mean(est[j, ]) - dif0), 3 * sd(est[j, ]) / sqrt(ncol(est)) + 0.002)
})

test_that("regla realista sin sesgo con glm, con y sin cross-fitting", {
  v <- verdad_reglas(c(130, 190), 0.05, N = 4e5)$rejilla
  reglas <- setNames(lapply(c(130, 190), \(t) regla_umbral("ldl1", "ldl2", t, 0.05)), v$regla)
  est <- sapply(1:12, function(r) {
    set.seed(3000 + r); d <- simular_tratamiento_raro(2000)
    sapply(c(1, 5), \(k) tmle_2t(d, W_sim, L2_sim, reglas, learner = learner_glm, cv = k)$resumen$estimacion[1])
  })
  for (j in 1:2) expect_lt(abs(mean(est[j, ]) - v$verdad[1]), 3 * sd(est[j, ]) / sqrt(ncol(est)) + 0.005)
})
