## Con glm y reglas estáticas, tmle_2t debe coincidir con el paquete ltmle
test_that("tmle_2t = ltmle con glm", {
  skip_if_not_installed("ltmle")
  set.seed(7); d <- simular_tratamiento_raro(3000)
  reglas <- list(trat = function(d) cbind(rep(1L, nrow(d)), rep(1L, nrow(d))),
                 no = function(d) cbind(rep(0L, nrow(d)), rep(0L, nrow(d))))
  f <- tmle_2t(d, W_sim, L2_sim, reglas, learner = learner_glm)
  dl <- d[, c(W_sim, "C2", "A1", L2_sim, "C3", "A2", "Y")]
  dl$C2 <- ltmle::BinaryToCensoring(is.uncensored = dl$C2 == 1)
  dl$C3 <- ltmle::BinaryToCensoring(is.uncensored = dl$C3 %in% 1)
  dl$C3[dl$C2 == "censored"] <- NA
  r <- suppressMessages(suppressWarnings(ltmle::ltmle(dl, Anodes = c("A1", "A2"), Cnodes = c("C2", "C3"),
         Lnodes = L2_sim, Ynodes = "Y", abar = list(c(1, 1), c(0, 0)), SL.library = "glm",
         gbounds = c(0.01, 1), estimate.time = FALSE, variance.method = "ic")))
  s <- summary(r)$effect.measures
  expect_equal(f$resumen$estimacion[1:2], c(s$treatment$estimate, s$control$estimate), tolerance = 1e-5)
})
