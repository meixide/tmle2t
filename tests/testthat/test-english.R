## The English API calls the Spanish implementation: same numbers, translated names.

test_that("tmle_rules = tmle_2t, with English names", {
  d <- datos_raro(800)
  en <- tmle_rules(d, W_sim, L2_sim, reglas_prueba(), learner = learner_glm, g2_by_A1 = TRUE)
  es <- tmle_2t(d, W_sim, L2_sim, reglas_prueba(), learner = learner_glm, g2_por_A1 = TRUE)
  expect_named(en, c("summary", "by_rule", "folds"))
  expect_named(en$summary, c("estimand", "estimate", "se", "lower95", "upper95"))
  expect_equal(unname(as.list(en$summary)), unname(as.list(es$resumen)))
  r <- names(es$por_regla)[3]
  expect_identical(en$by_rule[[r]]$ic, es$por_regla[[r]]$ic)
  expect_identical(en$by_rule[[r]]$changes, es$por_regla[[r]]$cambios)
  expect_identical(en$by_rule[[r]]$followers, es$por_regla[[r]]$sigue)

  ct <- contrast_rules(en, c("t130_a05", "t160_a025"), "t190")
  cs <- contrastes_2t(es, c("t130_a05", "t160_a025"), "t190")
  expect_named(ct, c("rule", "reference", "diff", "se", "lower95", "upper95"))
  expect_equal(unname(as.list(ct)), unname(as.list(cs)))

  m_en <- msm_threshold(en, c("t130", "t190"), c(130, 190))
  m_es <- msm_theta(es, c("t130", "t190"), c(130, 190))
  expect_equal(m_en$coef$estimate, m_es$coef$estimacion)
  expect_equal(m_en$curve$msm_upper95, m_es$curva$msm_sup95)
})

test_that("ipsi_odds = ipsi_2t and rescale_summary works on both", {
  d <- datos_raro(800)
  en <- ipsi_odds(d, W_sim, L2_sim, d$ldl1 >= 130, d$ldl2 >= 130, deltas = c(1, 2), learner = learner_glm)
  es <- ipsi_2t(d, W_sim, L2_sim, d$ldl1 >= 130, d$ldl2 >= 130, deltas = c(1, 2), learner = learner_glm)
  expect_true(all(c("diff_natural", "diff_lower95", "n_eff", "max_weight", "treated_V3", "tau_upper95")
                  %in% names(en$summary)))
  expect_equal(unname(as.list(en$summary)), unname(as.list(es$resumen)))
  expect_identical(en$by_delta$delta2$ic_treated, es$por_delta$delta2$ic_trat)
  expect_named(en$by_delta$delta2$p_start_V2, c("natural", "intervention"))
  r_en <- rescale_summary(en$summary, c(0, 50)); r_es <- reescalar_resumen(es$resumen, c(0, 50))
  expect_equal(unname(as.list(r_en)), unname(as.list(r_es)))
  expect_equal(unname(as.list(rescale_summary(es$resumen, c(0, 50)))), unname(as.list(r_es)))
})

test_that("mtp_shift = mtp_2t", {
  d <- datos_continuo(600)
  en <- mtp_shift(d, c("w1", "w2"), "l2", desplazar_prueba, deltas = c(0, 0.5), learner = learner_glm,
                  features = rasgos_prueba)
  es <- mtp_2t(d, c("w1", "w2"), "l2", desplazar_prueba, deltas = c(0, 0.5), learner = learner_glm,
               rasgos = rasgos_prueba)
  expect_true(all(c("shifted_V1", "mean_r1", "diff_upper95") %in% names(en$summary)))
  expect_equal(unname(as.list(en$summary)), unname(as.list(es$resumen)))
})

test_that("folds, learners and diagnostics have English names", {
  d <- datos_raro(600)
  expect_identical(make_folds(d, 5, 3), crear_folds(d, 5, 3))
  reset_fit_log()
  p <- learner_gam(d[d$C2 == 1, W_sim], d$A1[d$C2 == 1], list(d[d$C2 == 1, W_sim]), label = "A1_test")
  expect_length(p, 1)
  log <- fit_log()
  expect_true(all(c("model", "position", "n_extend", "pen_treat", "mean_Y", "seconds") %in% names(log)))
  expect_identical(log$model[1], "A1_test")
  ld <- learner_diagnostics(d, W_sim, L2_sim)
  expect_identical(ld$learner, c("observed", "glm"))
  expect_true(all(c("g1_mean", "g2_with_A1", "Q2_diff") %in% names(ld)))
  s <- support_by_band(d, W_sim, L2_sim, "ldl1", "ldl2", c(130, 160))
  f <- format_support(s)
  expect_true(all(c("step", "band", "starters") %in% names(f)))
})

test_that("a learner with a `label` argument receives the fit labels", {
  d <- datos_raro(500)
  seen <- character()
  lrn <- function(X, Y, newdata, label = "") { seen <<- c(seen, label); learner_glm(X, Y, newdata) }
  ipsi_odds(d, W_sim, L2_sim, d$ldl1 >= 130, d$ldl2 >= 130, deltas = c(1, 2), learner = lrn, cv = 2)
  expect_true(all(c("C2_f1", "A1_f2", "Q2_f1") %in% seen))
})
