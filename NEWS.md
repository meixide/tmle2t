# tmle2t 1.2.1 (2026-12-22)

* Export `placa_reloj()` for long data with baseline plaque and two clock
  measurements. It adds the baseline clock to the adjustment set and returns
  a single contrast with its paired 95% confidence interval.
* The GLM workflow needs only R 4.1 or later.

# tmle2t 1.2.0 (2026-12-21)

* Single-decision one-step estimators via `one_time = TRUE` in `ipsi_odds()`
  and `mtp_shift()`. Supports censoring before or after exposure, diagnostics
  without an outcome, and finite positive odds multipliers on either side of 1.
* GLM-only installations need just R. Optional HAPC learners check for hapc and
  glmnet at use. Two-decision defaults and the historical Spanish API are unchanged.

# tmle2t 1.1.0 (2026-11-09)

* **English API.** New exported functions, documented in English: `tmle_rules()`,
  `contrast_rules()`, `threshold_rule()`, `msm_threshold()`, `ipsi_odds()`, `mtp_shift()`,
  `rescale_summary()`, `make_folds()`, `learner_hapc_treat()`, `learner_stratified()`,
  `fit_log()`, `reset_fit_log()`, `learner_diagnostics()`, `support_by_band()`,
  `format_support()`, `plot_support()`, `simulate_rare_treatment()`, `truth_rules()`,
  `truth_ipsi()`. Their outputs use English names (`summary`, `by_rule`, `estimate`,
  `lower95`, `diff_natural`, `n_eff`, ...). They call the existing implementation, so the
  numbers are identical (`tests/testthat/test-english.R`).
* **Spanish names kept.** `tmle_2t()`, `ipsi_2t()`, `mtp_2t()`, `regla_umbral()`, etc. keep
  their arguments and Spanish output names; existing scripts run unchanged. They are listed in
  `?tmle2t_es` with their English equivalents.
* `learner_hapc_trat()` / `learner_hapc_treat()` now call `hapc::cv.hapc.treat()` (hapc >=
  2.7.1.9000) instead of hapc internals. Predictions are bit-identical to 1.0.1
  (`tests/testthat/test-learner-hapc-trat.R`).
* Learners accept `label` (English) as well as `etiqueta`; the third argument of
  `learner_glm()`, `learner_hapc()` and `learner_gam()` is now called `newdata` (it is passed by
  position everywhere). `learner_gam()` gains `treat` and `min_events_inter` (Spanish names kept
  as aliases).
* New vignette `vignette("tmle2t")`.

# tmle2t 1.0.1 (2026-11-04)

* `mtp_2t()`: r = 1 at a time point that is not shifted (shift at visit 1 only).

# tmle2t 1.0.0 (2026-10-28)

* First package version of the code written for a two-visit cohort analysis: `tmle_2t`, `ipsi_2t`, `mtp_2t`, learners,
  cross-fitting, diagnostics and the validation process.
