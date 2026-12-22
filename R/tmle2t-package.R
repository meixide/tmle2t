#' tmle2t: two-time-point longitudinal causal estimators with cross-fitting
#'
#' Estimators of the effects of treatment strategies at one or two time points with censoring, for
#' target trial emulation with observational cohorts: LTMLE of static-threshold and realistic
#' dynamic rules ([tmle_rules()], [threshold_rule()]) with a working MSM over the threshold
#' ([msm_threshold()]); incremental propensity score interventions on the odds, with the effect
#' per additional person treated ([ipsi_odds()]); and modified treatment policies for a
#' continuous treatment ([mtp_shift()]). Learners: [learners] (glm, gam, hapc, hapc with
#' unpenalised treatment, stratified). Cross-fitting with `cv`, diagnostics ([fit_log()],
#' [learner_diagnostics()], [support_by_band()]) and the simulated validation process
#' ([simulate_rare_treatment()], [truth_rules()]).
#'
#' Use [placa_reloj()] for a baseline plaque odds contrast with a follow-up clock.
#' Start with `vignette("tmle2t")`. Simulation checks: [simulate_rare_treatment()], [truth_rules()] and the tests.
#' The Spanish names of version 1.0.x remain available, see [tmle2t_es].
#' @keywords internal
#' @importFrom stats glm glm.fit predict quasibinomial reformulate sd
"_PACKAGE"

utils::globalVariables(c("banda", "pct", "centro", "etiqueta", "color_txt", "lbl"))
