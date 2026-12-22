## English API (tmle2t >= 1.1.0). The estimators are implemented once, in the original
## Spanish functions for two decisions. The new one-decision path is in one_time.R.
## For two decisions the English functions translate argument and output
## names. The Spanish names remain exported as aliases (see ?tmle2t_es) so that existing
## analysis scripts keep working unchanged. Numerical results are identical by construction
## (tests/testthat/test-english.R).

## ---- translation of output names ----------------------------------------------------------
.dic_en <- c(
  resumen = "summary", por_regla = "by_rule", por_delta = "by_delta",
  estimador = "estimand", estimacion = "estimate", inf95 = "lower95", sup95 = "upper95",
  regla = "rule", referencia = "reference", dif = "diff",
  cambios = "changes", sigue = "followers", g_cuantiles = "g_quantiles",
  dif_natural = "diff_natural", se_dif = "se_diff", max_peso = "max_weight", n_efectivo = "n_eff",
  inicio_V2 = "start_V2", inicio_V3 = "start_V3", trat_V3 = "treated_V3", dif_trat = "diff_treated",
  se_dif_trat = "se_diff_treated", tau_inf95 = "tau_lower95", tau_sup95 = "tau_upper95",
  dif_inf95 = "diff_lower95", dif_sup95 = "diff_upper95",
  trat = "treated", ic_trat = "ic_treated", p_inicio_V2 = "p_start_V2", p_inicio_V3 = "p_start_V3",
  intervencion = "intervention",
  media_r = "mean_r", desplazados = "shifted", media_r1 = "mean_r1", media_r2 = "mean_r2",
  desplazados_V1 = "shifted_V1", desplazados_V2 = "shifted_V2",
  parametro = "parameter", curva = "curve", msm_inf95 = "msm_lower95", msm_sup95 = "msm_upper95",
  centro = "center", escala = "scale",
  modelo = "model", posicion = "position", ampliaciones = "n_extend", pen_trat = "pen_treat",
  media_Y = "mean_Y", segundos = "seconds",
  g1_media = "g1_mean", g1_menor_001 = "g1_below_001", g2_con_A1 = "g2_with_A1",
  g2_sin_A1 = "g2_without_A1", g2_sin_A1_estrat = "g2_without_A1_strat",
  Q2_dif = "Q2_diff", Q1_dif = "Q1_diff",
  rejilla = "grid", verdad = "truth", verdad_dif = "truth_diff",
  tabla = "table", segmentos = "segments", totales = "totals", niveles_g = "g_levels",
  cortes = "cuts", paso = "step", banda = "band", n_empieza = "n_start", g_mediana = "g_median",
  empiezan = "starters", empiezan_pct = "starters_pct")

.en_names <- function(nm) {
  if (is.null(nm)) return(nm)
  hit <- nm %in% names(.dic_en)
  nm[hit] <- .dic_en[nm[hit]]
  nm <- sub("^menor_", "below_", nm)
  nm
}

## translates names of data frames, lists and named vectors, recursively; vectors of
## individual values (influence curves) are untouched
.en <- function(x, depth = 0L) {
  if (depth > 4L) return(x)
  if (is.data.frame(x)) { names(x) <- .en_names(names(x)); return(x) }
  if (is.list(x)) {
    cl <- class(x)
    x <- lapply(x, .en, depth = depth + 1L)
    names(x) <- .en_names(names(x))
    if (!identical(cl, "list")) class(x) <- cl
    return(x)
  }
  if (is.atomic(x) && !is.null(names(x)) && !is.matrix(x)) names(x) <- .en_names(names(x))
  x
}

## English fit -> structure read by the Spanish helpers (only psi and ic are used)
.as_es_fit <- function(fit) if (!is.null(fit$by_rule)) list(por_regla = fit$by_rule) else fit

## ---- estimators ------------------------------------------------------------------------------

#' TMLE for dynamic treatment rules with two time points
#'
#' Longitudinal TMLE of \eqn{E[Y^{d}]} for each rule \eqn{d = (a_1, a_2)}, with censoring
#' intervened on (everybody stays under follow-up), and of the contrast between the first two
#' rules. The data have one row per person and the nodes, in temporal order,
#' `W -> C2 -> A1 -> L2 -> C3 -> A2 -> Y`.
#'
#' The treatment and censoring models and the outcome regression at the second time point are
#' fitted once and predicted under the four combinations of \eqn{(a_1, a_2)}; each rule adds a
#' single fit of the first-time-point regression. With `cv > 1` (or `folds`) every model is
#' cross-fitted (CV-TMLE): predictions used in the targeting steps and in the influence curve
#' come from models fitted without the person's fold. Recommended with adaptive learners.
#'
#' Variance by the influence curve; the cumulative treatment/censoring probability is bounded
#' below by `g_min` (as `gbounds` in ltmle). With `learner_glm` the estimate coincides with
#' `ltmle` to six decimals (see the package tests).
#'
#' @param data data.frame, one row per person, with columns `W`, `C2` (1 = observed at visit
#'   2), `A1`, `L2`, `C3`, `A2` and `Y` in \[0, 1\]; `A1`, `L2` may be NA when `C2 = 0`, and
#'   `A2`, `Y` when `C3 = 0`, but not otherwise.
#' @param W,L2 names of the baseline covariates and of the covariates measured at visit 2.
#' @param rules named list of rules. A rule is `function(data)` or `function(data, g)` returning
#'   an n x 2 matrix `(a1, a2)`; with two arguments it receives the estimated treatment
#'   mechanism, `g$g1` = P(A1 = 1 | W) and `g$g2(a1)` = P(A2 = 1 | W, A1 = a1, L2), which is
#'   what realistic rules use. See [threshold_rule()].
#' @param learner a learner, see [learners].
#' @param g_min lower bound of the cumulative probability of following the rule.
#' @param g2_by_A1 if TRUE, P(A2 = 1 | ...) is fitted by strata of A1: the observed mean among
#'   A1 = 1 (continuation is almost deterministic) and the learner without A1 among A1 = 0.
#'   Recommended with rare treatments.
#' @param cv number of cross-fitting folds (1 = no cross-fitting).
#' @param folds given folds (integer vector, one per person); overrides `cv`.
#' @param seed_cv seed of [make_folds()].
#' @return A list with
#'   * `summary`: one row per rule (and `ATE`, first minus second rule) with `estimate`, `se`,
#'     `lower95`, `upper95`;
#'   * `by_rule`: per rule, `psi`, influence curve `ic`, `plugin`, fluctuation `eps`,
#'     `followers` (people following the rule to the end), `g_trunc` (fraction of truncated
#'     cumulative g), `g_quantiles`, and `changes` (realistic rules);
#'   * `folds`.
#' @seealso [contrast_rules()], [msm_threshold()], [ipsi_odds()].
#' @examples
#' d <- simulate_rare_treatment(800)
#' rules <- list(t130 = threshold_rule("ldl1", "ldl2", 130, alpha = 0.05),
#'               t190 = threshold_rule("ldl1", "ldl2", 190, alpha = 0.05))
#' fit <- tmle_rules(d, W = c("sex", "age", "ldl1", "x"), L2 = c("ldl2", "x2"),
#'                   rules = rules, learner = learner_glm)
#' fit$summary
#' @export
tmle_rules <- function(data, W, L2, rules, learner = learner_hapc, g_min = 0.01, g2_by_A1 = FALSE,
                       cv = 1L, folds = NULL, seed_cv = 1L) {
  .en(tmle_2t(data, W, L2, rules, learner = learner, g_min = g_min, g2_por_A1 = g2_by_A1,
              cv = cv, folds = folds, semilla_cv = seed_cv))
}

#' Contrasts between rules
#'
#' Differences \eqn{\psi(rule) - \psi(reference)} from a [tmle_rules()] fit, with standard
#' errors from the difference of the influence curves.
#' @param fit output of [tmle_rules()].
#' @param rules names of the rules.
#' @param reference name of the reference rule, or one per element of `rules`.
#' @return data.frame with `rule`, `reference`, `diff`, `se`, `lower95`, `upper95`.
#' @export
contrast_rules <- function(fit, rules, reference) .en(contrastes_2t(.as_es_fit(fit), rules, reference))

#' Threshold rules, static-threshold or realistic
#'
#' \eqn{d_\theta}: start treatment at the first visit with `x >= theta` and stay on it (`x1` at
#' visit 1, `x2` at visit 2). With `alpha > 0`, the realistic rule \eqn{d^\alpha_\theta}: at each
#' visit it follows \eqn{d_\theta} except where the action it asks for has estimated
#' probability \eqn{g(action | history) < alpha}, where it takes the other action (in practice:
#' do not start where almost nobody starts). Then \eqn{g(d | h) \ge \alpha} at each visit and the
#' estimand is identified, at the price of depending on \eqn{g_n}: inference treats the rule as
#' fixed.
#' @param x1,x2 names of the threshold variable at visits 1 and 2.
#' @param theta threshold.
#' @param alpha level of the realistic rule (0 = pure rule).
#' @return a rule `function(data, g)` for [tmle_rules()]; its output carries the number of
#'   people whose action alpha changes at visits 2 and 3.
#' @export
threshold_rule <- function(x1, x2, theta, alpha = 0) regla_umbral(x1, x2, theta, alpha)

#' Working marginal structural model over the threshold
#'
#' Projection of the TMLE estimates of a family of threshold rules on the logistic working
#' model \eqn{logit\,\psi(\theta) = b_0 + b_1 (\theta - center)/scale}, with weights `h`. If the
#' model is wrong, \eqn{\beta} is still a well-defined parameter (the best approximation in that
#' sense). Its influence curve is \eqn{IC_\beta = M^{-1}\sum_k h_k x_k IC_k}. Projecting does
#' not identify anything new: rules without support pass their problem on to \eqn{\beta}; use
#' realistic rules (`alpha > 0`).
#' @param fit output of [tmle_rules()].
#' @param rules names (in `fit$by_rule`) of the rules of the family, in the order of `theta`.
#' @param theta thresholds.
#' @param h weights.
#' @param center,scale centring and scale of theta.
#' @return list with `coef` (b0, b1 with se, CI and p-value), `curve` (each rule's estimate and
#'   the fitted curve with delta-method CI), `ic`, `center` and `scale`.
#' @export
msm_threshold <- function(fit, rules, theta, h = rep(1, length(theta)), center = max(theta), scale = 10) {
  out <- .en(msm_theta(.as_es_fit(fit), rules, theta, h = h, centro = center, escala = scale))
  out$coef$parameter <- c("b0 (logit at theta = center)", sprintf("b1 (per %g units of theta)", scale))
  out
}

#' Incremental propensity score intervention on the odds (Kennedy 2019)
#'
#' At each visit, people who are eligible (`elig1`, `elig2`) have their odds of starting
#' treatment multiplied by `delta`; the rest follow their natural course, and censoring is
#' intervened on. With `elig = TRUE` for everybody this is the intervention of Kennedy (2019).
#' Treatment ratios are bounded by `max(delta, 1/delta)` per visit. Follow-up still needs support.
#' One-step estimator with the efficient influence function, including the term due to the
#' intervention depending on the propensity score; with `delta = 1` it reduces to AIPW with
#' IPCW.
#'
#' With `per_treated = TRUE` it also estimates \eqn{T(\delta)}, the probability of being on
#' treatment at visit 3 under the intervention, and the effect per additional person treated
#' \eqn{\tau = [\psi(\delta) - \psi(1)] / [T(\delta) - T(1)]}.
#' @inheritParams tmle_rules
#' @param elig1,elig2 logical vectors of length n: eligible at visit 1 (to start at visit 2) and
#'   at visit 2 (to start at visit 3; NA = not eligible).
#' @param deltas odds multipliers, including 1 (natural course). Positive for one decision, >= 1 for two.
#' @param c_min lower bound of the probabilities of remaining under follow-up.
#' @param one_time Set TRUE for a single treatment decision. Supply W, A1, optional
#'   C2 (1 if followed, assumed 1 if omitted) and Y in `[0,1]` if observed. Omit L2
#'   and second-decision arguments. All are eligible by default.
#' @param censoring In single-decision mode, `"before"` for W -> C2 -> A1 -> Y (A1 and
#'   Y jointly observed when C2 = 1), or `"after"` for W -> A1 -> C2 -> Y (A1 complete).
#'   The default is before for IPSI and after for MTP. Assume conditional independent
#'   censoring and positive follow-up probability given the variables preceding C2.
#' @param support_only In single-decision mode, omit outcome fitting and return
#'   weight and intervention diagnostics without using Y.
#' @param per_treated if TRUE, estimate \eqn{T(\delta)} and \eqn{\tau}.
#' @return With `one_time = TRUE`, `summary` gives the plug-in population `probability`,
#'   its change, weight diagnostics and, unless `support_only`, the mean and paired
#'   contrast with pointwise intervals. `treated` is the one-step estimate when
#'   `per_treated` is requested. `by_delta` contains individual ratios, weights and
#'   (for estimation) influence curves. `folds` gives the split. For two decisions:
#'   * `summary`: one row per delta with `psi`, `se`, `lower95`, `upper95`, `plugin`, the
#'     difference with the natural course (`diff_natural`, `se_diff`, `diff_lower95`,
#'     `diff_upper95`), weight diagnostics (`max_weight`, `n_eff`), the probability of starting
#'     under the intervention among the eligible (`start_V2`, `start_V3`), `treated_V3`,
#'     `diff_treated`, `se_diff_treated` and `tau` (`se_tau`, `tau_lower95`, `tau_upper95`);
#'   * `by_delta`: influence curves (`ic`, `ic_treated`) and diagnostics per delta;
#'   * `folds`.
#' @references Kennedy EH (2019). Nonparametric causal effects based on incremental propensity
#'   score interventions. JASA 114(526), 645-656.
#' @examples
#' set.seed(9)
#' x <- rnorm(300)
#' a <- rbinom(300, 1, plogis(x))
#' d <- data.frame(x, A1 = a, Y = plogis(x + a + rnorm(300)))
#' ipsi_odds(d, "x", one_time = TRUE, censoring = "after", deltas = c(.5, 1, 2),
#'           learner = learner_glm, cv = 3)$summary
#' d <- simulate_rare_treatment(800)
#' fit <- ipsi_odds(d, W = c("sex", "age", "ldl1", "x"), L2 = c("ldl2", "x2"),
#'                  elig1 = d$ldl1 >= 130, elig2 = d$ldl2 >= 130, deltas = c(1, 2, 5),
#'                  learner = learner_glm)
#' fit$summary[, c("delta", "psi", "diff_natural", "diff_lower95", "diff_upper95", "tau")]
#' @export
ipsi_odds <- function(data, W, L2 = NULL, elig1 = NULL, elig2 = NULL, deltas = c(1, 2, 5), learner = learner_hapc,
                      c_min = 0.01, per_treated = TRUE, g2_by_A1 = FALSE,
                      cv = 1L, folds = NULL, seed_cv = 1L, one_time = FALSE,
                      censoring = c("before", "after"), support_only = FALSE) {
  if (one_time) {
    if (length(L2) || !is.null(elig2) || g2_by_A1) stop("Omit L2, elig2 and g2_by_A1 for one_time")
    x <- .point_data(data, W, deltas, 1, learner, cv, folds, seed_cv, c_min,
                     match.arg(censoring), support_only)
    return(.point_ipsi(x, deltas, elig1, per_treated, support_only))
  }
  if (support_only || !missing(censoring)) stop("support_only and censoring require one_time = TRUE")
  if (is.null(elig1) || is.null(elig2)) stop("Supply both eligibility vectors for two decisions")
  .en(ipsi_2t(data, W, L2, elig1, elig2, deltas = deltas, learner = learner, c_min = c_min,
              por_tratado = per_treated, g2_por_A1 = g2_by_A1, cv = cv, folds = folds,
              semilla_cv = seed_cv))
}

#' Modified treatment policy with a continuous treatment
#'
#' One-step estimator with the efficient influence function (Díaz et al. 2023) for an
#' intervention that shifts the natural value of a continuous treatment,
#' `d(a, h) = shift(a, h, delta)`, at visits 1 and 2, with censoring intervened on. Node order
#' differs from [tmle_rules()]: the treatment is measured at the visit and censoring is whether
#' the person attends the next one, `W -> A1 -> C2 -> L2 -> A2 -> C3 -> Y`. Density ratios are
#' estimated by classification (stacking observed and shifted rows), which needs neither the
#' inverse of `d` nor its Jacobian and works for shifts with thresholds.
#' @inheritParams tmle_rules
#' @inheritParams ipsi_odds
#' @param data data.frame with `W`, `A1` (always observed), `C2`, `L2` and `A2` (when `C2 = 1`),
#'   `C3` and `Y` in \[0, 1\] (when `C3 = 1`).
#' @param shift `function(a, h, delta)` returning the intervened value; the identity when
#'   `delta = 0`. To shift only at visit 1, return `a` when `h` contains `A2`.
#' @param deltas intensities, including 0 (natural course).
#' @param features `function(X, delta)` transforming each design before the learner, equally on
#'   observed and shifted rows (e.g. threshold indicators); `delta = NULL` in the outcome and
#'   censoring regressions.
#' @param c_min lower bound of the probabilities of remaining under follow-up.
#' @return For one decision, as in [ipsi_odds()] with the fraction `shifted` and
#'   `mean_shift` among observed exposures in place of treatment probabilities.
#'   For two decisions, list with `summary` (one row per delta: `psi`, `se`, CI, `diff_natural` with its
#'   CI, `plugin`, `max_weight`, `n_eff`, `mean_r1`, `mean_r2`, `shifted_V1`, `shifted_V2`),
#'   `by_delta` and `folds`.
#' @references Díaz I, Williams N, Hoffman KL, Schenck EJ (2023). Nonparametric causal effects
#'   based on longitudinal modified treatment policies. JASA 118(542), 846-857.
#' @examples
#' set.seed(3)
#' d <- data.frame(x = rnorm(300), A1 = rexp(300))
#' down <- function(a, h, delta) ifelse(a > delta, a - delta, a)
#' mtp_shift(d, "x", shift = down, deltas = c(0, .1), learner = learner_glm,
#'           cv = 3, one_time = TRUE, support_only = TRUE)$summary
#' @export
mtp_shift <- function(data, W, L2 = NULL, shift, deltas = c(0, 0.5, 1), learner = learner_hapc,
                      features = function(X, delta) X, c_min = 0.01,
                      cv = 1L, folds = NULL, seed_cv = 1L, one_time = FALSE,
                      censoring = c("after", "before"), support_only = FALSE) {
  if (one_time) {
    if (length(L2)) stop("Omit L2 for one_time")
    x <- .point_data(data, W, deltas, 0, learner, cv, folds, seed_cv, c_min,
                     match.arg(censoring), support_only, features)
    return(.point_mtp(x, deltas, shift, support_only))
  }
  if (support_only || !missing(censoring)) stop("support_only and censoring require one_time = TRUE")
  .en(mtp_2t(data, W, L2, desplazar = shift, deltas = deltas, learner = learner, rasgos = features,
             c_min = c_min, cv = cv, folds = folds, semilla_cv = seed_cv))
}

#' Undo the rescaling of a continuous outcome to \[0, 1\]
#'
#' Means go back to the original scale; differences, standard errors and tau are multiplied by
#' the range.
#' @param summary `summary` of [ipsi_odds()] or [mtp_shift()] (the Spanish `resumen` also works).
#' @param range `c(min, max)` used to rescale (NULL = no rescaling).
#' @return the summary on the original scale.
#' @export
rescale_summary <- function(summary, range) {
  if (is.null(range)) return(summary)
  a <- range[1]; b <- diff(range)
  for (k in intersect(c("psi", "lower95", "upper95", "inf95", "sup95", "plugin"), names(summary)))
    summary[[k]] <- a + b * summary[[k]]
  for (k in intersect(c("se", "diff_natural", "se_diff", "diff_lower95", "diff_upper95",
                        "dif_natural", "se_dif", "dif_inf95", "dif_sup95",
                        "tau", "se_tau", "tau_lower95", "tau_upper95", "tau_inf95", "tau_sup95"),
                      names(summary)))
    summary[[k]] <- b * summary[[k]]
  summary
}

#' Cross-fitting folds
#'
#' Balanced folds within strata. By default the strata are the observed history (C2, A1, C3,
#' A2), so that every fold gets its share of the few people who start treatment.
#' @param data data.frame with columns C2, A1, C3, A2.
#' @param K number of folds; `K <= 1` returns a single fold (no cross-fitting).
#' @param seed seed.
#' @param strata optional factor of length `nrow(data)`.
#' @return integer vector of folds.
#' @export
make_folds <- function(data, K = 5L, seed = 1L, strata = NULL) crear_folds(data, K, seed, strata)

## ---- learners -----------------------------------------------------------------------------

#' @rdname learners
#' @param newdata list of data frames with the columns of `X`.
#' @param treat regex of the treatment columns.
#' @param pen_treat relative penalty of the treatment columns (0 = unpenalised).
#' @param linear regex of covariates that also enter as unpenalised linear terms (NULL = none).
#' @param label name of the fit in [fit_log()].
#' @export
learner_hapc_treat <- function(X, Y, newdata, treat = "^A[0-9]+$", pen_treat = 0, linear = NULL,
                               max_degree = 2L, npc_pot = 0.7, nfolds = 5L, log_lambda_min = -8,
                               log_lambda_max = -1, grid_length = 15L, extend_grid = 3L, label = "") {
  learner_hapc_trat(X, Y, newdata, trat = treat, pen_trat = pen_treat, lineal = linear,
                    max_degree = max_degree, npc_pot = npc_pot, nfolds = nfolds,
                    log_lambda_min = log_lambda_min, log_lambda_max = log_lambda_max,
                    grid_length = grid_length, extend_grid = extend_grid, etiqueta = label)
}

#' @rdname learners
#' @param base learner fitted within each treatment stratum (`learner_stratified`).
#' @param min_n minimum training rows to fit a stratum on its own.
#' @export
learner_stratified <- function(X, Y, newdata, base = learner_hapc, treat = "^A[0-9]+$", min_n = 30L,
                               label = "") {
  learner_estrat(X, Y, newdata, base = base, trat = treat, min_n = min_n, etiqueta = label)
}

## ---- diagnostics --------------------------------------------------------------------------

#' Log of the hapc, hapc_treat and gam fits
#'
#' One row per fit since the last `reset_fit_log()`: `model` (label; with cross-fitting it ends
#' in `_f<k>`), `n`, `p`, `lambda`, `position` of lambda in the grid (`interior`, `lower_edge`,
#' `upper_edge`, `null_model`, `error_mean` when the fit failed and the mean was used; with gam,
#' `gam` or `glm_fallback`), `n_extend` (grid extensions), `edf` (gam), `pen_treat` (penalty
#' factor actually used for the treatment), `mean_Y` and `seconds`. Always check that no lambda
#' sits on an edge of the grid.
#' @return data.frame, or NULL if there are no fits.
#' @export
fit_log <- function() {
  x <- diagnostico_hapc()
  if (is.null(x)) return(x)
  x <- .en(x)
  tr <- c(error_media = "error_mean", fallo_glm = "glm_fallback")[x$position]
  x$position <- ifelse(is.na(tr), x$position, tr)
  x
}

#' @rdname fit_log
#' @export
reset_fit_log <- function() reiniciar_diagnostico()

#' Do the learners let the treatment count?
#'
#' For each learner: mean of g1 = P(A1 = 1 | W) (overall and among `elig`) and fraction below
#' 0.01; mean of g2 with A1 = 1 (continuing) and A1 = 0 (starting), and g2 fitted without A1
#' among A1 = 0; mean of Q2(1) - Q2(0) among A1 = 0 and of Q1(1) - Q1(0) with Y regressed on W
#' and A1 among the uncensored. A learner giving 0 where glm does not is shrinking the
#' treatment. The Q differences are not causal effects. Aggregates only.
#' @inheritParams tmle_rules
#' @param learners named list of learners.
#' @param elig logical of length n for the mean of g1 in a subgroup.
#' @param scale factor multiplying `Q2_diff` and `Q1_diff` (range of a rescaled Y).
#' @return data.frame with an `observed` row and one row per learner.
#' @export
learner_diagnostics <- function(data, W, L2, learners = list(glm = learner_glm), elig = NULL, scale = 1) {
  x <- .en(diagnostico_learners(data, W, L2, learners = learners, elig = elig, escala = scale))
  x$learner[x$learner == "observado"] <- "observed"
  x
}

#' Support by band: estimated probability of starting treatment at the next visit
#'
#' Visit 1 -> 2: g1 = P(A1 = 1 | W) among those with data at visit 2, by bands of `x1`.
#' Visit 2 -> 3: P(A2 = 1 | history, A1 = 0) among those still untreated, by bands of `x2`. The
#' probability categories are the alphas of the realistic rules. Labels of the returned object
#' are in Spanish (they feed [plot_support()]).
#' @inheritParams tmle_rules
#' @param x1,x2 names of the banding variable at visits 1 and 2.
#' @param cuts band cut points.
#' @param alphas probability cut points.
#' @return object of class `soporte_2t`, for [format_support()] and [plot_support()].
#' @export
support_by_band <- function(data, W, L2, x1, x2, cuts, learner = learner_glm,
                            alphas = c(0.01, 0.025, 0.05, 0.1)) {
  soporte_por_banda(data, W, L2, x1, x2, cuts, learner = learner, alphas = alphas)
}

#' @rdname support_by_band
#' @param x output of [support_by_band()].
#' @param min_count counts below this are shown as "<min_count" (disclosure control).
#' @return `format_support`: data.frame for reporting, small counts hidden.
#' @export
format_support <- function(x, min_count = 10) .en(formatear_soporte(x, min_recuento = min_count))

#' @rdname support_by_band
#' @param model learner name for the caption.
#' @param x_label,title,subtitle,caption texts (NULL = defaults, in Spanish).
#' @return `plot_support`: a ggplot object (needs ggplot2 and scales).
#' @export
plot_support <- function(x, model = "glm", x_label = "LDL at the starting visit (mg/dL)",
                         title = NULL, subtitle = NULL, caption = NULL, min_count = 10) {
  grafico_soporte(x, modelo = model, nombre_x = x_label, titulo = title, subtitulo = subtitle,
                  nota = caption, min_recuento = min_count)
}

## ---- simulation ---------------------------------------------------------------------------

#' Simulated data with a rare treatment (validation process)
#'
#' W = (sex, age, ldl1, x), L2 = (ldl2, x2). Starting treatment is rare and depends on LDL;
#' whoever starts almost always continues; treatment lowers LDL and the risk of Y. Censoring at
#' visits 2 and 3.
#' @param n sample size.
#' @return data.frame with sex, age, ldl1, x, C2, A1, ldl2, x2, C3, A2, Y (NA after censoring).
#' @export
simulate_rare_treatment <- function(n) simular_tratamiento_raro(n)

#' True values of the simulated process
#'
#' `truth_rules`: \eqn{\psi(d^\alpha_\theta)} of [threshold_rule()] with the true g, and b1 of
#' the logistic MSM in theta (per 10 units, centred at the largest theta). `truth_ipsi`: psi,
#' T and tau of the odds IPSI with eligibility LDL >= theta. Monte Carlo with N uncensored
#' people.
#' @param thetas,alphas grid of rules.
#' @param deltas odds multipliers (including 1).
#' @param theta eligibility threshold of the IPSI.
#' @param N Monte Carlo size.
#' @return `truth_rules`: list with `grid` (theta, alpha, rule, truth, truth_diff) and `b1`.
#'   `truth_ipsi`: data.frame with delta, psi, treated, tau.
#' @export
truth_rules <- function(thetas, alphas, N = 2e6) .en(verdad_reglas(thetas, alphas, N))

#' @rdname truth_rules
#' @export
truth_ipsi <- function(deltas, theta = 130, N = 2e6) .en(verdad_ipsi(deltas, theta, N))
