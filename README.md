# tmle2t

Two-time-point longitudinal causal estimators with cross-fitting, for target trial emulation
in observational cohorts with one or two treatment decisions and loss to follow-up.

The two-decision model uses the following nodes in temporal order.

`W -> C2 -> A1 -> L2 -> C3 -> A2 -> Y`.

| Function | Estimand |
|---|---|
| `tmle_rules()`, `threshold_rule()`, `contrast_rules()` | Mean outcome under static-threshold and realistic dynamic rules (longitudinal TMLE) |
| `msm_threshold()` | Working marginal structural model over the rule threshold |
| `ipsi_odds()` | Incremental propensity score interventions on the odds (Kennedy 2019), with the effect per additional person treated |
| `placa_reloj()` | One V3 clock contrast under a change in the odds of V1 plaque presence |
| `mtp_shift()` | Modified treatment policies for a continuous treatment (Díaz et al. 2023) |

The estimands are means, risks and their differences.

Learners: `learner_glm`, `learner_gam`, `learner_hapc` and `learner_hapc_treat` (highly
adaptive PCA lasso with the treatment columns unpenalised, from
[hapc](https://github.com/meixide/hapc)), plus `learner_stratified`. Cross-fitting with `cv`.
Diagnostics: `fit_log()`, `learner_diagnostics()`, `support_by_band()`. Simulation tools:
`simulate_rare_treatment()`, `truth_rules()`, `truth_ipsi()`.

## Install

In a fresh session of R 4.1 or later, install the release once.

```r
install.packages("https://github.com/meixide/tmle2t/releases/download/v1.2.1/tmle2t_1.2.1.tar.gz", repos = NULL, type = "source")
```

The GLM workflow uses only packages included with R. For a self-contained example
with synthetic data, run `example(placa_reloj, package = "tmle2t")`.

## Baseline plaque and a follow-up clock

Use long data with one row per person and visit. `id` and `visita` are the
default keys, with `SEQN` and `visit` as alternatives. Supply the numeric clock
at V1 and V3, a 0/1 plaque indicator at V1 and a character vector of baseline
covariate names. Other visits are ignored.

```r
covars <- c("age", "sex")  # replace with your column names
tmle2t::placa_reloj(data = datos, Y = "ageaccelgrim", A = "tener_placa", W = covars)
```

For the second clock, use `Y = "Dunedinpac"` or `Y = "DunedinPACE"`. The function
adds the corresponding V1 clock once and compares the V3 means under modified
and natural baseline plaque distributions. By default, `delta = 0.8` multiplies
the conditional odds of plaque by 0.8. The resulting prevalence depends on the
sample. The output is one row with `estimate`, `lower95` and `upper95` on the
original clock scale. Use `diagnostico = TRUE` to display aggregate diagnostics.

This is a standardized statistical contrast. Causal interpretation requires a
well-defined intervention, appropriate timing, confounding control and assumptions
about missing follow-up. See `?tmle2t::placa_reloj` for details.

## Optional learners

To use HAPC learners, install the following additional packages.

```r
install.packages(c("remotes", "glmnet"))
remotes::install_github("meixide/hapc")
```

## Start

```r
library(tmle2t)
vignette("tmle2t")
```

The Spanish names of version 1.0.x (`tmle_2t`, `ipsi_2t`, `mtp_2t`, ...) remain available as
aliases; see `?tmle2t_es`.

## Licence

MIT.

## One decision in two visits

`one_time = TRUE` in the English API uses one row per person, baseline W, one
exposure A1, optional follow-up indicator C2 and a bounded Y. All are eligible by
default. Supply `censoring = "before"` when A1 and Y are observed together at
follow-up, or `"after"` when A1 is measured at entry. These require follow-up
support and conditional independent censoring given W or (W, A1), respectively.
The ordering supplied to the estimator is a scientific assumption.

```r
set.seed(12)
x <- rnorm(500)
a <- rbinom(500, 1, plogis(x))
d <- data.frame(x, A1 = a, Y = plogis(x + a + rnorm(500)))
i <- ipsi_odds(d, "x", one_time = TRUE, censoring = "after", deltas = c(.5, 1, 2),
               learner = learner_glm, cv = 5)
i$summary[, c("delta", "probability", "diff_natural", "se_diff", "n_eff")]
d$A1 <- rexp(500)
down <- function(a, h, delta) ifelse(a > delta, a - delta, a)
m <- mtp_shift(d, "x", one_time = TRUE, shift = down, deltas = c(0, .2),
               learner = learner_glm, cv = 5, support_only = TRUE)
m$summary
```

With `support_only = TRUE`, the outcome can be absent. Treatment ratios and
follow-up weights are estimated using the same folds as for estimation. The
one-step contrasts use the difference of the two influence curves. For a
continuous outcome use `rescale_summary(fit$summary, limits)` after mapping Y
to [0,1] with those limits. GLM requires only R. To use the HAPC learners,
install glmnet and hapc >= 2.7.1.9000.
