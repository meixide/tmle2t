# tmle2t

Two-time-point longitudinal causal estimators with cross-fitting, for target trial emulation
in observational cohorts with two treatment decisions and loss to follow-up.

Nodes, in temporal order: `W -> C2 -> A1 -> L2 -> C3 -> A2 -> Y`.

| Function | Estimand |
|---|---|
| `tmle_rules()`, `threshold_rule()`, `contrast_rules()` | Mean outcome under static-threshold and realistic dynamic rules (longitudinal TMLE) |
| `msm_threshold()` | Working marginal structural model over the rule threshold |
| `ipsi_odds()` | Incremental propensity score interventions on the odds (Kennedy 2019), with the effect per additional person treated |
| `mtp_shift()` | Modified treatment policies for a continuous treatment (Díaz et al. 2023) |

Estimands are means, risks and their differences; no hazard ratios.

Learners: `learner_glm`, `learner_gam`, `learner_hapc` and `learner_hapc_treat` (highly
adaptive PCA lasso with the treatment columns unpenalised, from
[hapc](https://github.com/meixide/hapc)), plus `learner_stratified`. Cross-fitting with `cv`.
Diagnostics: `fit_log()`, `learner_diagnostics()`, `support_by_band()`. Simulation tools:
`simulate_rare_treatment()`, `truth_rules()`, `truth_ipsi()`.

## Install

```r
install.packages("remotes")
remotes::install_github("meixide/tmle2t")   # also installs hapc from GitHub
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
