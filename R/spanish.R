#' Spanish names (kept for compatibility)
#'
#' Until version 1.0.1 the package API was in Spanish. The Spanish functions are still exported
#' and behave exactly as before (same arguments, same output names: `resumen`, `por_regla`,
#' `estimacion`, `inf95`, `dif_natural`, ...), so analysis scripts written for 1.0.x keep
#' working. New code should use the English API; the English functions call these ones, so
#' both give identical numbers.
#'
#' | Spanish (1.0.x) | English (>= 1.1.0) |
#' |---|---|
#' | `tmle_2t(datos, W, L2, reglas, ..., g2_por_A1, semilla_cv)` | [tmle_rules()] (`data`, `rules`, `g2_by_A1`, `seed_cv`) |
#' | `contrastes_2t(fit, reglas, referencia)` | [contrast_rules()] |
#' | `regla_umbral(x1, x2, theta, alpha)` | [threshold_rule()] |
#' | `msm_theta(fit, reglas, theta, h, centro, escala)` | [msm_threshold()] (`center`, `scale`) |
#' | `ipsi_2t(..., por_tratado)` | [ipsi_odds()] (`per_treated`) |
#' | `mtp_2t(..., desplazar, rasgos)` | [mtp_shift()] (`shift`, `features`) |
#' | `reescalar_resumen(resumen, rango)` | [rescale_summary()] |
#' | `crear_folds(datos, K, semilla, estratos)` | [make_folds()] |
#' | `learner_hapc_trat(..., trat, pen_trat, lineal)` | [learner_hapc_treat()] (`treat`, `pen_treat`, `linear`) |
#' | `learner_estrat(..., base, trat, min_n)` | [learner_stratified()] |
#' | `diagnostico_hapc()`, `reiniciar_diagnostico()` | [fit_log()], [reset_fit_log()] |
#' | `diagnostico_learners(..., escala)` | [learner_diagnostics()] (`scale`) |
#' | `soporte_por_banda`, `formatear_soporte`, `grafico_soporte` | [support_by_band()], [format_support()], [plot_support()] |
#' | `simular_tratamiento_raro`, `verdad_reglas`, `verdad_ipsi` | [simulate_rare_treatment()], [truth_rules()], [truth_ipsi()] |
#'
#' Output names of the English functions: `summary`, `by_rule`, `by_delta`, `estimate`,
#' `lower95`, `upper95`, `diff_natural`, `se_diff`, `diff_lower95`, `diff_upper95`,
#' `max_weight`, `n_eff`, `start_V2`, `start_V3`, `treated_V3`, `tau_lower95`, ... (the
#' dictionary is `tmle2t:::.dic_en`).
#'
#' @param datos,reglas,g2_por_A1,semilla_cv,referencia,centro,escala,por_tratado,desplazar,rasgos,resumen,rango,semilla,estratos,nuevos,trat,pen_trat,lineal,etiqueta,cortes,min_recuento,modelo,nombre_x,titulo,subtitulo,nota
#'   Spanish names of the arguments of the English functions (see the table).
#' @param W,L2,learner,g_min,cv,folds,fit,x1,x2,theta,alpha,h,elig1,elig2,deltas,c_min,K,X,Y,max_degree,npc_pot,nfolds,log_lambda_min,log_lambda_max,grid_length,extend_grid,label,base,min_n,learners,elig,alphas,x,n,thetas,N
#'   as in the English functions.
#' @return As the English counterparts, with Spanish output names.
#' @name tmle2t_es
#' @keywords internal
NULL
