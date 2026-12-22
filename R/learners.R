## A GLM-only installation needs no compiled or remote packages. Check outside
## tryCatch so that an absent HAPC dependency cannot return a constant prediction.
.check_hapc <- function() {
  if (!requireNamespace("hapc", quietly = TRUE) || !requireNamespace("glmnet", quietly = TRUE) ||
      utils::packageVersion("hapc") < "2.7.1.9000")
    stop("Install hapc >= 2.7.1.9000 and glmnet, or specify learner = learner_glm.")
}

## Learners: learner(X, Y, nuevos, ...) ajusta P(Y = 1 | X) con Y en [0, 1] (etiquetas blandas
## permitidas) y devuelve una lista de predicciones, una por cada matriz de `nuevos`. Así cada
## regresión se ajusta UNA vez y predice bajo varias intervenciones a la vez. Los que aceptan
## `etiqueta` anotan cada ajuste en el registro que lee diagnostico_hapc().

.tmle_log <- new.env()
.tmle_log$ajustes <- list()

#' @rdname tmle2t_es
#' @export
diagnostico_hapc <- function() do.call(rbind, .tmle_log$ajustes)

#' @rdname tmle2t_es
#' @export
reiniciar_diagnostico <- function() { .tmle_log$ajustes <- list(); invisible(NULL) }

#' Learners for the treatment, censoring and outcome models
#'
#' All learners have the signature `learner(X, Y, newdata, ...)`: they fit P(Y = 1 | X) with
#' Y in \[0, 1\] (logistic regression with soft labels, so bounded continuous outcomes work)
#' and return a list with one vector of predictions per element of `newdata`. Each regression
#' is thus fitted once and predicted under several interventions at a time.
#' * `learner_glm`: main-terms logistic regression (quasibinomial). Reference and validation.
#' * `learner_hapc`: HAPC (HAL kernel of degree `max_degree`, `n^npc_pot` principal components,
#'   lasso with `nfolds`-fold CV over an extendable lambda grid), via [hapc::cv.hapc()]. It
#'   shrinks rare treatments: do not use it when treatment is rare.
#' * `learner_hapc_treat`: HAPC with the treatment columns (`treat`, a regex) outside the
#'   kernel and unpenalised, via [hapc::cv.hapc.treat()]. Recommended with rare treatments,
#'   together with `g2_by_A1 = TRUE`. The treatment effect is additive on the logit scale.
#' * `learner_stratified`: one fit of `base` per observed combination of the binary treatment
#'   columns (A1, A2), without those columns; strata with fewer than `min_n` rows use a joint
#'   fit.
#' * `learner_gam`: mgcv with penalised splines (REML, `select = TRUE`), treatment x `modif`
#'   interactions (only with `min_eventos_inter` events of each class among the treated) and
#'   continuous covariates clamped to the training range when predicting.
#'
#' Fits of hapc, hapc_treat and gam are recorded in [fit_log()]. If a fit fails, hapc returns
#' the mean (`error_mean`) and gam falls back to glm (`glm_fallback`).
#' @param X data.frame (or matrix) of training covariates.
#' @param Y vector in \[0, 1\].
#' @param max_degree,npc_pot,nfolds,log_lambda_min,log_lambda_max,grid_length,extend_grid
#'   hapc parameters (see [hapc::cv.hapc()]); the number of components is `floor(n^npc_pot)`.
#' @param k basis dimension of the gam splines.
#' @param modif regex of the columns that modify the treatment effect in gam.
#' @param min_events_inter minimum events of each class among the treated to include the
#'   interactions in gam.
#' @param etiqueta,trat,min_eventos_inter Spanish aliases of `label`, `treat` and
#'   `min_events_inter`.
#' @return list of numeric vectors, one per element of `newdata`.
#' @name learners
#' @export
learner_glm <- function(X, Y, newdata) {   # para validar contra ltmle(SL.library = "glm")
  nuevos <- newdata
  d <- data.frame(Y = Y, X)
  f <- suppressWarnings(glm(Y ~ ., data = d, family = quasibinomial()))
  lapply(nuevos, \(N) as.numeric(predict(f, newdata = data.frame(N), type = "response")))
}


#' @rdname learners
#' @export
learner_hapc <- function(X, Y, newdata, max_degree = 2L, npc_pot = 0.7, nfolds = 5L,
                         log_lambda_min = -8, log_lambda_max = -1, grid_length = 15L,
                         extend_grid = 3L, label = "", etiqueta = label) {
  .check_hapc()
  nuevos <- newdata
  X <- as.matrix(X); storage.mode(X) <- "double"
  cons <- apply(X, 2, \(x) length(unique(x)) <= 1)        # columnas constantes fuera
  X <- X[, !cons, drop = FALSE]
  nuevos <- lapply(nuevos, \(N) { N <- as.matrix(N)[, !cons, drop = FALSE]; storage.mode(N) <- "double"; N })
  if (sd(Y) < 1e-12 || ncol(X) == 0) return(lapply(nuevos, \(N) rep(mean(Y), nrow(N))))
  todos <- do.call(rbind, nuevos)
  t0 <- Sys.time()
  ## si el ajuste falla (p. ej. glmnet sin converger con etiquetas casi deterministas), se usa
  ## la media y se anota como error_media en el diagnóstico, en vez de abortar la ejecución
  cv <- tryCatch(withCallingHandlers(
    hapc::cv.hapc(X, Y, family = "binomial", norm = "1", max_degree = max_degree,
                  npcs = max(1L, floor(nrow(X)^npc_pot)), nfolds = nfolds,
                  log_lambda_min = log_lambda_min, log_lambda_max = log_lambda_max,
                  grid_length = grid_length, extend_grid = extend_grid, predict = todos),
    warning = function(w) if (grepl("Non-binary labels", conditionMessage(w))) invokeRestart("muffleWarning")),
    error = function(e) list(best_lambda = NA_real_, lambda_position = "error_media", n_extend = NA_integer_,
                             predictions = rep(mean(Y), nrow(todos))))
  .tmle_log$ajustes[[length(.tmle_log$ajustes) + 1]] <- data.frame(
    modelo = etiqueta, n = nrow(X), p = ncol(X), lambda = cv$best_lambda,
    posicion = cv$lambda_position, ampliaciones = cv$n_extend, edf = NA_real_, pen_trat = NA_real_, media_Y = mean(Y),
    segundos = round(as.numeric(Sys.time() - t0, units = "secs")))
  trozos <- rep(seq_along(nuevos), vapply(nuevos, nrow, 1L))
  unname(split(as.numeric(cv$predictions), trozos))
}

## Learner intermedio entre glm (lineal) y hapc: glm con splines penalizados (mgcv, REML) e
## interacciones tratamiento x LDL. Las columnas con >= 10 valores distintos entran como
## s(x, k = 5) con select = TRUE, así que cada spline puede encogerse hasta lo lineal o hasta
## desaparecer (importa en los modelos de tratamiento, con pocos inicios). El resto, lineal.
## Interacciones lineales de cada columna de tratamiento (A1, A2) con cada columna de LDL (el
## efecto puede depender del nivel de LDL), solo si entre los tratados hay al menos
## min_eventos_inter eventos de cada clase (desde el 29-oct). Al predecir, las covariables
## continuas se acotan al rango de entrenamiento. Si gam falla, se usa glm y se anota fallo_glm.
## Diagnóstico en diagnostico_hapc(): posicion = "gam" o "fallo_glm", edf = grados de libertad.
#' @rdname learners
#' @export
learner_gam <- function(X, Y, newdata, k = 5L, treat = "^A[0-9]+$", modif = "ldl", min_events_inter = 10,
                        label = "", etiqueta = label, trat = treat, min_eventos_inter = min_events_inter) {
  nuevos <- newdata
  X <- as.data.frame(X)
  cons <- vapply(X, \(x) length(unique(x)) <= 1, TRUE)
  X <- X[, !cons, drop = FALSE]
  nuevos <- lapply(nuevos, \(N) as.data.frame(N)[, names(X), drop = FALSE])
  if (sd(Y) < 1e-12 || ncol(X) == 0) return(lapply(nuevos, \(N) rep(mean(Y), nrow(N))))
  cont <- vapply(X, \(x) length(unique(x)) >= 10, TRUE)
  ## al predecir fuera de la muestra de ajuste (cross-fitting), los splines extrapolan: cada
  ## columna continua se acota al rango de entrenamiento (sin esto, con cv = 5 el modelo de
  ## censura llegaba a la cota c_min y los pesos del IPSI se disparaban)
  for (v in names(X)[cont]) {
    r <- range(X[[v]])
    nuevos <- lapply(nuevos, \(N) { N[[v]] <- pmin(pmax(N[[v]], r[1]), r[2]); N })
  }
  ta <- names(X)[grepl(trat, names(X))]
  md <- names(X)[grepl(modif, names(X)) & cont]
  ## interacciones tratamiento x LDL solo con al menos min_eventos_inter eventos de cada clase
  ## entre los tratados: con menos (p. ej. censura en V3 entre los pocos que empiezan) hay casi
  ## separación, el coeficiente de la interacción se dispara y, fuera de pliegue, el modelo de
  ## censura predecía casi 0 a quien siguió observado (pesos del IPSI enormes)
  ta <- ta[vapply(ta, function(a) {
    t1 <- X[[a]] == 1
    min(sum(Y[t1]), sum(1 - Y[t1])) >= min_eventos_inter
  }, TRUE)]
  terminos <- c(sprintf("s(%s, k = %d, bs = \"cr\")", names(X)[cont], k), names(X)[!cont],
                if (length(ta) && length(md)) as.vector(outer(ta, md, paste, sep = ":")))
  f <- reformulate(terminos, response = "Y")
  d <- data.frame(Y = Y, X)
  t0 <- Sys.time()
  m <- tryCatch(suppressWarnings(mgcv::gam(f, data = d, family = quasibinomial(), method = "REML",
                                           select = TRUE)),
                error = function(e) NULL)
  pos <- if (is.null(m)) "fallo_glm" else "gam"
  if (is.null(m)) m <- suppressWarnings(glm(Y ~ ., data = d, family = quasibinomial()))
  .tmle_log$ajustes[[length(.tmle_log$ajustes) + 1]] <- data.frame(
    modelo = etiqueta, n = nrow(X), p = ncol(X), lambda = NA_real_, posicion = pos,
    ampliaciones = NA_integer_, edf = if (pos == "gam") round(sum(m$edf), 1) else NA_real_, pen_trat = NA_real_,
    media_Y = mean(Y), segundos = round(as.numeric(Sys.time() - t0, units = "secs")))
  lapply(nuevos, \(N) as.numeric(suppressWarnings(predict(m, newdata = N, type = "response"))))
}

## Variante de learner_hapc para los tratamientos raros. En el núcleo HAL, una columna binaria
## rara vive en componentes de varianza pequeña, que el lasso sobre
## U diag(d) penaliza mucho: Q acaba ignorando el tratamiento y g2 infraestima la continuación
## Aquí las columnas de tratamiento (trat) salen del núcleo y entran aparte,
## sin penalizar (glmnet con penalty.factor = pen_trat = 0), junto a las componentes del núcleo
## de las demás covariables. Hace falta 0 de verdad: con un tratamiento raro el gradiente de su
## coeficiente es del orden de la prevalencia por el efecto, así que incluso un factor
## 0,1 lo deja en 0. Con una separación casi perfecta (p. ej. A1 -> A2 sin estratificar) glmnet
## no converge y devuelve un modelo vacío; entonces se reintenta con 0,01, 0,03, 0,1, 0,3 y 1, y
## se anota el factor usado en la columna `pen_trat` del diagnóstico. El efecto del tratamiento
## queda aditivo en el logit, como en glm; la parte de las covariables es la de hapc. Misma CV
## (5 folds, semilla de folds 12345, como cv.hapc), misma rejilla de lambda que learner_hapc y la
## misma ampliación cuando el óptimo cae en un borde (extend_grid = 3; hacia arriba, hasta
## lambda_max, el modelo sin componentes). Usa funciones internas de hapc 2.7.1
## (.hapc_kernel_basis, .hapc_basis_xtilde, .hapc_basis_predictor).
## `lineal` (31-oct): regex de covariables que entran además como términos lineales sin penalizar
## (tipificadas, factor 0), sin salir del núcleo. El lasso encoge entonces las componentes hacia
## la logística lineal en vez de hacia la media. Pensado para los modelos de g con tratamiento raro
## (sin columnas de tratamiento, que sin `lineal` son hapc puro) (validación por simulación). Con pocos
## eventos y separación, los términos sin penalizar pueden divergir como en glm.
#' @rdname tmle2t_es
#' @export
learner_hapc_trat <- function(X, Y, nuevos, trat = "^A[0-9]+$", pen_trat = 0, lineal = NULL, max_degree = 2L, npc_pot = 0.7,
                              nfolds = 5L, log_lambda_min = -8, log_lambda_max = -1,
                              grid_length = 15L, extend_grid = 3L, label = "", etiqueta = label) {
  .check_hapc()
  X <- as.matrix(X); storage.mode(X) <- "double"
  cons <- apply(X, 2, \(x) length(unique(x)) <= 1)
  X <- X[, !cons, drop = FALSE]; rownames(X) <- NULL
  nuevos <- lapply(nuevos, \(N) { N <- as.matrix(N)[, colnames(X), drop = FALSE]; storage.mode(N) <- "double"; rownames(N) <- NULL; N })
  es_t <- grepl(trat, colnames(X))
  es_l <- if (is.null(lineal)) rep(FALSE, ncol(X)) else grepl(lineal, colnames(X)) & !es_t
  if (!any(es_t) && !any(es_l)) return(learner_hapc(X, Y, nuevos, max_degree = max_degree, npc_pot = npc_pot,
                                      nfolds = nfolds, log_lambda_min = log_lambda_min,
                                      log_lambda_max = log_lambda_max, grid_length = grid_length,
                                      extend_grid = extend_grid, etiqueta = etiqueta))
  if (sd(Y) < 1e-12 || all(es_t)) return(learner_glm(X, Y, nuevos))
  todos <- do.call(rbind, nuevos)
  t0 <- Sys.time()
  ## motor en hapc (>= 2.7.1.9000): mismo algoritmo que la versión 1.0.1, resultados idénticos
  ## (test-learner-hapc-trat.R)
  cv <- hapc::cv.hapc.treat(X[, !es_t, drop = FALSE], Y, A = X[, es_t, drop = FALSE],
                            linear = es_l[!es_t], penalty_factor = pen_trat, max_degree = max_degree,
                            npcs = max(1L, floor(nrow(X)^npc_pot)), log_lambda_min = log_lambda_min,
                            log_lambda_max = log_lambda_max, grid_length = grid_length, nfolds = nfolds,
                            extend_grid = extend_grid, predict = todos[, !es_t, drop = FALSE],
                            predict_A = todos[, es_t, drop = FALSE])
  .tmle_log$ajustes[[length(.tmle_log$ajustes) + 1]] <- data.frame(
    modelo = etiqueta, n = nrow(X), p = ncol(X), lambda = cv$best_lambda,
    posicion = cv$lambda_position, ampliaciones = cv$n_extend, edf = NA_real_, pen_trat = cv$penalty_factor,
    media_Y = mean(Y), segundos = round(as.numeric(Sys.time() - t0, units = "secs")))
  trozos <- rep(seq_along(nuevos), vapply(nuevos, nrow, 1L))
  unname(split(cv$predictions, trozos))
}

## Estratificado por el tratamiento: un ajuste del learner base (hapc por defecto) en cada
## combinación observada de las columnas de tratamiento binarias (A1, A2), sin esas columnas, y
## cada fila nueva se predice con el ajuste de su combinación. Así E(Y | A = a, ·) es libre en
## cada brazo (todas las interacciones A x covariables) y nada queda sin penalizar. Un estrato
## con menos de `min_n` filas de entrenamiento, o sin filas (p. ej. (A1, A2) = (1, 0)), se
## predice con un único ajuste conjunto del learner base con las columnas de tratamiento dentro.
## Sin columnas de tratamiento (modelos de g sobre W) es el learner base.
#' @rdname tmle2t_es
#' @export
learner_estrat <- function(X, Y, nuevos, base = learner_hapc, trat = "^A[0-9]+$", min_n = 30L,
                           label = "", etiqueta = label) {
  X <- as.data.frame(X); nuevos <- lapply(nuevos, as.data.frame)
  es_t <- grepl(trat, names(X)) & vapply(X, \(x) all(x %in% c(0, 1)), TRUE)
  arg_et <- .label_arg(base)
  llama <- function(Xa, Ya, Na, et) do.call(base, c(list(Xa, Ya, Na), if (!is.null(arg_et)) stats::setNames(list(et), arg_et)))
  if (!any(es_t)) return(llama(X, Y, nuevos, etiqueta))
  clave <- function(D) do.call(paste, c(unname(as.list(D[, es_t, drop = FALSE])), sep = ""))
  kx <- clave(X); kn <- lapply(nuevos, clave)
  out <- lapply(nuevos, \(N) rep(NA_real_, nrow(N)))
  conjunto <- NULL
  for (s in unique(unlist(kn))) {
    tr <- kx == s
    if (sum(tr) >= min_n) {
      ## las filas de este estrato de todos los `nuevos`, apiladas en una sola predicción
      quien <- rep(seq_along(nuevos), vapply(kn, \(k) sum(k == s), 1L))
      Ns <- do.call(rbind, lapply(seq_along(nuevos), \(j) nuevos[[j]][kn[[j]] == s, !es_t, drop = FALSE]))
      p <- if (sd(Y[tr]) < 1e-12) rep(mean(Y[tr]), nrow(Ns))
           else llama(X[tr, !es_t, drop = FALSE], Y[tr], list(Ns), sprintf("%s_A%s", etiqueta, s))[[1]]
      for (j in seq_along(nuevos)) out[[j]][kn[[j]] == s] <- p[quien == j]
    } else {
      if (is.null(conjunto)) conjunto <- llama(X, Y, nuevos, sprintf("%s_conjunto", etiqueta))
      for (j in seq_along(nuevos)) out[[j]][kn[[j]] == s] <- conjunto[[j]][kn[[j]] == s]
    }
  }
  out
}

## nombre del argumento de etiqueta de un learner: "label" (API en inglés), "etiqueta" o NULL
.label_arg <- function(f) {
  nm <- names(formals(f))
  if ("label" %in% nm) "label" else if ("etiqueta" %in% nm) "etiqueta" else NULL
}
