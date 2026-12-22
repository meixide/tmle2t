#' Compare a V3 epigenetic clock under two distributions of baseline plaque
#'
#' Multiplies the conditional odds of plaque presence at V1 by `delta`.
#' Returns the standardized mean of the V3 clock under the modified distribution
#' minus its mean under the natural distribution, in the clock's original units.
#'
#' @param data Long data frame with one row per person and visit. Only V1 and V3
#'   are used. Column names are matched without regard to case.
#' @param Y Clock column name, `"AgeAccelGrim"`, `"DunedinPAC"` or `"DunedinPACE"`.
#'   The same numeric column supplies the baseline and follow-up measurements.
#'   If only one Dunedin spelling is available it can be used for either spelling.
#' @param A Column name for plaque presence at V1, coded 0 or 1.
#' @param W Character vector of baseline covariate names. The V1 clock is
#'   included automatically. Exclude plaque measurements that determine `A`.
#' @param delta Positive odds multiplier. At the default 0.8 the odds decrease
#'   by 20 percent within each baseline profile. The change in marginal
#'   prevalence depends on the data. A multiplier of 1 gives the null contrast.
#' @param id Participant identifier column. Defaults to `"id"`, then `"SEQN"`.
#' @param visita Visit column. Defaults to `"visita"`, then `"visit"`.
#'   Accepts 1 and 3 or V1 and V3.
#' @param diagnostico If TRUE, print aggregate sample sizes, fitted prevalences
#'   and relative effective sample size for the estimation split.
#' @details
#' Uses [ipsi_odds()] with `one_time = TRUE`, GLMs and five-fold cross-fitting.
#' Individuals missing baseline plaque, covariates or clock are excluded.
#' A missing V3 row or clock is treated as loss to follow-up after the exposure.
#' Recovering the complete follow-up mean requires independent censoring given
#' the baseline history and exposure, and positive follow-up probabilities.
#'
#' The fit requires at least 30 observed outcomes, 10 people per baseline
#' exposure group and 2 observed outcomes per group. These are screening rules.
#' Support diagnostics use seeds 41, 123 and 881. Estimation uses seed 41.
#' A causal interpretation additionally requires a well-defined intervention,
#' appropriate time ordering, consistency and control of confounding.
#' @return One-row data frame with `estimate` and the limits `lower95` and
#'   `upper95` of a pointwise 95 percent confidence interval based on the
#'   difference of the paired influence functions.
#' @examples
#' set.seed(412)
#' n <- 400
#' v1 <- data.frame(id = seq_len(n), visita = 1, edad = runif(n, 40, 55),
#'                  placa = rbinom(n, 1, .4), AgeAccelGrim = rnorm(n))
#' v3 <- transform(v1, visita = 3, AgeAccelGrim = .5 * AgeAccelGrim +
#'                   .3 * placa + rnorm(n), placa = NA_integer_)
#' placa_reloj(data = rbind(v1, v3), Y = "ageaccelgrim", A = "placa", W = "edad")
#' @export
placa_reloj <- function(data, Y, A, W, delta = 0.8, id = "id", visita = "visita",
                        diagnostico = FALSE) {
  if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta) || delta <= 0)
    stop("delta debe ser un unico multiplicador positivo y finito de las odds.")
  if (!is.character(W) || !is.null(dim(W)) || anyNA(W) || any(!nzchar(W)) || anyDuplicated(tolower(W)))
    stop("W debe ser un vector de nombres de columnas sin duplicados.")
  if (!is.logical(diagnostico) || length(diagnostico) != 1L || is.na(diagnostico))
    stop("diagnostico debe ser TRUE o FALSE.")
  prepared <- .placa_data(data, Y, A, W, if (!missing(id)) id, if (!missing(visita)) visita)
  d <- prepared$data

  # Each participant is in one fold. Both means use the same split and people.
  run <- function(seed, support_only) {
    folds <- make_folds(d, K = 5L, seed = seed,
                        strata = interaction(d$C2, d$A1 == 0L, drop = TRUE))
    fit <- ipsi_odds(d, W = prepared$W, one_time = TRUE, censoring = "after",
                       deltas = unique(c(delta, 1)), per_treated = FALSE,
                       learner = learner_glm, folds = folds,
                       support_only = support_only)
    fit$summary
  }
  tab <- run(41L, FALSE)
  flags <- .placa_support(tab)
  for (seed in c(123L, 881L)) flags <- flags | .placa_support(run(seed, TRUE))
  if (delta != 1 && abs(tab$prob_change[1]) < 1e-8)
    warning("El cambio de prevalencia es practicamente nulo. Revisa A y W.", call. = FALSE)
  if (any(flags))
    warning("Revisa el soporte antes de interpretar el IC. Alertas en alguna particion: ",
            paste(names(flags)[flags], collapse = ", "), call. = FALSE)
  if (diagnostico) {
    message(sprintf("N basal util = %d, reloj V3 = %d. Prevalencia ajustada %.1f%% -> %.1f%%. ESS relativo %.1f%%.",
                    nrow(d), sum(d$C2), 100 * tab$probability[nrow(tab)], 100 * tab$probability[1],
                    100 * tab$n_eff[1] / tab$n_eff[nrow(tab)]))
  }
  result <- rescale_summary(tab, prepared$limits)
  ans <- data.frame(estimate = result$diff_natural[1], lower95 = result$diff_lower95[1],
                    upper95 = result$diff_upper95[1])
  if (any(!is.finite(as.matrix(ans)))) stop("Fallo en el ajuste. Revisa el soporte y W.")
  ans
}

.placa_support <- function(tab) {
  ess <- tab$n_eff[1] / tab$n_eff[nrow(tab)]
  c(ESS = ess < .70, peso = any(tab$max_weight > 10),
    ratio = any(abs(tab$mean_r - 1) > .10), seguimiento = any(tab$trunc_c > 0))
}

.placa_data <- function(data, Y, A, W, id, visita) {
  if (!is.data.frame(data) || anyNA(names(data)) || anyDuplicated(tolower(names(data))))
    stop("data debe ser una tabla con nombres de columna unicos, incluso sin mayusculas.")
  find_col <- function(name, aliases = character()) {
    if (!is.character(name) || length(name) != 1L || is.na(name) || !nzchar(name))
      stop("Indica cada columna mediante un nombre entre comillas.")
    pos <- match(tolower(c(name, aliases)), tolower(names(data)), nomatch = 0L)
    if (!any(pos > 0L)) stop("Falta la columna ", name, ".")
    names(data)[pos[pos > 0L][1]]
  }
  id <- if (is.null(id)) find_col("id", "SEQN") else find_col(id)
  visita <- if (is.null(visita)) find_col("visita", "visit") else find_col(visita)
  A <- find_col(A)
  dunedin <- c("dunedinpac", "dunedinpace")
  if (!is.character(Y) || length(Y) != 1L || is.na(Y) ||
      !tolower(Y) %in% c("ageaccelgrim", dunedin))
    stop("Usa Y = 'AgeAccelGrim', 'DunedinPAC' o 'DunedinPACE'.")
  clock <- find_col(Y, if (tolower(Y) %in% dunedin) dunedin)
  if (tolower(clock) != tolower(Y))
    message("Se usa la columna ", clock, ". Confirma que es el reloj previsto.")
  w <- unname(vapply(W, find_col, ""))
  if (anyDuplicated(c(id, visita, A, clock)) || any(w %in% c(id, visita, A)))
    stop("Separa identificador, visita, placa y reloj. No incluyas id, visita ni A en W.")
  w <- setdiff(w, clock)
  if (any(tolower(w) %in% c("pvb", "pvbtotal", "pvbcarotid", "pvbfemoral",
                            "bin_carotid", "bin_femoral", "tener_placa")))
    stop("Revisa W. Excluye del ajuste las medidas que definen la presencia de placa.")

  # Only the clock is needed at V3. Match IDs, never row positions.
  v <- sub("^[Vv]", "", trimws(as.character(data[[visita]])))
  keep <- v %in% c("1", "3")
  x <- as.data.frame(data)[keep, c(id, visita, A, w, clock), drop = FALSE]
  v <- v[keep]
  key <- as.character(x[[id]])
  if (!all(c("1", "3") %in% v)) stop("Se necesitan V1 y V3 en formato largo.")
  if (anyNA(key) || any(!nzchar(trimws(key))) || anyDuplicated(data.frame(key, v)))
    stop("Revisa los identificadores. Debe haber una sola fila por persona y visita.")
  b <- which(v == "1")
  b <- b[order(x[[id]][b], method = "radix")]
  f <- which(v == "3")
  f <- f[match(key[b], key[f])]
  if (all(is.na(f))) stop("No hay identificadores comunes entre V1 y V3.")
  if (!is.null(dim(x[[clock]])) || !is.numeric(x[[clock]]) || any(is.infinite(x[[clock]])))
    stop("El reloj debe ser numerico. Usa NA cuando falte la medida.")
  a <- x[[A]][b]
  if (!is.null(dim(a)) || !is.atomic(a)) stop("La placa debe ser una columna binaria.")
  if (is.factor(a)) a <- as.character(a)
  if (is.logical(a)) a <- as.integer(a)
  if (any(!is.na(a) & !a %in% c(0, 1))) stop("Codifica la placa en V1 como 0, 1 o NA.")
  a <- as.integer(a)
  y <- x[[clock]][f]
  h <- x[b, c(w, clock), drop = FALSE]
  names(h) <- paste0("w", seq_along(h))
  if (any(!vapply(h, function(z) is.null(dim(z)) && (is.numeric(z) || is.logical(z) ||
                         is.character(z) || is.factor(z)), TRUE)))
    stop("Revisa los tipos de W. Usa numeros, indicadores o categorias.")
  if (any(vapply(h, function(z) is.numeric(z) && any(is.infinite(z)), TRUE)))
    stop("Hay covariables infinitas. Revisa W y usa NA para los faltantes.")
  ok <- !is.na(a) & stats::complete.cases(h)
  if (any(!ok)) message("Analisis restringido a personas con placa, W y reloj observados en V1.")
  a <- a[ok]
  y <- y[ok]
  obs <- !is.na(y)
  if (sum(obs) < 30L || any(tabulate(a + 1L, nbins = 2L) < 10L) ||
      any(tabulate(a[obs] + 1L, nbins = 2L) < 2L))
    stop("Pocos datos utilizables. Revisa el enlace, el reloj y los grupos de placa.")
  limits <- range(y[obs])
  if (diff(limits) <= 0) stop("El reloj en V3 es constante.")
  h <- h[ok, , drop = FALSE]
  h <- h[vapply(h, function(z) length(unique(z)) > 1L, TRUE)]
  if (!ncol(h)) stop("Todas las variables basales son constantes.")
  h[] <- lapply(h, function(z) {
    if (is.factor(z) || is.character(z)) factor(as.character(z)) else as.numeric(z)
  })
  d <- as.data.frame(stats::model.matrix(~ ., data = h)[, -1, drop = FALSE])
  names(d) <- paste0("w", seq_along(d))
  if (any(vapply(d, function(z) all(z == a) || all(z == 1 - a), TRUE)))
    stop("Una columna del ajuste reproduce la placa. Revisa W.")
  if (qr(cbind(1, as.matrix(d), a))$rank < ncol(d) + 2L)
    stop("A y las covariables son linealmente dependientes. Revisa W y sus categorias.")
  if (sum(obs) <= ncol(d) + 2L)
    stop("Hay demasiadas covariables para el numero de relojes disponibles en V3.")
  vars <- names(d)
  d$A1 <- a
  d$C2 <- as.integer(obs)
  d$Y <- (y - limits[1]) / diff(limits)
  list(data = d, W = vars, limits = limits)
}
