## Cross-fitting. Con K pliegues, cada modelo de nuisance se ajusta K veces, cada vez sin un
## pliegue, y predice en todas las filas pedidas; la predicción "fuera de pliegue" de la persona i
## es la del ajuste que no la vio (columna folds[i]). Las regresiones secuenciales (Q1 sobre un
## pseudo-desenlace construido con Q2 y g) se encadenan dentro de cada pliegue: el Q1 del pliegue k
## se entrena con el pseudo-desenlace que dan los modelos del pliegue k, que tampoco vieron a las
## personas del pliegue k. Las fluctuaciones del TMLE y las medias de la función de influencia se
## calculan después con las predicciones fuera de pliegue de todos (CV-TMLE agrupado; Zheng y
## van der Laan 2010). Con K = 1 todo se reduce, exactamente, al estimador sin cross-fitting.

#' @rdname tmle2t_es
#' @export
crear_folds <- function(datos, K = 5L, semilla = 1L, estratos = NULL) {
  n <- nrow(datos)
  if (K <= 1) return(rep(1L, n))
  if (is.null(estratos)) {
    b <- \(x) if (is.null(x)) rep(FALSE, n) else x %in% 1
    ## orden lexicográfico con A1 primero: los estratos de quienes empiezan quedan seguidos y el
    ## reparto cíclico los equilibra también en conjunto
    estratos <- interaction(b(datos$A1), b(datos$A2), b(datos$C2), b(datos$C3), drop = TRUE, lex.order = TRUE)
  }
  stopifnot(length(estratos) == n)
  semilla_vieja <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(semilla_vieja)) rm(".Random.seed", envir = globalenv())
          else assign(".Random.seed", semilla_vieja, envir = globalenv()))
  set.seed(semilla)
  f <- integer(n); desfase <- 0L
  for (s in split(seq_len(n), estratos)) {      # reparto cíclico seguido entre estratos
    f[s] <- ((sample.int(length(s)) + desfase - 1L) %% K) + 1L
    desfase <- desfase + length(s)
  }
  f
}

## Ajustador con cross-fitting: aj(X, Y, nuevos, s, id, id_nuevos, delta)
##   X, Y: filas de entrenamiento candidatas; id: persona de cada fila de X (puede repetirse,
##         p. ej. en los clasificadores apilados de mtp_2t). Y puede ser una matriz con una
##         columna por pliegue (pseudo-desenlaces encadenados).
##   nuevos: lista de data.frames; id_nuevos: persona de cada fila (la misma en todos).
##   prep(X, delta): transformación previa de X y de nuevos (rasgos de mtp_2t).
## Devuelve, por cada elemento de nuevos, una matriz nrow x K: la columna k es la predicción del
## modelo ajustado sin el pliegue k.
.ajustador <- function(learner, folds, prep = NULL) {
  K <- max(folds)
  arg_et <- .label_arg(learner)
  function(X, Y, nuevos, s, id, id_nuevos, delta = NULL) {
    stopifnot(length(id) == nrow(X), all(vapply(nuevos, nrow, 1L) == length(id_nuevos)))
    if (!is.null(prep)) { X <- prep(X, delta); nuevos <- lapply(nuevos, prep, delta = delta) }
    Ym <- if (is.matrix(Y)) Y else matrix(Y, length(Y), K)
    out <- lapply(nuevos, \(N) matrix(NA_real_, nrow(N), K))
    for (k in seq_len(K)) {
      tr <- if (K == 1) rep(TRUE, nrow(X)) else folds[id] != k
      et <- if (!is.null(arg_et)) stats::setNames(list(if (K == 1) s else sprintf("%s_f%d", s, k)), arg_et) else list()
      p <- do.call(learner, c(list(X[tr, , drop = FALSE], Ym[tr, k], nuevos), et))
      for (j in seq_along(nuevos)) out[[j]][, k] <- p[[j]]
    }
    out
  }
}

## predicción fuera de pliegue: fila i de M, columna folds[id[i]]
.oof <- function(M, folds, id) M[cbind(seq_len(nrow(M)), folds[id])]

## media de x en `sel`, una por pliegue, sin las personas de ese pliegue (con K = 1, en todos)
.media_por_fold <- function(x, sel, folds, defecto = 1) {
  K <- max(folds)
  vapply(seq_len(K), function(k) {
    s <- sel & (K == 1 | folds != k)
    if (any(s)) mean(x[s]) else defecto
  }, numeric(1))
}

## elige por filas entre dos matrices (o vectores) según a; a se recicla por columnas
.elige_m <- function(a, M1, M0) M1 * (a == 1) + M0 * (a != 1)

## pliegues a partir de los argumentos cv / folds de los estimadores
.pliegues <- function(datos, cv, folds, semilla_cv) {
  if (is.null(folds)) folds <- crear_folds(datos, cv, semilla_cv)
  stopifnot(length(folds) == nrow(datos), all(folds %in% seq_len(max(folds))))
  as.integer(folds)
}
