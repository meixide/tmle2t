## ---- Modified treatment policy con tratamiento continuo (LMTP; Díaz et al. 2023) ----------
## Orden de nodos distinto del de tmle_2t / ipsi_2t: el tratamiento se mide en la visita y la
## censura es si se acude a la siguiente (p. ej. urato de V1 -> ¿acude a V2?):
##   W -> A1 -> C2 -> L2 -> A2 -> C3 -> Y,   A1 siempre observado, L2 y A2 solo si C2 = 1.
## Intervención: d_t(a, h) = desplazar(a, h, delta), aplicada al valor natural bajo la historia
## intervenida; la censura se elimina. delta = 0 debe ser el curso natural (desplazar = identidad).
## Estimador one-step con la función de influencia eficiente:
##   phi = Q1(W, d(A1)) + w1 (Q2^d - Q1(W, A1)) + w2 (Y - Q2(H2, A2)),
##   Q2^d = Q2(H2, d(A2)),  Q1 = E[Q2^d | W, A1, C2 = 1],
##   w1 = r1 C2 / pi2,  w2 = w1 r2 C3 / pi3,  r_t = g_t(d^-1(a) | h) |Jac| / g_t(a | h).
## r_t se estima por clasificación: se apilan (h, A_t) con etiqueta 0 y (h, d(A_t)) con
## etiqueta 1, y r = odds en el punto observado. No necesita invertir d ni el jacobiano, y vale
## para shifts con umbral (d no inyectiva). Con cross-fitting, las dos filas apiladas de una
## persona van al mismo pliegue, y el Q1 de cada pliegue se entrena con el Q2^d de ese pliegue.

#' @rdname tmle2t_es
#' @export
mtp_2t <- function(datos, W, L2, desplazar, deltas = c(0, 0.5, 1), learner = learner_hapc,
                   rasgos = function(X, delta) X, c_min = 0.01,
                   cv = 1L, folds = NULL, semilla_cv = 1L) {
  stopifnot(0 %in% deltas)
  n <- nrow(datos)
  c2 <- datos$C2 == 1
  c3 <- c2 & datos$C3 == 1
  stopifnot(!anyNA(datos[, c(W, "A1")]), !anyNA(datos[c2, c(L2, "A2")]), !anyNA(datos$Y[c3]),
            all(datos$Y[c3] >= 0 & datos$Y[c3] <= 1))
  folds <- .pliegues(datos, cv, folds, semilla_cv)
  aj <- .ajustador(learner, folds, prep = rasgos)
  oof <- function(M, id) .oof(M, folds, id)
  todos <- seq_len(n); i2 <- which(c2); i3 <- which(c3)
  v1 <- c(W, "A1"); v2a <- c(W, "A1", L2, "A2")
  set_col <- function(d, col, a) { d[[col]] <- a; d }
  vacio <- rep(NA_real_, n)

  ## cociente de densidades por clasificación, evaluado en las filas observadas
  ## si d no mueve a nadie en este tiempo (p. ej. shift solo en V1), r = 1 sin ajustar nada
  cociente <- function(X, ids, col, a_d, s, delta) {
    if (delta == 0 || identical(a_d, X[[col]])) return(rep(1, nrow(X)))
    p <- oof(aj(rbind(X, set_col(X, col, a_d)), rep(0:1, each = nrow(X)), list(X), s,
                c(ids, ids), ids, delta)[[1]], ids)
    p <- pmin(pmax(p, 1e-6), 1 - 1e-6)
    p / (1 - p)
  }

  ## --- censura y Q2 (una vez para todos los delta) ---------------------------------------
  h1 <- datos[, v1, drop = FALSE]
  h2 <- datos[c2, v2a, drop = FALSE]
  pC2 <- pmax(oof(aj(h1, as.numeric(c2), list(h1), "C2", todos, todos)[[1]], todos), c_min)
  pC3 <- vacio; pC3[c2] <- pmax(oof(aj(h2, as.numeric(c3[c2]), list(h2), "C3", i2, i2)[[1]], i2), c_min)
  a2_d <- lapply(deltas, \(dl) desplazar(h2$A2, h2, dl))
  q2M <- aj(datos[c3, v2a, drop = FALSE], datos$Y[c3],
            c(list(h2), lapply(a2_d, \(a) set_col(h2, "A2", a))), "Q2", i3, i2)
  Q2_obs <- vacio; Q2_obs[c2] <- oof(q2M[[1]], i2)
  Y <- ifelse(c3, datos$Y, 0)

  res <- lapply(seq_along(deltas), function(k) {
    dl <- deltas[k]
    Q2d <- vacio; Q2d[c2] <- oof(q2M[[k + 1]], i2)
    a1_d <- desplazar(h1$A1, h1, dl)
    q1fit <- aj(datos[c2, v1, drop = FALSE], q2M[[k + 1]], list(h1, set_col(h1, "A1", a1_d)),
                paste0("Q1_d", dl), i2, todos)
    Q1_obs <- oof(q1fit[[1]], todos); Q1d <- oof(q1fit[[2]], todos)
    r1 <- cociente(h1, todos, "A1", a1_d, paste0("r1_d", dl), dl)
    r2 <- vacio; r2[c2] <- cociente(h2, i2, "A2", a2_d[[k]], paste0("r2_d", dl), dl)
    w1 <- ifelse(c2, r1 / pC2, 0)
    w2 <- ifelse(c3, w1 * r2 / pC3, 0)
    phi <- Q1d + ifelse(c2, w1 * (Q2d - Q1_obs), 0) + ifelse(c3, w2 * (Y - Q2_obs), 0)
    list(psi = mean(phi), ic = phi - mean(phi), plugin = mean(Q1d), r = cbind(r1, r2), w2 = w2,
         max_peso = max(w2), n_efectivo = sum(w2)^2 / sum(w2^2),
         media_r = c(r1 = mean(r1), r2 = mean(r2[c2])),
         desplazados = c(V1 = mean(a1_d != h1$A1), V2 = mean(a2_d[[k]] != h2$A2)))
  })
  names(res) <- paste0("delta", deltas)
  nat <- res[[which(deltas == 0)]]
  sd <- stats::sd; z <- stats::qnorm(.975)
  resumen <- do.call(rbind, lapply(seq_along(deltas), function(k) {
    r <- res[[k]]; dif <- r$ic - nat$ic
    data.frame(delta = deltas[k], psi = r$psi, se = sd(r$ic) / sqrt(n),
               dif_natural = r$psi - nat$psi, se_dif = sd(dif) / sqrt(n), plugin = r$plugin,
               max_peso = r$max_peso, n_efectivo = r$n_efectivo,
               media_r1 = r$media_r[["r1"]], media_r2 = r$media_r[["r2"]],
               desplazados_V1 = r$desplazados[["V1"]], desplazados_V2 = r$desplazados[["V2"]])
  }))
  resumen$inf95 <- resumen$psi - z * resumen$se
  resumen$sup95 <- resumen$psi + z * resumen$se
  resumen$dif_inf95 <- resumen$dif_natural - z * resumen$se_dif
  resumen$dif_sup95 <- resumen$dif_natural + z * resumen$se_dif
  list(resumen = resumen, por_delta = res, folds = folds)
}
