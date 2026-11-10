## ---- IPSI de odds (Kennedy 2019) solo donde se cumple la elegibilidad --------------------
## En la visita t, quien es elegible (elig_t, p. ej. LDL_t >= theta) pasa a empezar con
##   q_t = delta g_t / (delta g_t + 1 - g_t)     (odds de empezar multiplicadas por delta);
## el resto sigue su curso natural (q_t = g_t). La censura se interviene a C = 1.
## Los pesos q/g valen delta/(delta g + 1 - g) <= delta si A = 1 y 1/(delta g + 1 - g) <= 1 si
## A = 0: no hace falta positividad del tratamiento.
## Estimador one-step con la función de influencia eficiente. Mismo orden de nodos que tmle_2t
## (C antes de A). Como q depende de g, se añade en cada t el término
##   w_{t-1} (C_t / pi_t) dq/dg (A_t - g_t) (Q_t(1) - Q_t(0)),  dq/dg = delta / (delta g + 1 - g)^2;
## con delta = 1 (curso natural) el estimador se reduce al AIPW con IPCW.
## Con cross-fitting, g2 y Q2 de cada pliegue construyen el pseudo-desenlace con el que se
## entrena el Q1 de ese pliegue; la función de influencia usa las predicciones fuera de pliegue.

#' @rdname tmle2t_es
#' @export
ipsi_2t <- function(datos, W, L2, elig1, elig2, deltas = c(1, 2, 5), learner = learner_hapc,
                    c_min = 0.01, por_tratado = TRUE, g2_por_A1 = FALSE,
                    cv = 1L, folds = NULL, semilla_cv = 1L) {
  stopifnot(1 %in% deltas, all(deltas >= 1))
  n <- nrow(datos)
  c2 <- datos$C2 == 1
  c3 <- c2 & datos$C3 == 1
  stopifnot(!anyNA(datos[, W]), !anyNA(datos$A1[c2]), !anyNA(datos[c2, L2]),
            !anyNA(datos$A2[c3]), !anyNA(datos$Y[c3]), !anyNA(elig1))
  elig2 <- !is.na(elig2) & elig2
  folds <- .pliegues(datos, cv, folds, semilla_cv)
  K <- max(folds)
  aj <- .ajustador(learner, folds)
  oof <- function(M, id) .oof(M, folds, id)
  todos <- seq_len(n); i2 <- which(c2); i3 <- which(c3)
  set_a <- function(d, col, a) { d[[col]] <- a; d }
  vW <- W; v1 <- c(W, "A1"); v2 <- c(W, "A1", L2); v2a <- c(v2, "A2")
  vacio <- rep(NA_real_, n)
  a1_c2 <- datos$A1[c2]                                  # A1 en las filas de C2 (sin NA)

  ## --- censura, tratamiento y Q2 (una vez para todos los delta) ---------------------------
  pC2 <- pmax(oof(aj(datos[, vW, drop = FALSE], as.numeric(c2), list(datos[, vW, drop = FALSE]),
                     "C2", todos, todos)[[1]], todos), c_min)
  g1  <- oof(aj(datos[c2, vW, drop = FALSE], datos$A1[c2], list(datos[, vW, drop = FALSE]),
                "A1", i2, todos)[[1]], todos)
  pC3 <- vacio; pC3[c2] <- pmax(oof(aj(datos[c2, v2, drop = FALSE], as.numeric(c3[c2]),
                                       list(datos[c2, v2, drop = FALSE]), "C3", i2, i2)[[1]], i2), c_min)
  ## g2 en las filas de C2: G2M por pliegue (pseudo-desenlaces), g2 fuera de pliegue
  if (g2_por_A1) {   # como en tmle_2t: media con A1 = 1, learner sin A1 con A1 = 0
    s0 <- c3 & datos$A1 %in% 0; s1 <- c3 & datos$A1 %in% 1; v2s <- setdiff(v2, "A1")
    G2M <- aj(datos[s0, v2s, drop = FALSE], datos$A2[s0], list(datos[c2, v2s, drop = FALSE]),
              "A2_A1=0", which(s0), i2)[[1]]
    m1 <- .media_por_fold(datos$A2, s1, folds, defecto = 1)
    G2M[a1_c2 %in% 1, ] <- matrix(m1, sum(a1_c2 %in% 1), K, byrow = TRUE)
  } else {
    G2M <- aj(datos[c3, v2, drop = FALSE], datos$A2[c3], list(datos[c2, v2, drop = FALSE]), "A2", i3, i2)[[1]]
  }
  g2 <- vacio; g2[c2] <- oof(G2M, i2)
  h2 <- datos[c2, v2a, drop = FALSE]; h2$A2 <- 0
  Q2M <- aj(datos[c3, v2a, drop = FALSE], datos$Y[c3],
            list(set_a(h2, "A2", 1), set_a(h2, "A2", 0)), "Q2", i3, i2)
  Q2_1 <- vacio; Q2_1[c2] <- oof(Q2M[[1]], i2)
  Q2_0 <- vacio; Q2_0[c2] <- oof(Q2M[[2]], i2)

  qf    <- function(g, d, e) ifelse(e, d * g / (d * g + 1 - g), g)
  qfm   <- function(g, d, e) e * (d * g / (d * g + 1 - g)) + (!e) * g   # igual, para matrices
  dqf   <- function(g, d, e) ifelse(e, d / (d * g + 1 - g)^2, 1)
  razon <- function(a, g, d, e) ifelse(e, ifelse(a == 1, d, 1) / (d * g + 1 - g), 1)
  A1 <- ifelse(c2, datos$A1, 0); A2 <- ifelse(c3, datos$A2, 0); Y <- ifelse(c3, datos$Y, 0)

  res <- lapply(deltas, function(d) {
    q2  <- qf(g2, d, elig2)
    Qq2 <- q2 * Q2_1 + (1 - q2) * Q2_0                   # E[Y | H2] bajo la intervención en t = 2
    q2M <- qfm(G2M, d, elig2[c2])
    Qq2M <- q2M * Q2M[[1]] + (1 - q2M) * Q2M[[2]]        # lo mismo, con los modelos de cada pliegue
    h1 <- datos[, v1, drop = FALSE]
    q1fit <- aj(datos[c2, v1, drop = FALSE], Qq2M,
                list(set_a(h1, "A1", 1), set_a(h1, "A1", 0)), paste0("Q1_d", d), i2, todos)
    Q1_1 <- oof(q1fit[[1]], todos); Q1_0 <- oof(q1fit[[2]], todos)
    q1  <- qf(g1, d, elig1)
    Qq1 <- q1 * Q1_1 + (1 - q1) * Q1_0

    w1 <- ifelse(c2, razon(A1, g1, d, elig1) / pC2, 0)  # peso acumulado hasta A1
    w2 <- ifelse(c3, w1 * razon(A2, g2, d, elig2) / pC3, 0)
    t1_g <- ifelse(c2, dqf(g1, d, elig1) * (A1 - g1) * (Q1_1 - Q1_0) / pC2, 0)
    t1_Q <- ifelse(c2, w1 * (Qq2 - ifelse(A1 == 1, Q1_1, Q1_0)), 0)
    t2_g <- ifelse(c3, w1 * dqf(g2, d, elig2) * (A2 - g2) * (Q2_1 - Q2_0) / pC3, 0)
    t2_Q <- ifelse(c3, w2 * (Y - ifelse(A2 == 1, Q2_1, Q2_0)), 0)
    phi <- Qq1 + t1_g + t1_Q + t2_g + t2_Q

    ## --- T(delta): mismo esquema con Y = A2 y Q2(a) = a, luego E[A2 | H2] bajo q2 es q2 -----
    phiT <- rep(NA_real_, n)
    if (por_tratado) {
      ## por estratos de A1: con A1 = 1, q2 está pegado a 1 y A1 separa casi perfectamente;
      ## allí basta la media (son pocos). Con A1 = 0, el learner sobre W.
      s0 <- c2 & datos$A1 %in% 0; s1 <- c2 & datos$A1 %in% 1
      T1_0 <- oof(aj(datos[s0, vW, drop = FALSE], q2M[a1_c2 %in% 0, , drop = FALSE],
                     list(datos[, vW, drop = FALSE]), paste0("T1_d", d), which(s0), todos)[[1]], todos)
      mT <- vapply(seq_len(K), function(k) {
        s <- a1_c2 %in% 1 & (K == 1 | folds[i2] != k)
        if (any(s)) mean(q2M[s, k]) else 1
      }, numeric(1))
      T1_1 <- mT[folds]
      Tq1 <- q1 * T1_1 + (1 - q1) * T1_0
      phiT <- Tq1 +
        ifelse(c2, dqf(g1, d, elig1) * (A1 - g1) * (T1_1 - T1_0) / pC2, 0) +
        ifelse(c2, w1 * (q2 - ifelse(A1 == 1, T1_1, T1_0)), 0) +
        ifelse(c3, w1 * dqf(g2, d, elig2) * (A2 - g2) / pC3, 0)
    }
    list(psi = mean(phi), ic = phi - mean(phi), plugin = mean(Qq1),
         trat = mean(phiT), ic_trat = phiT - mean(phiT),
         max_peso = max(w2), n_efectivo = sum(w2)^2 / sum(w2^2),
         p_inicio_V2 = c(natural = mean(g1[elig1]), intervencion = mean(q1[elig1])),
         p_inicio_V3 = c(natural = mean(g2[c2 & elig2 & A1 == 0]),
                         intervencion = mean(q2[c2 & elig2 & A1 == 0])))
  })
  names(res) <- paste0("delta", deltas)
  nat <- res[[which(deltas == 1)]]
  sd <- stats::sd; z <- stats::qnorm(.975)
  resumen <- do.call(rbind, lapply(seq_along(deltas), function(k) {
    r <- res[[k]]; dif <- r$ic - nat$ic
    data.frame(delta = deltas[k], psi = r$psi, se = sd(r$ic) / sqrt(n),
               dif_natural = r$psi - nat$psi, se_dif = sd(dif) / sqrt(n),
               plugin = r$plugin, max_peso = r$max_peso, n_efectivo = r$n_efectivo,
               inicio_V2 = r$p_inicio_V2[["intervencion"]], inicio_V3 = r$p_inicio_V3[["intervencion"]],
               trat_V3 = r$trat, dif_trat = r$trat - nat$trat,
               se_dif_trat = sd(r$ic_trat - nat$ic_trat) / sqrt(n))
  }))
  ## efecto por persona tratada (no definido con delta = 1)
  resumen$tau <- resumen$se_tau <- NA_real_
  if (por_tratado) for (k in which(deltas != 1)) {
    r <- res[[k]]; dT <- r$trat - nat$trat; tau <- (r$psi - nat$psi) / dT
    ic_tau <- ((r$ic - nat$ic) - tau * (r$ic_trat - nat$ic_trat)) / dT
    resumen$tau[k] <- tau; resumen$se_tau[k] <- sd(ic_tau) / sqrt(n)
  }
  resumen$tau_inf95 <- resumen$tau - z * resumen$se_tau
  resumen$tau_sup95 <- resumen$tau + z * resumen$se_tau
  resumen$inf95 <- resumen$psi - z * resumen$se
  resumen$sup95 <- resumen$psi + z * resumen$se
  resumen$dif_inf95 <- resumen$dif_natural - z * resumen$se_dif
  resumen$dif_sup95 <- resumen$dif_natural + z * resumen$se_dif
  list(resumen = resumen, por_delta = res, folds = folds)
}
