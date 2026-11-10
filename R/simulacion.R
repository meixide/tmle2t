## Proceso generador de la validación: una cohorte observacional
## con inicios de tratamiento raros que dependen del LDL, así que las reglas con umbral bajo casi
## no tienen soporte. Mismo código y mismas semillas que los scripts de validación del autor.

.g1_v <- function(ldl1, sex) stats::plogis(-5 + 0.06 * (ldl1 - 130) + 0.3 * sex)
.g2_v <- function(ldl2, a1) stats::plogis(-5 + 0.06 * (ldl2 - 130) + 7.5 * a1)
.pY_v <- function(ldl2, x2, a2, sex) stats::plogis(-1 + 0.025 * (ldl2 - 130) + 0.3 * x2 - 0.6 * a2 + 0.2 * sex)
.base_sim <- function(n) data.frame(sex = stats::rbinom(n, 1, .5), age = stats::runif(n, 40, 54),
                                    ldl1 = stats::rnorm(n, 130, 25), x = stats::rnorm(n))
.siguiente_sim <- function(d, a1)
  data.frame(ldl2 = d$ldl1 - 40 * a1 + stats::rnorm(nrow(d), 0, 15), x2 = d$x + stats::rnorm(nrow(d), 0, .5))

#' @rdname tmle2t_es
#' @export
simular_tratamiento_raro <- function(n) {
  d <- .base_sim(n)
  d$C2 <- stats::rbinom(n, 1, stats::plogis(2.5 + 0.3 * d$x))
  d$A1 <- stats::rbinom(n, 1, .g1_v(d$ldl1, d$sex))
  d <- cbind(d, .siguiente_sim(d, d$A1))
  d$C3 <- d$C2 * stats::rbinom(n, 1, stats::plogis(2.5 - 0.2 * d$x2 + 0.2 * d$A1))
  d$A2 <- stats::rbinom(n, 1, .g2_v(d$ldl2, d$A1))
  d$Y  <- stats::rbinom(n, 1, .pY_v(d$ldl2, d$x2, d$A2, d$sex))
  d$A1[d$C2 == 0] <- NA; d$ldl2[d$C2 == 0] <- NA; d$x2[d$C2 == 0] <- NA
  d$A2[d$C3 == 0] <- NA; d$Y[d$C3 == 0] <- NA
  d
}

#' @rdname tmle2t_es
#' @export
verdad_reglas <- function(thetas, alphas, N = 2e6) {
  rejilla <- expand.grid(theta = thetas, alpha = alphas)
  rejilla$regla <- sprintf("t%g_a%g", rejilla$theta, rejilla$alpha)
  set.seed(99)
  P <- .base_sim(N); e1 <- stats::rnorm(N, 0, 15); e2 <- P$x + stats::rnorm(N, 0, .5)
  verdad <- function(theta, alpha) {
    regla <- regla_umbral("ldl1", "ldl2", theta, alpha)
    g0 <- list(g1 = .g1_v(P$ldl1, P$sex), g2 = function(a1) .g2_v(P$ldl1 - 40 * a1 + e1, a1))
    d <- P; d$ldl2 <- NA_real_
    a1 <- regla(transform(d, ldl2 = 0), g0)[, 1]               # a1 no depende de ldl2
    d$ldl2 <- P$ldl1 - 40 * a1 + e1
    a2 <- regla(d, g0)[, 2]
    mean(.pY_v(d$ldl2, e2, a2, P$sex))
  }
  rejilla$verdad <- mapply(verdad, rejilla$theta, rejilla$alpha)
  rejilla$verdad_dif <- with(rejilla, verdad - verdad[match(sprintf("t%g_a%g", max(thetas), alpha), regla)])
  X0 <- cbind(1, (thetas - max(thetas)) / 10)
  b1 <- sapply(alphas, function(a) {
    psi <- rejilla$verdad[rejilla$alpha == a]
    suppressWarnings(stats::glm.fit(X0, psi, family = stats::quasibinomial()))$coefficients[2]
  })
  list(rejilla = rejilla, b1 = stats::setNames(b1, alphas))
}

#' @rdname tmle2t_es
#' @export
verdad_ipsi <- function(deltas, theta = 130, N = 2e6) {
  v <- sapply(deltas, function(delta) {
    set.seed(99)
    d <- .base_sim(N)
    q <- function(g, e) ifelse(e, delta * g / (delta * g + 1 - g), g)
    a1 <- stats::rbinom(N, 1, q(.g1_v(d$ldl1, d$sex), d$ldl1 >= theta))
    s <- .siguiente_sim(d, a1)
    a2 <- stats::rbinom(N, 1, q(.g2_v(s$ldl2, a1), s$ldl2 >= theta))
    c(psi = mean(.pY_v(s$ldl2, s$x2, a2, d$sex)), trat = mean(a2))
  })
  out <- data.frame(delta = deltas, psi = v["psi", ], trat = v["trat", ])
  nat <- out[out$delta == 1, ]
  out$tau <- (out$psi - nat$psi) / (out$trat - nat$trat)
  out
}
