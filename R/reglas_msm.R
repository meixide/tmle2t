## ---- reglas de umbral, puras o realistas ------------------------------------------------
## d_theta: empezar en la primera visita con x >= theta y mantener (x1 en V1, x2 en V2).
## Con alpha > 0, regla realista d^alpha_theta: en cada visita se sigue d_theta salvo donde la
## acción que pide tiene probabilidad estimada g(acción | historia) < alpha; ahí se hace la
## contraria (en la práctica: no empezar donde casi nadie empieza). Así g(d | h) >= alpha en
## cada visita y el estimando queda identificado, a cambio de depender de g_n: se estima
## psi(d^alpha_{theta, g_n}) tratando la regla como fija (sin propagar la incertidumbre de g_n).
## attr "cambios": cuántas personas cambian de acción por alpha en V2 (A1) y en V3 (A2).
#' @rdname tmle2t_es
#' @export
regla_umbral <- function(x1, x2, theta, alpha = 0) function(d, g) {
  realista <- function(a, p) { pa <- ifelse(a == 1, p, 1 - p); ifelse(!is.na(pa) & pa < alpha, 1L - a, a) }
  d1 <- as.integer(d[[x1]] >= theta)
  a1 <- if (alpha > 0) realista(d1, g$g1) else d1
  d2 <- as.integer(a1 == 1 | (!is.na(d[[x2]]) & d[[x2]] >= theta))
  a2 <- if (alpha > 0) realista(d2, g$g2(a1)) else d2
  structure(cbind(a1, a2), cambios = c(V2 = sum(a1 != d1), V3 = sum(a2 != d2 & !is.na(d[[x2]]))))
}

## ---- MSM sobre el umbral: proyección de las estimaciones de cada regla --------------------
## Modelo de trabajo logit psi(theta) = b0 + b1 (theta - centro) / escala, ajustado a las
## estimaciones TMLE de cada regla con pesos h(theta) (uniformes por defecto). Es la
## proyección del vector (psi_theta) sobre el modelo: si el modelo es falso, beta sigue siendo
## un parámetro bien definido (el mejor ajuste en ese sentido). Su función de influencia es
##   IC_beta = M^{-1} sum_k h_k x_k IC_k,   M = sum_k h_k m_k (1 - m_k) x_k x_k'.
## OJO: proyectar no identifica nada nuevo. Si una regla no tiene soporte, beta hereda el
## problema; para eso, aplicarlo a reglas realistas (alpha > 0).
## fit: salida de tmle_2t; reglas: nombres (en fit$por_regla) de las reglas de la familia, en el
## orden de theta.
#' @rdname tmle2t_es
#' @export
msm_theta <- function(fit, reglas, theta, h = rep(1, length(theta)), centro = max(theta), escala = 10) {
  psi <- sapply(fit$por_regla[reglas], `[[`, "psi")
  IC  <- sapply(fit$por_regla[reglas], `[[`, "ic")              # n x K
  n <- nrow(IC)
  X <- cbind(1, (theta - centro) / escala)
  b <- suppressWarnings(stats::glm.fit(X, psi, weights = h, family = stats::quasibinomial()))$coefficients
  m <- as.numeric(stats::plogis(X %*% b))
  M <- crossprod(X * (h * m * (1 - m)), X)
  ic_b <- IC %*% (X * h) %*% solve(M)                          # n x 2
  se_b <- sqrt(colSums(ic_b^2)) / n
  z <- stats::qnorm(.975)
  coef <- data.frame(parametro = c("b0 (logit en theta = centro)", sprintf("b1 (por %g mg/dL)", escala)),
                     estimacion = b, se = se_b, inf95 = b - z * se_b, sup95 = b + z * se_b,
                     p = 2 * stats::pnorm(-abs(b / se_b)), row.names = NULL)
  ## curva ajustada con IC por el método delta, junto a las estimaciones de cada regla
  ic_m <- (ic_b %*% t(X)) * rep(m * (1 - m), each = n)
  se_m <- sqrt(colSums(ic_m^2)) / n
  se_psi <- sqrt(colSums(IC^2)) / n
  curva <- data.frame(theta = theta, psi = psi, se_psi = se_psi, msm = m,
                      msm_inf95 = m - z * se_m, msm_sup95 = m + z * se_m, row.names = NULL)
  list(coef = coef, curva = curva, ic = ic_b, centro = centro, escala = escala)
}
