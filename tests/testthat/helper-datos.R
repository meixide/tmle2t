## Datos de prueba compartidos por los tests
W_sim <- c("sex", "age", "ldl1", "x"); L2_sim <- c("ldl2", "x2")

datos_raro <- function(n = 1500, semilla = 1) { set.seed(semilla); simular_tratamiento_raro(n) }

reglas_prueba <- function() list(
  t130 = regla_umbral("ldl1", "ldl2", 130), t190 = regla_umbral("ldl1", "ldl2", 190),
  t130_a05 = regla_umbral("ldl1", "ldl2", 130, 0.05), t160_a025 = regla_umbral("ldl1", "ldl2", 160, 0.025))

## tratamiento continuo para mtp_2t: W -> A1 -> C2 -> L2 -> A2 -> C3 -> Y en [0, 1]
datos_continuo <- function(n = 1200, semilla = 2) {
  set.seed(semilla)
  d <- data.frame(w1 = rnorm(n), w2 = rbinom(n, 1, .5))
  d$A1 <- 5 + 0.5 * d$w1 + rnorm(n)
  d$C2 <- rbinom(n, 1, plogis(2 + 0.2 * d$w1))
  d$l2 <- 0.3 * d$A1 + rnorm(n)
  d$A2 <- 0.6 * d$A1 + 0.3 * d$l2 + rnorm(n)
  d$C3 <- d$C2 * rbinom(n, 1, plogis(2 - 0.1 * d$A1))
  d$Y <- plogis(-2 + 0.2 * d$A1 + 0.3 * d$A2 + 0.2 * d$w1 + rnorm(n, 0, .3))
  d$l2[d$C2 == 0] <- NA; d$A2[d$C2 == 0] <- NA; d$Y[d$C3 == 0] <- NA
  d
}
desplazar_prueba <- function(a, h, delta) ifelse(a >= 5, a - delta, a)
rasgos_prueba <- function(X, delta) { X$sobre5 <- as.numeric(X$A1 >= 5); X }

## versión de referencia (tmle_hapc.R del 28-oct-2026, antes del paquete)
v0 <- local({ e <- new.env(); sys.source(test_path("fixtures", "tmle_hapc_v0.R"), envir = e); e })
