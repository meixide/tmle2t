## Deshace el reescalado de un desenlace continuo (Y_RANGO de datos_v1.R) en el resumen de
## ipsi_2t o mtp_2t: medias en la escala original; diferencias, EE y tau multiplicados por el rango.
#' @rdname tmle2t_es
#' @export
reescalar_resumen <- function(resumen, rango) {
  if (is.null(rango)) return(resumen)
  a <- rango[1]; b <- diff(rango)
  for (k in intersect(c("psi", "inf95", "sup95", "plugin"), names(resumen)))
    resumen[[k]] <- a + b * resumen[[k]]
  for (k in intersect(c("se", "dif_natural", "se_dif", "dif_inf95", "dif_sup95",
                        "tau", "se_tau", "tau_inf95", "tau_sup95"), names(resumen)))
    resumen[[k]] <- b * resumen[[k]]
  resumen
}
