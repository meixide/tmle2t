## Diagnósticos genéricos (sin estimar efectos): si cada learner deja que el tratamiento cuente
## en g y en Q, y dónde hay soporte para obligar a tratar. Devuelven solo agregados.

#' @rdname tmle2t_es
#' @export
diagnostico_learners <- function(datos, W, L2, learners = list(glm = learner_glm), elig = NULL, escala = 1) {
  c2 <- datos$C2 == 1
  c3 <- c2 & datos$C3 == 1
  a1 <- c2 & datos$A1 %in% 1
  a0 <- c2 & datos$A1 %in% 0
  if (is.null(elig)) elig <- rep(TRUE, nrow(datos))
  elig <- !is.na(elig) & elig
  v1 <- c(W, "A1"); v2 <- c(W, "A1", L2); v2a <- c(v2, "A2"); v2s <- setdiff(v2, "A1")
  set_a <- function(d, col, a) { d[[col]] <- a; d }
  observado <- data.frame(learner = "observado",
    g1_media = mean(datos$A1[c2]), g1_elig = mean(datos$A1[c2 & elig]), g1_menor_001 = NA,
    g2_con_A1 = mean(datos$A2[c3 & a1]), g2_sin_A1 = mean(datos$A2[c3 & a0]), g2_sin_A1_estrat = NA,
    Q2_dif = NA, Q1_dif = NA, segundos = NA)
  filas <- lapply(names(learners), function(l) {
    lrn <- learners[[l]]; t0 <- Sys.time()
    f <- function(X, Y, nuevos, s)
      do.call(lrn, c(list(X, Y, nuevos), if (!is.null(.label_arg(lrn))) stats::setNames(list(paste0(l, ":", s)), .label_arg(lrn))))
    g1 <- f(datos[c2, W, drop = FALSE], datos$A1[c2], list(datos[c2, W, drop = FALSE]), "A1")[[1]]
    g2 <- f(datos[c3, v2, drop = FALSE], datos$A2[c3], list(datos[c2, v2, drop = FALSE]), "A2")[[1]]
    g2s <- f(datos[c3 & a0, v2s, drop = FALSE], datos$A2[c3 & a0], list(datos[a0, v2s, drop = FALSE]), "A2_A1=0")[[1]]
    h0 <- datos[a0, v2a, drop = FALSE]
    q2 <- f(datos[c3, v2a, drop = FALSE], datos$Y[c3], list(set_a(h0, "A2", 1), set_a(h0, "A2", 0)), "Q2")
    h1 <- datos[c2, v1, drop = FALSE]
    q1 <- f(datos[c3, v1, drop = FALSE], datos$Y[c3], list(set_a(h1, "A1", 1), set_a(h1, "A1", 0)), "Q1")
    A1c2 <- datos$A1[c2]
    data.frame(learner = l,
      g1_media = mean(g1), g1_elig = mean(g1[elig[c2]]), g1_menor_001 = mean(g1 < 0.01),
      g2_con_A1 = mean(g2[A1c2 == 1]), g2_sin_A1 = mean(g2[A1c2 == 0]), g2_sin_A1_estrat = mean(g2s),
      Q2_dif = escala * mean(q2[[1]] - q2[[2]]), Q1_dif = escala * mean(q1[[1]] - q1[[2]]),
      segundos = round(as.numeric(Sys.time() - t0, units = "secs")))
  })
  rbind(observado, do.call(rbind, filas))
}

#' @rdname tmle2t_es
#' @export
soporte_por_banda <- function(datos, W, L2, x1, x2, cortes, learner = learner_glm,
                              alphas = c(0.01, 0.025, 0.05, 0.1)) {
  c2 <- datos$C2 == 1
  c3 <- c2 & datos$C3 == 1
  a0 <- c2 & datos$A1 %in% 0
  v2s <- setdiff(c(W, "A1", L2), "A1")
  f <- function(X, Y, nuevos, s)
    do.call(learner, c(list(X, Y, nuevos), if (!is.null(.label_arg(learner))) stats::setNames(list(s), .label_arg(learner))))
  g1 <- f(datos[c2, W, drop = FALSE], datos$A1[c2], list(datos[c2, W, drop = FALSE]), "A1")[[1]]
  g2 <- f(datos[c3 & a0, v2s, drop = FALSE], datos$A2[c3 & a0], list(datos[a0, v2s, drop = FALSE]), "A2_A1=0")[[1]]

  cortes <- sort(cortes)
  etiq_banda <- c(sprintf("< %g", cortes[1]),
                  if (length(cortes) > 1) sprintf("%g\u2013%g", utils::head(cortes, -1), utils::tail(cortes, -1) - 1),
                  sprintf("\u2265 %g", utils::tail(cortes, 1)))
  banda <- function(x) factor(etiq_banda[findInterval(x, cortes) + 1], levels = etiq_banda)
  pct <- function(a) sub(".", ",", as.character(100 * a), fixed = TRUE)
  niveles_g <- c(sprintf("< %s %% (sin soporte)", pct(alphas[1])),
                 sprintf("%s\u2013%s %%", pct(utils::head(alphas, -1)), pct(utils::tail(alphas, -1))),
                 sprintf("\u2265 %s %%", pct(utils::tail(alphas, 1))))
  cat_g <- function(p) factor(niveles_g[findInterval(p, alphas) + 1], levels = niveles_g)
  pasos <- c("V1 \u2192 V2: todos", "V2 \u2192 V3: a\u00fan sin tratamiento")
  paso <- rbind(
    data.frame(paso = pasos[1], x = datos[[x1]][c2], g = g1, empieza = datos$A1[c2]),
    data.frame(paso = pasos[2], x = datos[[x2]][a0], g = g2, empieza = ifelse(c3[a0], datos$A2[a0], NA)))
  paso$paso <- factor(paso$paso, levels = pasos)
  paso$banda <- banda(paso$x); paso$cat <- cat_g(paso$g)

  grupos <- split(paso, list(paso$paso, paso$banda), drop = TRUE)
  tabla <- do.call(rbind, lapply(unname(grupos), function(d) {
    fila <- data.frame(paso = d$paso[1], banda = d$banda[1], n = nrow(d), n_obs = sum(!is.na(d$empieza)),
                       n_empieza = sum(d$empieza %in% 1), g_mediana = stats::median(d$g),
                       g_p90 = unname(stats::quantile(d$g, .9)))
    for (a in alphas) fila[[sprintf("menor_%g", a)]] <- mean(d$g < a)
    fila
  }))
  tabla <- tabla[order(tabla$paso, tabla$banda), ]; rownames(tabla) <- NULL
  segmentos <- as.data.frame(table(paso = paso$paso, banda = paso$banda, cat = paso$cat), responseName = "n")
  segmentos <- segmentos[segmentos$n > 0, ]
  totales <- do.call(rbind, lapply(unname(split(paso, paso$paso)), function(d)
    data.frame(paso = d$paso[1], n_obs = sum(!is.na(d$empieza)), n_empieza = sum(d$empieza %in% 1))))
  structure(list(tabla = tabla, segmentos = segmentos, totales = totales, alphas = alphas,
                 niveles_g = niveles_g, cortes = cortes),
            class = "soporte_2t")
}

#' @rdname tmle2t_es
#' @export
formatear_soporte <- function(x, min_recuento = 10) {
  oc <- function(n) ifelse(n < min_recuento, paste0("<", min_recuento), as.character(n))
  ascii <- function(s) gsub("\u2265", ">=", gsub("\u2013", "-", gsub(" \u2192 ", " -> ", as.character(s))))
  t <- x$tabla
  out <- data.frame(paso = ascii(sub(":.*", "", t$paso)), banda = ascii(t$banda), n = oc(t$n),
                    empiezan = oc(t$n_empieza),
                    empiezan_pct = ifelse(t$n_empieza < min_recuento, oc(t$n_empieza),
                                          sprintf("%.1f %%", 100 * t$n_empieza / t$n_obs)),
                    g_mediana = round(t$g_mediana, 4), g_p90 = round(t$g_p90, 3))
  for (k in grep("^menor_", names(t), value = TRUE)) out[[k]] <- sprintf("%.0f %%", 100 * t[[k]])
  out
}

#' @rdname tmle2t_es
#' @export
grafico_soporte <- function(x, modelo = "glm", nombre_x = "LDL en la visita de partida (mg/dL)",
                            titulo = NULL, subtitulo = NULL, nota = NULL, min_recuento = 10) {
  if (is.null(titulo)) titulo <- "\u00bfD\u00f3nde hay datos para \u00abtratar antes\u00bb?"
  if (is.null(subtitulo)) subtitulo <- "Probabilidad estimada de empezar tratamiento en la visita siguiente, por banda"
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("scales", quietly = TRUE))
    stop("grafico_soporte() necesita ggplot2 y scales")
  ggplot2 <- asNamespace("ggplot2")
  miles <- function(n) formatC(n, big.mark = ".", decimal.mark = ",", format = "d")
  oc <- function(n) ifelse(n < min_recuento, paste0("<", min_recuento), miles(n))
  rampa <- c("#86b6ef", "#3987e5", "#1c5cab", "#0d366b", "#082447")
  colores <- stats::setNames(c("#c9c8c3", rampa[seq_len(length(x$niveles_g) - 1)]), x$niveles_g)
  tinta <- "#1f1f1e"; tinta2 <- "#6b6a66"
  seg <- x$segmentos
  seg <- seg[order(seg$paso, seg$banda, -as.integer(seg$cat)), ]
  tot_banda <- stats::ave(seg$n, seg$paso, seg$banda, FUN = sum)
  seg$pct <- seg$n / tot_banda
  seg$centro <- stats::ave(seg$pct, seg$paso, seg$banda, FUN = \(p) cumsum(p) - p / 2)
  seg$etiqueta <- ifelse(seg$n >= min_recuento & seg$pct >= 0.07, sprintf("%.0f %%", 100 * seg$pct), "")
  seg$color_txt <- ifelse(as.integer(seg$cat) <= 2, tinta, "white")
  t <- x$tabla
  cab <- data.frame(paso = t$paso, banda = t$banda,
                    lbl = ifelse(t$n_empieza < min_recuento, sprintf("n = %s", oc(t$n)),
                                 sprintf("n = %s\nempiezan: %.1f %%", oc(t$n), 100 * t$n_empieza / t$n_obs)))
  nombres <- stats::setNames(sprintf("%s  \u00b7  empiezan %s de %s con la visita siguiente", x$totales$paso,
                                     oc(x$totales$n_empieza), miles(x$totales$n_obs)),
                             x$totales$paso)
  if (is.null(nota))
    nota <- paste0("Gris: probabilidad por debajo del primer \u03b1; una regla que obliga a tratar ah\u00ed se apoya en extrapolaci\u00f3n. ",
                   "La regla realista con umbral \u03b1 solo obliga a tratar a quien est\u00e1 por encima de \u03b1.\n",
                   "Modelo de tratamiento: ", modelo, ". \u00abempiezan\u00bb: observado; la proporci\u00f3n por banda solo se muestra con ",
                   min_recuento, " o m\u00e1s.")
  ggplot2$ggplot(seg, ggplot2$aes(banda, pct, fill = cat)) +
    ggplot2$geom_col(width = 0.78, colour = "white", linewidth = 0.6, position = ggplot2$position_stack(reverse = FALSE)) +
    ggplot2$geom_text(ggplot2$aes(y = centro, label = etiqueta, colour = color_txt), size = 3.6, show.legend = FALSE) +
    ggplot2$geom_text(data = cab, ggplot2$aes(banda, 1.03, label = lbl), inherit.aes = FALSE,
                      vjust = 0, size = 3.1, lineheight = 0.9, colour = tinta2) +
    ggplot2$facet_wrap(~paso, ncol = 1, labeller = ggplot2$as_labeller(nombres)) +
    ggplot2$scale_fill_manual(values = colores, name = "Probabilidad estimada de empezar", drop = FALSE) +
    ggplot2$scale_colour_identity() +
    ggplot2$scale_y_continuous(labels = scales::percent, breaks = c(0, .25, .5, .75, 1),
                               expand = ggplot2$expansion(mult = c(0, 0.16))) +
    ggplot2$labs(x = nombre_x, y = "% de personas de la banda", title = titulo, subtitle = subtitulo, caption = nota) +
    ggplot2$theme_minimal(base_size = 13) +
    ggplot2$theme(plot.title = ggplot2$element_text(face = "bold", size = 18, colour = tinta),
                  plot.subtitle = ggplot2$element_text(colour = tinta2, margin = ggplot2$margin(b = 10)),
                  plot.caption = ggplot2$element_text(colour = tinta2, hjust = 0, size = 9.5, lineheight = 1.1),
                  plot.title.position = "plot", plot.caption.position = "plot",
                  strip.text = ggplot2$element_text(face = "bold", hjust = 0, size = 13, colour = tinta),
                  panel.grid.major.x = ggplot2$element_blank(), panel.grid.minor = ggplot2$element_blank(),
                  panel.grid.major.y = ggplot2$element_line(colour = "#e6e5e1", linewidth = 0.4),
                  axis.text = ggplot2$element_text(colour = tinta2), axis.title = ggplot2$element_text(colour = tinta2),
                  legend.position = "top", legend.justification = "left",
                  legend.title = ggplot2$element_text(colour = tinta, size = 11),
                  legend.text = ggplot2$element_text(size = 10.5),
                  plot.background = ggplot2$element_rect(fill = "white", colour = NA),
                  plot.margin = ggplot2$margin(14, 18, 10, 14)) +
    ggplot2$guides(fill = ggplot2$guide_legend(nrow = 1))
}
