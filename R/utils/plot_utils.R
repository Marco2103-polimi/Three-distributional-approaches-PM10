build_northitaly_map <- function(sh_area,
                                 values_vec,
                                 title_str,
                                 fill_scale,
                                 hide_legend = FALSE,
                                 border_color = "gray35",
                                 border_linewidth = 0.08,
                                 show_legend = NA) {
  suppressPackageStartupMessages(requireNamespace("sf", quietly = TRUE))
  sh_plot <- sh_area
  sh_plot$fill_val <- values_vec

  p <- ggplot2::ggplot(data = sh_plot) +
    ggplot2::theme(
      panel.background = ggplot2::element_blank(),
      title = ggplot2::element_text(face = "bold"),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank()
    ) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = fill_val),
      color = if (is.na(border_color)) NA else border_color,
      linewidth = border_linewidth,
      show.legend = show_legend,
      na.rm = TRUE
    ) +
    fill_scale

  if (!is.null(title_str)) {
    p <- p + ggplot2::ggtitle(title_str)
  }

  if (isTRUE(hide_legend)) {
    p <- p + ggplot2::theme(legend.position = "none")
  }
  p
}

plot_exceedance_prob_map <- function(sh_area, df_exc_prob, out_path, threshold = 50) {
  vals <- df_exc_prob$z[match(as.character(sh_area$id_area), as.character(df_exc_prob$id_area))]
  p <- build_northitaly_map(
    sh_area = sh_area,
    values_vec = vals,
    title_str = bquote(bold("Exceeding" ~ .(threshold) ~ mu * g / m^3 ~ "probability")),
    fill_scale = ggplot2::scale_fill_gradientn(
      colors = viridis::viridis(100),
      name = "",
      limits = NULL,
      na.value = "transparent"
    )
  )
  ggplot2::ggsave(filename = out_path, plot = p, device = "png", width = 10, height = 7, dpi = 300, bg = "white")
  invisible(p)
}

plot_exceedance_days_map <- function(sh_area, df_exc_days, out_path, threshold = 50, days_limit = 35) {
  vals <- df_exc_days$exceeds_days_limit[match(as.character(sh_area$id_area), as.character(df_exc_days$id_area))]
  p <- build_northitaly_map(
    sh_area = sh_area,
    values_vec = vals,
    title_str = bquote(bold("Exceeding" ~ .(threshold) ~ mu * g / m^3 ~ "for >" ~ .(days_limit) ~ "days")),
    fill_scale = ggplot2::scale_fill_manual(
      values = c("TRUE" = "red", "FALSE" = NA),
      guide = "none",
      na.value = "transparent"
    ),
    hide_legend = TRUE
  )
  ggplot2::ggsave(filename = out_path, plot = p, device = "png", width = 10, height = 7, dpi = 300, bg = "white")
  invisible(p)
}

plot_q95_map <- function(sh_area, df_q95, out_path) {
  vals <- df_q95$z[match(as.character(sh_area$id_area), as.character(df_q95$id_area))]
  p <- build_northitaly_map(
    sh_area = sh_area,
    values_vec = vals,
    title_str = "95% quantile",
    fill_scale = ggplot2::scale_fill_gradientn(
      colors = viridis::viridis(100),
      name = "",
      na.value = "transparent"
    )
  )
  ggplot2::ggsave(filename = out_path, plot = p, device = "png", width = 10, height = 7, dpi = 300, bg = "white")
  invisible(p)
}

plot_showcase_densities <- function(densities_list, out_path, xmax_plot = NULL) {
  comuni_names <- names(densities_list)
  col_densities <- vapply(densities_list, function(x) x$color, character(1))

  font_axis <- 2.5
  font_labels <- 3
  xmin_plot <- 10
  if (is.null(xmax_plot)) {
    xmax_plot <- max(vapply(densities_list, function(x) max(x$support, na.rm = TRUE), numeric(1)))
  }
  ymax_plot <- max(vapply(densities_list, function(x) max(x$density, na.rm = TRUE), numeric(1)))

  grDevices::png(filename = out_path, height = 10, width = 10, units = "in", res = 300, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)

  graphics::par(mfrow = c(1, 1), oma = c(1.8, 1, 0, 1))
  for (i in seq_along(densities_list)) {
    seq_x <- densities_list[[i]]$support
    dens_i <- densities_list[[i]]$density
    if (i == 1L) {
      graphics::plot(
        x = seq_x, y = dens_i,
        type = "l", lwd = 1.25,
        main = "", xlab = "", ylab = "",
        col = col_densities[i], xaxt = "n", yaxt = "n",
        xlim = c(xmin_plot, xmax_plot), ylim = c(0, ymax_plot)
      )
    } else {
      graphics::points(
        x = seq_x, y = dens_i,
        type = "l", lwd = 1.25,
        main = "", xlab = "", ylab = "",
        col = col_densities[i], xaxt = "n", yaxt = "n"
      )
    }

    graphics::polygon(
      x = c(min(seq_x), seq_x, max(seq_x)),
      y = c(0, dens_i, 0),
      col = grDevices::adjustcolor(col_densities[i], alpha.f = 0.5),
      border = NA
    )
  }

  xticks <- seq(xmin_plot, floor(xmax_plot), by = 15)
  yticks <- seq(0, ymax_plot, by = 0.025)
  graphics::axis(1, at = xticks, labels = FALSE, lwd.ticks = 2)
  graphics::axis(2, at = yticks, labels = FALSE, lwd.ticks = 2)
  graphics::mtext(xticks, side = 1, line = 2, at = xticks, cex = font_axis)
  graphics::mtext(yticks, side = 2, line = 1.5, at = yticks, cex = font_axis)
  graphics::mtext(expression("PM"[10] ~ "[" * mu * "g/m"^3 * "]"), cex = font_labels, side = 1, line = 6)
  graphics::legend(
    "topright",
    legend = comuni_names,
    col = col_densities,
    pch = 19,
    cex = 2.25
  )

  invisible(out_path)
}

get_paper_method_colors <- function() {
  mako_pal <- viridis::mako(100)[c(15, 32, 48, 65, 82, 92)]
  c(
    "CFRK"          = mako_pal[3L],
    "MQSR"          = mako_pal[2L],
    "BSA-FRK"       = mako_pal[1L],
    "UBK"           = mako_pal[4L],
    "Frechet"       = mako_pal[5L],
    "Local Frechet" = mako_pal[6L],
    "Empirical"     = "navyblue"
  )
}

plot_cv_showcase_densities <- function(plot_data_list, out_path) {
  cols_m   <- get_paper_method_colors()
  mqsr_col <- colorspace::lighten(cols_m[["MQSR"]], amount = 0.15)
  bsa_col  <- colorspace::lighten(cols_m[["BSA-FRK"]], amount = 0.15)
  has_bsa  <- any(vapply(plot_data_list, function(item) !is.null(item$bsa_pdf_df), logical(1)))
  active_models <- if (has_bsa) c("MQSR", "BSA-FRK") else "MQSR"

  global_xmin <- Inf
  global_xmax <- -Inf
  global_ymax <- -Inf

  for (item in plot_data_list) {
    vals <- item$emp_data
    pdf_df <- item$pdf_df
    x_all <- c(vals, pdf_df$x)
    y_all <- pdf_df$pdf
    if (!is.null(item$bsa_pdf_df)) {
      x_all <- c(x_all, item$bsa_pdf_df$x)
      y_all <- c(y_all, item$bsa_pdf_df$pdf)
    }
    global_xmin <- min(global_xmin, min(x_all, na.rm = TRUE))
    global_xmax <- max(global_xmax, max(x_all, na.rm = TRUE))
    hist_max <- max(graphics::hist(vals, breaks = 20, plot = FALSE)$density, na.rm = TRUE)
    global_ymax <- max(global_ymax, hist_max, max(y_all, na.rm = TRUE))
  }

  plots <- vector("list", length(plot_data_list))
  for (i in seq_along(plot_data_list)) {
    item <- plot_data_list[[i]]
    df_emp <- data.frame(val = item$emp_data)
    p <- ggplot2::ggplot() +
      ggplot2::geom_histogram(
        data = df_emp,
        ggplot2::aes(x = val, y = ggplot2::after_stat(density), fill = "Test data"),
        bins = 20,
        color = "white"
      ) +
      ggplot2::geom_line(
        data = item$pdf_df,
        ggplot2::aes(x = x, y = pdf, color = "MQSR", linetype = "MQSR"),
        linewidth = 1.5
      )

    if (!is.null(item$bsa_pdf_df)) {
      p <- p + ggplot2::geom_line(
        data = item$bsa_pdf_df,
        ggplot2::aes(x = x, y = pdf, color = "BSA-FRK", linetype = "BSA-FRK"),
        linewidth = 1.5
      )
    }

    p <- p +
      ggplot2::scale_fill_manual(name = "", values = c("Test data" = "lightgray")) +
      ggplot2::scale_color_manual(
        name = "",
        values = c("MQSR" = mqsr_col, "BSA-FRK" = bsa_col),
        breaks = active_models
      ) +
      ggplot2::scale_linetype_manual(
        name = "",
        values = c("MQSR" = "dotdash", "BSA-FRK" = "dashed"),
        breaks = active_models
      ) +
      ggplot2::labs(
        title = item$name,
        x = expression(PM[10] ~ (mu * g / m^3)),
        y = ""
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 15, face = "bold"),
        axis.title = ggplot2::element_text(size = 17),
        axis.text = ggplot2::element_text(size = 15),
        legend.position = "none"
      ) +
      ggplot2::coord_cartesian(xlim = c(global_xmin, global_xmax), ylim = c(0, global_ymax))

    if (i >= 2L) {
      p <- p + ggplot2::theme(
        axis.text.y = ggplot2::element_blank(),
        axis.ticks.y = ggplot2::element_blank()
      )
    }
    plots[[i]] <- p
  }

  if (length(plots) >= 2L) {
    plots[[2L]] <- plots[[2L]] +
      ggplot2::theme(
        legend.position = c(0.9, 0.98),
        legend.justification = c(1, 1),
        legend.spacing.y = grid::unit(0, "cm"),
        legend.margin = ggplot2::margin(0, 0, 0, 0),
        legend.box.margin = ggplot2::margin(0, 0, 0, 0),
        legend.background = ggplot2::element_rect(fill = "white", color = NA),
        legend.text = ggplot2::element_text(size = 15),
        legend.key.size = grid::unit(1.2, "cm"),
        legend.key.width = grid::unit(1.8, "cm")
      ) +
      ggplot2::guides(
        fill = ggplot2::guide_legend(byrow = TRUE),
        color = ggplot2::guide_legend(byrow = TRUE),
        linetype = ggplot2::guide_legend(byrow = TRUE)
      )
  }

  combined <- gridExtra::arrangeGrob(grobs = plots, nrow = 1)
  ggplot2::ggsave(
    filename = out_path,
    plot = combined,
    device = "png",
    width = 6 * length(plots),
    height = 4,
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
  invisible(out_path)
}

add_city_highlights <- function(p,
                                sh_area,
                                target_cities,
                                label_anchors,
                                label_size = 3.2,
                                border_linewidth = 0.75,
                                arrow_linewidth = 0.55) {
  hl_sf <- sh_area[as.character(sh_area$COMUNE) %in% target_cities, , drop = FALSE]
  if (nrow(hl_sf) == 0L) {
    return(p)
  }

  hl_geo <- if (!identical(sf::st_crs(hl_sf)$epsg, 4326L)) {
    sf::st_transform(hl_sf, 4326L)
  } else {
    hl_sf
  }
  cents <- suppressWarnings(sf::st_coordinates(sf::st_centroid(sf::st_geometry(hl_geo))))

  df_ann <- data.frame(
    COMUNE = as.character(hl_geo$COMUNE),
    x_end  = cents[, 1L],
    y_end  = cents[, 2L],
    x_lbl  = vapply(as.character(hl_geo$COMUNE), function(nm) label_anchors[[nm]][["x"]], numeric(1)),
    y_lbl  = vapply(as.character(hl_geo$COMUNE), function(nm) label_anchors[[nm]][["y"]], numeric(1)),
    stringsAsFactors = FALSE
  )

  p +
    ggplot2::geom_sf(
      data = hl_geo,
      fill = NA,
      color = "black",
      linewidth = border_linewidth,
      inherit.aes = FALSE
    ) +
    ggplot2::geom_segment(
      data = df_ann,
      ggplot2::aes(x = x_lbl, y = y_lbl, xend = x_end, yend = y_end),
      color = "black",
      linewidth = arrow_linewidth,
      arrow = grid::arrow(length = grid::unit(0.18, "cm"), type = "closed"),
      inherit.aes = FALSE
    ) +
    ggplot2::geom_label(
      data = df_ann,
      ggplot2::aes(x = x_lbl, y = y_lbl, label = COMUNE),
      fill = "white",
      color = "black",
      fontface = "bold",
      size = label_size,
      linewidth = 0.4,
      label.padding = grid::unit(0.22, "lines"),
      inherit.aes = FALSE
    )
}

add_who_city_highlights <- function(p, sh_area) {
  add_city_highlights(
    p = p,
    sh_area = sh_area,
    target_cities = c("Torino", "Milano", "Modena"),
    label_anchors = list(
      "Torino" = c(x = 7.05, y = 44.08),
      "Milano" = c(x = 8.65, y = 46.85),
      "Modena" = c(x = 11.00, y = 43.82)
    ),
    label_size = 5.0,
    border_linewidth = 0.9,
    arrow_linewidth = 0.65
  )
}

add_showcase_city_highlights <- function(p, sh_area) {
  add_city_highlights(
    p = p,
    sh_area = sh_area,
    target_cities = c("Imperia", "Parma", "Montichiari"),
    label_anchors = list(
      "Imperia"     = c(x = 6.95, y = 43.85),
      "Parma"       = c(x = 10.40, y = 43.82),
      "Montichiari" = c(x = 11.45, y = 46.88)
    ),
    label_size = 5.5,
    border_linewidth = 0.95,
    arrow_linewidth = 0.70
  )
}

plot_who_short_term_map <- function(sh_area, df_who_short, out_path) {
  cols_who_st <- c(
    "<= 45 (AQG)"       = "#2b83ba",
    "(45, 50] (IT4)"    = "#abdda4",
    "(50, 75] (IT3)"    = "#ffffbf",
    "(75, 100] (IT2)"   = "#fdae61",
    "(100, 150] (IT1)"  = "#d7191c",
    "> 150 (Above IT1)" = "#5e0000"
  )
  sh_plot <- sh_area
  who_vals <- as.character(df_who_short$who_target[match(as.character(sh_area$id_area), as.character(df_who_short$id_area))])
  who_vals[who_vals == "> 150 (Oltre IT1)"] <- "> 150 (Above IT1)"
  sh_plot$who_target_st <- factor(who_vals, levels = names(cols_who_st), ordered = TRUE)

  p <- ggplot2::ggplot(data = sh_plot) +
    ggplot2::theme(
      panel.background = ggplot2::element_blank(),
      title = ggplot2::element_text(face = "bold"),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 11),
      legend.title = ggplot2::element_text(size = 12, face = "bold")
    ) +
    ggplot2::ggtitle("WHO Targets (99th Percentile)") +
    ggplot2::geom_sf(
      ggplot2::aes(fill = who_target_st),
      color = "gray35",
      linewidth = 0.05,
      show.legend = TRUE,
      na.rm = TRUE
    ) +
    ggplot2::scale_fill_manual(
      values = cols_who_st,
      name = expression(bold("Target (" * mu * g / m^3 * ")")),
      drop = FALSE,
      na.value = "transparent"
    )
  p <- add_who_city_highlights(p, sh_area)
  ggplot2::ggsave(filename = out_path, plot = p, device = "png", width = 10, height = 7, dpi = 300, bg = "white")
  invisible(p)
}

plot_cv_boxplots_2x2 <- function(fold_metrics_list, out_path) {
  ensure_dir(dirname(out_path))
  cols_m <- get_paper_method_colors()

  raw_names <- names(fold_metrics_list)
  norm_names <- ifelse(raw_names == "Naive", "Empirical", raw_names)
  names(fold_metrics_list) <- norm_names

  all_df <- do.call(rbind, lapply(names(fold_metrics_list), function(m_name) {
    d <- fold_metrics_list[[m_name]]
    d$Method <- m_name
    d
  }))

  exc_order  <- c("Empirical", "UBK", "Frechet", "Local Frechet", "CFRK", "MQSR", "BSA-FRK")
  dist_order <- c("Empirical", "Frechet", "Local Frechet", "MQSR", "BSA-FRK")

  paper_theme <- ggplot2::theme_minimal(base_size = 22) +
    ggplot2::theme(
      axis.title.y = ggplot2::element_text(size = 24, color = "black", margin = ggplot2::margin(r = 8)),
      axis.text.x = ggplot2::element_text(size = 14, color = "black"),
      axis.text.y = ggplot2::element_text(size = 19, color = "black"),
      axis.ticks.x = ggplot2::element_blank(),
      legend.position = "none"
    )

  metric_specs <- list(
    list(col = "RMSE_p",   ylab = "RMSE(p)",                   order = exc_order),
    list(col = "RMSE_q95", ylab = expression(RMSE(q[0.95])),   order = dist_order),
    list(col = "W2",       ylab = "Wasserstein error",         order = dist_order),
    list(col = "CRPS",     ylab = "CRPS",                      order = dist_order)
  )

  panels <- lapply(metric_specs, function(spec) {
    sub_df <- all_df[!is.na(all_df[[spec$col]]), , drop = FALSE]
    lvls <- spec$order[spec$order %in% unique(sub_df$Method)]
    extra_lvls <- setdiff(unique(sub_df$Method), lvls)
    lvls <- c(lvls, extra_lvls)
    sub_df$Method <- factor(sub_df$Method, levels = lvls)

    ggplot2::ggplot(sub_df, ggplot2::aes(x = Method, y = .data[[spec$col]], fill = Method)) +
      ggplot2::geom_boxplot(
        color = "black",
        alpha = 0.7,
        outlier.colour = "black",
        outlier.shape = 1
      ) +
      ggplot2::scale_fill_manual(values = cols_m) +
      ggplot2::labs(title = "", y = spec$ylab, x = "") +
      paper_theme
  })

  combined <- gridExtra::arrangeGrob(grobs = panels, nrow = 2, ncol = 2)
  ggplot2::ggsave(
    filename = out_path,
    plot = combined,
    device = "png",
    width = 18,
    height = 10.5,
    dpi = 300,
    bg = "white"
  )
  invisible(out_path)
}

plot_cv_boxplot_single_metric <- function(fold_metrics_list,
                                          metric_col,
                                          ylab,
                                          out_path,
                                          method_order = c("Empirical", "UBK", "Frechet", "Local Frechet", "CFRK", "MQSR", "BSA-FRK")) {
  ensure_dir(dirname(out_path))
  cols_m <- get_paper_method_colors()

  raw_names <- names(fold_metrics_list)
  norm_names <- ifelse(raw_names == "Naive", "Empirical", raw_names)
  names(fold_metrics_list) <- norm_names

  all_df <- do.call(rbind, lapply(names(fold_metrics_list), function(m_name) {
    d <- fold_metrics_list[[m_name]]
    d$Method <- m_name
    d
  }))

  sub_df <- all_df[!is.na(all_df[[metric_col]]), , drop = FALSE]
  lvls <- method_order[method_order %in% unique(sub_df$Method)]
  extra_lvls <- setdiff(unique(sub_df$Method), lvls)
  lvls <- c(lvls, extra_lvls)
  sub_df$Method <- factor(sub_df$Method, levels = lvls)

  p <- ggplot2::ggplot(sub_df, ggplot2::aes(x = Method, y = .data[[metric_col]], fill = Method)) +
    ggplot2::geom_boxplot(
      color = "black",
      alpha = 0.7,
      outlier.colour = "black",
      outlier.shape = 1
    ) +
    ggplot2::scale_fill_manual(values = cols_m) +
    ggplot2::labs(title = "", y = ylab, x = "") +
    ggplot2::theme_minimal(base_size = 18) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(size = 14.5, color = "black"),
      axis.ticks.x = ggplot2::element_blank(),
      legend.position = "none"
    )

  ggplot2::ggsave(
    filename = out_path,
    plot = p,
    device = "png",
    width = 10.5,
    height = 5.5,
    dpi = 300,
    bg = "white"
  )
  invisible(out_path)
}

plot_exceedance_prob_multi <- function(sh_area,
                                       exc_prob_list,
                                       out_path,
                                       threshold = 50,
                                       model_order = c("CFRK", "MQSR", "BSA-FRK")) {
  ensure_dir(dirname(out_path))
  avail <- model_order[model_order %in% names(exc_prob_list)]
  if (length(avail) == 0L) {
    stop("No model outputs supplied to plot_exceedance_prob_multi().")
  }

  all_vals <- unlist(lapply(avail, function(m) exc_prob_list[[m]]$z), use.names = FALSE)
  rng <- range(all_vals, na.rm = TRUE)
  sh_ids <- as.character(sh_area$id_area)

  panels <- lapply(avail, function(m) {
    df_m <- exc_prob_list[[m]]
    vals <- df_m$z[match(sh_ids, as.character(df_m$id_area))]
    build_northitaly_map(
      sh_area = sh_area,
      values_vec = vals,
      title_str = bquote(bold(.(m) * ":" ~ P(PM[10] > .(threshold) ~ mu * g / m^3))),
      fill_scale = ggplot2::scale_fill_gradientn(
        colors = viridis::viridis(100),
        name = "",
        limits = rng,
        na.value = "transparent"
      ),
      border_color = NA
    )
  })

  combined <- gridExtra::arrangeGrob(grobs = panels, nrow = 1, ncol = length(panels))
  ggplot2::ggsave(
    filename = out_path,
    plot = combined,
    device = "png",
    width = 6.5 * length(panels),
    height = 5.5,
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
  invisible(out_path)
}

plot_exceedance_days_multi <- function(sh_area,
                                       exc_days_list,
                                       out_path,
                                       threshold = 50,
                                       days_limit = 35,
                                       model_order = c("CFRK", "MQSR", "BSA-FRK"),
                                       stations_sf = NULL) {
  suppressPackageStartupMessages(requireNamespace("sf", quietly = TRUE))
  ensure_dir(dirname(out_path))
  avail <- model_order[model_order %in% names(exc_days_list)]
  if (length(avail) == 0L) {
    stop("No model outputs supplied to plot_exceedance_days_multi().")
  }

  sh_ids <- as.character(sh_area$id_area)
  sh_list <- lapply(avail, function(m) {
    df_m <- exc_days_list[[m]]
    vals <- df_m$exceeds_days_limit[match(sh_ids, as.character(df_m$id_area))]
    s <- sh_area
    s$Method <- m
    s$exceeds <- ifelse(is.na(vals), NA_character_, ifelse(vals, "TRUE", "FALSE"))
    s
  })
  sh_all <- do.call(rbind, sh_list)
  sh_all$Method <- factor(sh_all$Method, levels = avail)

  p <- ggplot2::ggplot(data = sh_all) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = exceeds),
      color = "gray35",
      linewidth = 0.08,
      na.rm = TRUE
    ) +
    ggplot2::scale_fill_manual(
      values = c("TRUE" = "#CD5C6B", "FALSE" = "#BEBEBE"),
      guide = "none",
      na.value = "transparent"
    )

  if (!is.null(stations_sf)) {
    stations_geo <- if (!identical(sf::st_crs(stations_sf), sf::st_crs(sh_area))) {
      sf::st_transform(stations_sf, sf::st_crs(sh_area))
    } else {
      stations_sf
    }
    p <- p + ggplot2::geom_sf(
      data = stations_geo,
      color = "black",
      size = 1.65,
      shape = 16,
      inherit.aes = FALSE
    )
  }

  p <- p +
    ggplot2::facet_wrap(~ Method, ncol = length(avail)) +
    ggplot2::scale_x_continuous(
      breaks = seq(7, 13, by = 2),
      labels = paste0(seq(7, 13, by = 2), "\u00B0E")
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(44, 47, by = 1),
      labels = paste0(format(seq(44, 47, by = 1), nsmall = 1), "\u00B0N")
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "#B3B3B3", color = NA),
      strip.text = ggplot2::element_text(size = 20, face = "bold", color = "black", margin = ggplot2::margin(t = 5, b = 5)),
      panel.border = ggplot2::element_rect(color = "grey80", fill = NA, linewidth = 0.5),
      panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.35),
      panel.grid.minor = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 13, color = "black"),
      axis.ticks = ggplot2::element_blank(),
      legend.position = "none"
    )

  ggplot2::ggsave(
    filename = out_path,
    plot = p,
    device = "png",
    width = 5.6 * length(avail),
    height = 5.0,
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
  invisible(out_path)
}

plot_exc_prob_and_compliance_2x3 <- function(sh_area,
                                             exc_prob_list,
                                             exc_days_list,
                                             out_path,
                                             threshold = 45,
                                             days_limit = 18,
                                             model_order = c("CFRK", "MQSR", "BSA-FRK"),
                                             stations_sf = NULL) {
  suppressPackageStartupMessages({
    requireNamespace("sf", quietly = TRUE)
    requireNamespace("patchwork", quietly = TRUE)
    requireNamespace("viridis", quietly = TRUE)
  })
  ensure_dir(dirname(out_path))

  avail <- model_order[model_order %in% intersect(names(exc_prob_list), names(exc_days_list))]
  if (length(avail) == 0L) {
    stop("No paired exceedance prob & days outputs supplied to plot_exc_prob_and_compliance_2x3().")
  }

  sh_ids <- as.character(sh_area$id_area)

  sh_prob <- do.call(rbind, lapply(avail, function(m) {
    df_m <- exc_prob_list[[m]]
    s <- sh_area
    s$Method <- m
    s$prob <- as.numeric(df_m$z[match(sh_ids, as.character(df_m$id_area))])
    s
  }))
  sh_prob$Method <- factor(sh_prob$Method, levels = avail)
  prob_lim <- range(sh_prob$prob, na.rm = TRUE)

  sh_comp <- do.call(rbind, lapply(avail, function(m) {
    df_m <- exc_days_list[[m]]
    vals <- df_m$exceeds_days_limit[match(sh_ids, as.character(df_m$id_area))]
    s <- sh_area
    s$Method <- m
    s$exceeds <- factor(
      ifelse(is.na(vals), NA_character_, ifelse(vals, "TRUE", "FALSE")),
      levels = c("FALSE", "TRUE")
    )
    s
  }))
  sh_comp$Method <- factor(sh_comp$Method, levels = avail)

  base_theme <- ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      panel.border = ggplot2::element_rect(color = "grey80", fill = NA, linewidth = 0.5),
      panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.35),
      panel.grid.minor = ggplot2::element_blank(),
      panel.spacing.x = grid::unit(0.4, "lines"),
      axis.title = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 15, face = "bold"),
      legend.text = ggplot2::element_text(size = 13, color = "black"),
      plot.margin = ggplot2::margin(t = 4, r = 6, b = 4, l = 6, unit = "pt")
    )

  p_prob <- ggplot2::ggplot(data = sh_prob) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = prob),
      color = "gray25",
      linewidth = 0.05,
      na.rm = TRUE
    ) +
    ggplot2::scale_fill_viridis_c(
      option = "viridis",
      name = "Exc. prob.",
      limits = prob_lim,
      na.value = "transparent"
    ) +
    ggplot2::facet_wrap(~ Method, ncol = length(avail)) +
    ggplot2::scale_x_continuous(
      breaks = seq(7, 13, by = 2),
      labels = paste0(seq(7, 13, by = 2), "\u00B0E")
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(44, 47, by = 1),
      labels = paste0(format(seq(44, 47, by = 1), nsmall = 1), "\u00B0N")
    ) +
    base_theme +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "#B3B3B3", color = NA),
      strip.text = ggplot2::element_text(size = 20, face = "bold", color = "black", margin = ggplot2::margin(t = 5, b = 5)),
      axis.text.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 13.5, color = "black"),
      legend.key.height = grid::unit(1.0, "cm"),
      legend.key.width = grid::unit(0.55, "cm")
    )

  p_comp <- ggplot2::ggplot(data = sh_comp) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = exceeds),
      color = "gray35",
      linewidth = 0.08,
      na.rm = TRUE
    )

  if (!is.null(stations_sf)) {
    stations_geo <- if (!identical(sf::st_crs(stations_sf), sf::st_crs(sh_area))) {
      sf::st_transform(stations_sf, sf::st_crs(sh_area))
    } else {
      stations_sf
    }
    p_comp <- p_comp + ggplot2::geom_sf(
      data = stations_geo,
      color = "black",
      size = 1.65,
      shape = 16,
      inherit.aes = FALSE
    )
  }

  p_comp <- p_comp +
    ggplot2::scale_fill_manual(
      name = "Compliance",
      values = c("FALSE" = "#BEBEBE", "TRUE" = "#CD5C6B"),
      labels = c(
        "FALSE" = paste0("Compliant (\u2264 ", days_limit, "d)"),
        "TRUE"  = paste0("Non-compliant (> ", days_limit, "d)")
      ),
      drop = FALSE,
      na.value = "transparent"
    ) +
    ggplot2::facet_wrap(~ Method, ncol = length(avail)) +
    ggplot2::scale_x_continuous(
      breaks = seq(7, 13, by = 2),
      labels = paste0(seq(7, 13, by = 2), "\u00B0E")
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(44, 47, by = 1),
      labels = paste0(format(seq(44, 47, by = 1), nsmall = 1), "\u00B0N")
    ) +
    base_theme +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(size = 13.5, color = "black"),
      axis.text.y = ggplot2::element_text(size = 13.5, color = "black"),
      legend.key.size = grid::unit(0.65, "cm")
    ) +
    ggplot2::guides(
      fill = ggplot2::guide_legend(override.aes = list(color = "gray35", linewidth = 0.25))
    )

  p_grid <- (p_prob / p_comp) + patchwork::plot_layout(heights = c(1.06, 1.0))

  ggplot2::ggsave(
    filename = out_path,
    plot = p_grid,
    device = "png",
    width = 6.0 * length(avail),
    height = 9.2,
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
  invisible(out_path)
}

plot_compliance_agreement_trafficlight <- function(sh_area,
                                                   exc_days_list,
                                                   out_path,
                                                   threshold = 50,
                                                   days_limit = 35,
                                                   model_order = c("CFRK", "MQSR", "BSA-FRK"),
                                                   highlight_fn = add_showcase_city_highlights) {
  ensure_dir(dirname(out_path))
  avail <- model_order[model_order %in% names(exc_days_list)]
  if (length(avail) < 2L) {
    stop("At least two models are required for plot_compliance_agreement_trafficlight().")
  }

  sh_ids <- as.character(sh_area$id_area)
  mat_nc <- do.call(cbind, lapply(avail, function(m) {
    df_m <- exc_days_list[[m]]
    as.logical(df_m$exceeds_days_limit[match(sh_ids, as.character(df_m$id_area))])
  }))

  n_models <- length(avail)
  n_nc_row <- rowSums(mat_nc)
  status_levels <- c("All compliant", "Disagreement", "All non-compliant")
  status <- ifelse(
    is.na(n_nc_row), NA_character_,
    ifelse(n_nc_row == 0L, status_levels[1L],
           ifelse(n_nc_row == n_models, status_levels[3L], status_levels[2L]))
  )
  status_fct <- factor(status, levels = status_levels)

  counts <- table(status_fct)

  north_outline <- sf::st_union(sf::st_make_valid(sh_area))

  p <- build_northitaly_map(
    sh_area = sh_area,
    values_vec = status_fct,
    title_str = NULL,
    fill_scale = ggplot2::scale_fill_manual(
      values = c(
        "All compliant"     = "#339933",
        "Disagreement"      = "#ebdb34",
        "All non-compliant" = "darkred"
      ),
      breaks = status_levels,
      labels = c(
        expression("Full agreement " * italic("below") * " threshold"),
        expression("Partial agreement " * italic("below") * " or " * italic("above") * " threshold"),
        expression("Full agreement " * italic("above") * " threshold")
      ),
      drop = FALSE,
      na.value = "transparent",
      name = NULL
    ),
    border_color = "gray45",
    border_linewidth = 0.15,
    show_legend = TRUE
  ) +
    ggplot2::geom_sf(
      data = north_outline,
      fill = NA,
      color = "gray30",
      linewidth = 0.22,
      inherit.aes = FALSE
    ) +
    ggplot2::theme(
      legend.position = c(0.01, 0.99),
      legend.justification = c(0, 1),
      legend.text = ggplot2::element_text(size = 18, hjust = 0),
      legend.background = ggplot2::element_rect(fill = NA, color = NA),
      legend.key.size = grid::unit(0.72, "cm"),
      legend.spacing.y = grid::unit(0.12, "cm")
    ) +
    ggplot2::guides(
      fill = ggplot2::guide_legend(ncol = 1L)
    )
  p <- highlight_fn(p, sh_area)

  ggplot2::ggsave(filename = out_path, plot = p, device = "png", width = 10, height = 6.8, dpi = 300, bg = "white")
  invisible(list(plot = p, counts = counts, status = status_fct))
}

plot_q95_multi <- function(sh_area,
                           q95_list,
                           out_path,
                           model_order = c("MQSR", "BSA-FRK"),
                           stations_sf = NULL) {
  suppressPackageStartupMessages(requireNamespace("sf", quietly = TRUE))
  ensure_dir(dirname(out_path))
  avail <- model_order[model_order %in% names(q95_list)]
  if (length(avail) == 0L) {
    stop("No model outputs supplied to plot_q95_multi().")
  }

  all_vals <- unlist(lapply(avail, function(m) q95_list[[m]]$z), use.names = FALSE)
  rng <- range(all_vals, na.rm = TRUE)
  sh_ids <- as.character(sh_area$id_area)

  sh_list <- lapply(avail, function(m) {
    df_m <- q95_list[[m]]
    s <- sh_area
    s$Method <- m
    s$q95_val <- df_m$z[match(sh_ids, as.character(df_m$id_area))]
    s
  })
  sh_all <- do.call(rbind, sh_list)
  sh_all$Method <- factor(sh_all$Method, levels = avail)

  p <- ggplot2::ggplot(data = sh_all) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = q95_val),
      color = "gray25",
      linewidth = 0.08,
      na.rm = TRUE
    ) +
    ggplot2::scale_fill_viridis_c(
      option = "viridis",
      name = expression(q[95]),
      limits = rng,
      na.value = "transparent"
    )

  if (!is.null(stations_sf)) {
    stations_geo <- if (!identical(sf::st_crs(stations_sf), sf::st_crs(sh_area))) {
      sf::st_transform(stations_sf, sf::st_crs(sh_area))
    } else {
      stations_sf
    }
    p <- p + ggplot2::geom_sf(
      data = stations_geo,
      color = "black",
      size = 0.9,
      shape = 16,
      inherit.aes = FALSE
    )
  }

  p <- p +
    ggplot2::facet_wrap(~ Method, ncol = length(avail)) +
    ggplot2::scale_x_continuous(
      breaks = seq(7, 14, by = 1),
      labels = paste0(seq(7, 14, by = 1), "\u00B0E")
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(44, 47, by = 0.5),
      labels = paste0(format(seq(44, 47, by = 0.5), nsmall = 1), "\u00B0N")
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "#B3B3B3", color = NA),
      strip.text = ggplot2::element_text(size = 14, face = "bold", color = "black"),
      panel.border = ggplot2::element_rect(color = "grey80", fill = NA, linewidth = 0.5),
      panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.35),
      panel.grid.minor = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 9, color = "grey30"),
      axis.ticks = ggplot2::element_blank(),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 14),
      legend.text = ggplot2::element_text(size = 11)
    )

  ggplot2::ggsave(
    filename = out_path,
    plot = p,
    device = "png",
    width = 5.8 * length(avail) + 0.9,
    height = 4.6,
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
  invisible(out_path)
}

plot_who_short_term_multi <- function(sh_area,
                                      who_short_list,
                                      out_path,
                                      model_order = c("MQSR", "BSA-FRK")) {
  suppressPackageStartupMessages(requireNamespace("sf", quietly = TRUE))
  ensure_dir(dirname(out_path))
  avail <- model_order[model_order %in% names(who_short_list)]
  if (length(avail) == 0L) {
    stop("No model outputs supplied to plot_who_short_term_multi().")
  }

  cols_who_st <- c(
    "<= 45 (AQG)"       = "#2b83ba",
    "(45, 50] (IT4)"    = "#abdda4",
    "(50, 75] (IT3)"    = "#ffffbf",
    "(75, 100] (IT2)"   = "#fdae61",
    "(100, 150] (IT1)"  = "#d7191c",
    "> 150 (Above IT1)" = "#5e0000"
  )
  sh_ids <- as.character(sh_area$id_area)

  sh_list <- lapply(avail, function(m) {
    df_m <- who_short_list[[m]]
    raw_vals <- as.character(df_m$who_target[match(sh_ids, as.character(df_m$id_area))])
    raw_vals[raw_vals == "> 150 (Oltre IT1)"] <- "> 150 (Above IT1)"
    s <- sh_area
    s$Method <- m
    s$who_target_st <- factor(raw_vals, levels = names(cols_who_st), ordered = TRUE)
    s
  })
  sh_all <- do.call(rbind, sh_list)
  sh_all$Method <- factor(sh_all$Method, levels = avail)

  p <- ggplot2::ggplot(data = sh_all) +
    ggplot2::geom_sf(
      ggplot2::aes(fill = who_target_st),
      color = "gray35",
      linewidth = 0.05,
      show.legend = TRUE,
      na.rm = TRUE
    ) +
    ggplot2::scale_fill_manual(
      values = cols_who_st,
      name = expression(bold("Target (" * mu * g / m^3 * ")")),
      drop = FALSE,
      na.value = "transparent"
    ) +
    ggplot2::facet_wrap(~ Method, ncol = length(avail)) +
    ggplot2::scale_x_continuous(
      breaks = seq(7, 13, by = 2),
      labels = paste0(seq(7, 13, by = 2), "\u00B0E")
    ) +
    ggplot2::scale_y_continuous(
      breaks = seq(44, 47, by = 1),
      labels = paste0(format(seq(44, 47, by = 1), nsmall = 1), "\u00B0N")
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "#B3B3B3", color = NA),
      strip.text = ggplot2::element_text(size = 20, face = "bold", color = "black", margin = ggplot2::margin(t = 5, b = 5)),
      panel.border = ggplot2::element_rect(color = "grey80", fill = NA, linewidth = 0.5),
      panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.35),
      panel.grid.minor = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = 13, color = "black"),
      axis.ticks = ggplot2::element_blank(),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 16, face = "bold"),
      legend.text = ggplot2::element_text(size = 14.5),
      legend.key.size = grid::unit(0.75, "cm"),
      legend.spacing.y = grid::unit(0.18, "cm")
    )
  p <- add_who_city_highlights(p, sh_area)

  ggplot2::ggsave(
    filename = out_path,
    plot = p,
    device = "png",
    width = 6.2 * length(avail) + 2.8,
    height = 5.6,
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
  invisible(out_path)
}

plot_showcase_densities_multi <- function(densities_by_model,
                                         out_path,
                                         model_order = c("MQSR", "BSA-FRK")) {
  ensure_dir(dirname(out_path))
  avail <- model_order[model_order %in% names(densities_by_model)]
  if (length(avail) == 0L) {
    stop("No model outputs supplied to plot_showcase_densities_multi().")
  }
  if (length(avail) == 1L) {
    return(plot_showcase_densities(densities_by_model[[avail[1L]]], out_path = out_path))
  }

  font_axis <- 2.5
  font_labels <- 3
  xmin_plot <- 10
  xmax_plot <- max(unlist(lapply(avail, function(m) {
    vapply(densities_by_model[[m]], function(x) max(x$support, na.rm = TRUE), numeric(1))
  })), na.rm = TRUE)
  ymax_plot <- max(unlist(lapply(avail, function(m) {
    vapply(densities_by_model[[m]], function(x) max(x$density, na.rm = TRUE), numeric(1))
  })), na.rm = TRUE)

  grDevices::png(filename = out_path, height = 10, width = 10 * length(avail), units = "in", res = 300, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)

  graphics::par(mfrow = c(1, length(avail)), oma = c(1.8, 1, 0, 1))
  for (m in avail) {
    dlist <- densities_by_model[[m]]
    comuni_names <- names(dlist)
    col_densities <- vapply(dlist, function(x) x$color, character(1))

    for (i in seq_along(dlist)) {
      seq_x <- dlist[[i]]$support
      dens_i <- dlist[[i]]$density
      if (i == 1L) {
        graphics::plot(
          x = seq_x, y = dens_i,
          type = "l", lwd = 1.25,
          main = m, cex.main = 2.8,
          xlab = "", ylab = "",
          col = col_densities[i], xaxt = "n", yaxt = "n",
          xlim = c(xmin_plot, xmax_plot), ylim = c(0, ymax_plot)
        )
      } else {
        graphics::points(
          x = seq_x, y = dens_i,
          type = "l", lwd = 1.25,
          col = col_densities[i]
        )
      }

      graphics::polygon(
        x = c(min(seq_x), seq_x, max(seq_x)),
        y = c(0, dens_i, 0),
        col = grDevices::adjustcolor(col_densities[i], alpha.f = 0.5),
        border = NA
      )
    }

    xticks <- seq(xmin_plot, floor(xmax_plot), by = 15)
    yticks <- seq(0, ymax_plot, by = 0.025)
    graphics::axis(1, at = xticks, labels = FALSE, lwd.ticks = 2)
    graphics::axis(2, at = yticks, labels = FALSE, lwd.ticks = 2)
    graphics::mtext(xticks, side = 1, line = 2, at = xticks, cex = font_axis)
    graphics::mtext(yticks, side = 2, line = 1.5, at = yticks, cex = font_axis)
    graphics::mtext(expression("PM"[10] ~ "[" * mu * "g/m"^3 * "]"), cex = font_labels, side = 1, line = 6)
    graphics::legend(
      "topright",
      legend = comuni_names,
      col = col_densities,
      pch = 19,
      cex = 2.25
    )
  }

  invisible(out_path)
}

plot_pairwise_wilcox_bh_table <- function(error_list,
                                          method_names,
                                          title = "",
                                          font_size_cells = 3.2,
                                          font_size_labels = 11) {
  n_m <- length(error_list)
  if (n_m < 2L || n_m != length(method_names)) {
    stop("plot_pairwise_wilcox_bh_table() requires >= 2 matching error vectors and method names.")
  }

  m_tests <- n_m * (n_m - 1L) / 2L
  pair_specs <- vector("list", m_tests)
  p_raw_vec <- numeric(m_tests)
  idx <- 0L

  for (i in seq_len(n_m - 1L)) {
    for (j in (i + 1L):n_m) {
      idx <- idx + 1L
      d_ij <- as.numeric(error_list[[i]]) - as.numeric(error_list[[j]])
      p_raw <- suppressWarnings(stats::wilcox.test(d_ij, mu = 0, alternative = "greater")$p.value)
      pair_specs[[idx]] <- list(i = i, j = j, p_raw = p_raw)
      p_raw_vec[idx] <- p_raw
    }
  }

  p_bh_vec <- stats::p.adjust(p_raw_vec, method = "BH")
  rows_out <- vector("list", m_tests)
  plot_rows <- vector("list", m_tests)

  for (k in seq_len(m_tests)) {
    sp <- pair_specs[[k]]
    i <- sp$i
    j <- sp$j
    p_raw <- sp$p_raw
    p_bh <- p_bh_vec[k]

    signif <- as.character(stats::symnum(
      p_bh,
      corr = FALSE,
      cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
      symbols = c("***", "**", "*", ".", "")
    ))
    p_str <- if (p_bh < 0.001) "<0.001" else sprintf("%.3f", p_bh)
    hyp_str <- paste0("H1: ", method_names[j], " better than ", method_names[i])
    star_sfx <- if (nzchar(signif)) paste0(" ", signif) else ""
    lbl <- paste0("H1: ", method_names[j], "\nbetter than ", method_names[i], "\np = ", p_str, star_sfx)

    fill_cat <- cut(
      p_bh,
      breaks = c(-Inf, 0.01, 0.05, 0.1, Inf),
      labels = c("< 0.01", "0.01 - 0.05", "0.05 - 0.10", ">= 0.10"),
      right = FALSE
    )
    txt_col <- if (p_bh < 0.01) "white" else "black"

    rows_out[[k]] <- data.frame(
      Row_Method = method_names[i],
      Col_Method = method_names[j],
      Hypothesis = hyp_str,
      p_raw      = p_raw,
      p_bh       = p_bh,
      Signif     = signif,
      stringsAsFactors = FALSE
    )

    plot_rows[[k]] <- data.frame(
      Row      = factor(method_names[i], levels = rev(method_names)),
      Col      = factor(method_names[j], levels = method_names),
      label    = lbl,
      fill_cat = fill_cat,
      txt_col  = txt_col,
      stringsAsFactors = FALSE
    )
  }

  df_out <- do.call(rbind, rows_out)
  df_plot <- do.call(rbind, plot_rows)

  p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = Col, y = Row, fill = fill_cat)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.9) +
    ggplot2::geom_text(
      ggplot2::aes(label = label, color = txt_col),
      size = font_size_cells,
      lineheight = 0.88,
      fontface = "bold"
    ) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_fill_manual(
      values = c(
        "< 0.01"      = "#2b8cbe",
        "0.01 - 0.05" = "#7bccc4",
        "0.05 - 0.10" = "#ccebc5",
        ">= 0.10"     = "#f0f0f0"
      ),
      drop = FALSE,
      name = "p-value (BH)"
    ) +
    ggplot2::scale_x_discrete(position = "top", limits = method_names, drop = FALSE) +
    ggplot2::scale_y_discrete(limits = rev(method_names), drop = FALSE) +
    ggplot2::labs(
      title = title,
      x = "",
      y = "",
      caption = sprintf("Upper triangle unilateral Wilcoxon (m = %d tests, BH); *** p<0.001, ** p<0.01, * p<0.05, . p<0.1", m_tests)
    ) +
    ggplot2::theme_minimal(base_size = font_size_labels) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = font_size_labels + 2),
      axis.text.x = ggplot2::element_text(face = "bold", hjust = 0.5),
      axis.text.y = ggplot2::element_text(face = "bold"),
      plot.caption = ggplot2::element_text(hjust = 0, size = font_size_labels - 2, color = "grey30"),
      legend.position = "right"
    )

  list(plot = p, table = df_out)
}

plot_cv_summary_table <- function(summary_df, out_path) {
  suppressPackageStartupMessages(library(ggplot2))
  ensure_dir(dirname(out_path))

  metric_specs <- list(
    list(key = "RMSE_p",   expr = "RMSE(p)",     digits = 4L),
    list(key = "RMSE_p45", expr = "RMSE(p[2])",  digits = 4L),
    list(key = "RMSE_q95", expr = "RMSE(q[0.95])", digits = 2L),
    list(key = "W2",       expr = "W[2]",        digits = 2L),
    list(key = "CRPS",     expr = "CRPS",        digits = 2L)
  )

  # Keep only metrics present in summary_df with at least one finite value
  metric_specs <- Filter(function(sp) {
    mc <- paste0(sp$key, "_mean")
    (mc %in% names(summary_df)) && any(is.finite(summary_df[[mc]]))
  }, metric_specs)
  n_m <- length(metric_specs)
  if (n_m == 0L) stop("No valid CV metric columns found in summary_df.")

  n_rows <- nrow(summary_df)
  stat_suffix <- c("mean", "median", "sd")
  stat_labels <- c("Mean", "Median", "SD")

  # X-coordinates: col 0 = Method (width 1.85), then n_m blocks of 3 subcolumns (gap 0.35 between blocks)
  x_method <- 0.15
  block_w <- 3.0
  gap_w <- 0.38
  x_start <- 2.55

  col_x <- numeric(n_m * 3L)
  spanner_x <- numeric(n_m)
  spanner_xmin <- numeric(n_m)
  spanner_xmax <- numeric(n_m)
  for (mi in seq_len(n_m)) {
    b0 <- x_start + (mi - 1L) * (block_w + gap_w)
    col_x[((mi - 1L) * 3L + 1L):(mi * 3L)] <- b0 + c(0.45, 1.50, 2.55)
    spanner_x[mi] <- b0 + 1.50
    spanner_xmin[mi] <- b0 + 0.05
    spanner_xmax[mi] <- b0 + 2.95
  }
  x_max <- spanner_xmax[n_m] + 0.15

  # Y-coordinates (top to bottom): title, spanner header, subheader, data rows
  y_top_rule <- n_rows + 2.25
  y_spanner  <- n_rows + 1.75
  y_span_ul  <- n_rows + 1.38
  y_subhdr   <- n_rows + 0.92
  y_mid_rule <- n_rows + 0.45
  y_bot_rule <- 0.40
  y_caption  <- 0.05
  row_y <- rev(seq_len(n_rows))

  # Stripe backgrounds for even rows
  stripe_rows <- which(seq_len(n_rows) %% 2L == 0L)
  df_stripes <- if (length(stripe_rows) > 0L) {
    data.frame(xmin = 0.05, xmax = x_max, ymin = row_y[stripe_rows] - 0.48, ymax = row_y[stripe_rows] + 0.48)
  } else {
    NULL
  }

  # Build cell text data.frame, bolding lowest Mean and lowest Median per metric
  cell_rows <- list()
  for (mi in seq_len(n_m)) {
    sp <- metric_specs[[mi]]
    mean_v <- as.numeric(summary_df[[paste0(sp$key, "_mean")]])
    med_v  <- as.numeric(summary_df[[paste0(sp$key, "_median")]])
    best_mean <- suppressWarnings(min(mean_v[is.finite(mean_v)]))
    best_med  <- suppressWarnings(min(med_v[is.finite(med_v)]))

    for (si in seq_along(stat_suffix)) {
      col_nm <- paste0(sp$key, "_", stat_suffix[si])
      vals <- as.numeric(summary_df[[col_nm]])
      c_idx <- (mi - 1L) * 3L + si
      for (ri in seq_len(n_rows)) {
        v <- vals[ri]
        if (!is.finite(v)) {
          txt <- "\u2014"
          face <- "plain"
          col_t <- "#8C96A0"
        } else {
          txt <- sprintf(paste0("%.", sp$digits, "f"), v)
          is_best <- (si == 1L && abs(v - best_mean) <= 1e-12) ||
                     (si == 2L && abs(v - best_med)  <= 1e-12)
          face <- if (is_best) "bold" else "plain"
          col_t <- if (is_best) "#0B3D6B" else "#1A1A1A"
        }
        cell_rows[[length(cell_rows) + 1L]] <- data.frame(
          x = col_x[c_idx], y = row_y[ri], label = txt,
          fontface = face, color = col_t, stringsAsFactors = FALSE
        )
      }
    }
  }
  df_cells <- do.call(rbind, cell_rows)

  df_methods <- data.frame(
    x = x_method, y = row_y, label = as.character(summary_df$method), stringsAsFactors = FALSE
  )
  df_spanner <- data.frame(
    x = spanner_x, y = y_spanner, xmin = spanner_xmin, xmax = spanner_xmax,
    label = vapply(metric_specs, `[[`, character(1), "expr"), stringsAsFactors = FALSE
  )
  df_subhdr <- data.frame(
    x = col_x, y = y_subhdr, label = rep(stat_labels, times = n_m), stringsAsFactors = FALSE
  )

  p <- ggplot2::ggplot()
  if (!is.null(df_stripes)) {
    p <- p + ggplot2::geom_rect(
      data = df_stripes,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      fill = "#F5F7FA", color = NA
    )
  }

  p <- p +
    # Booktabs rules
    ggplot2::geom_segment(ggplot2::aes(x = 0.05, xend = x_max, y = y_top_rule, yend = y_top_rule),
                          linewidth = 0.85, color = "#1A1A1A") +
    ggplot2::geom_segment(
      data = df_spanner,
      ggplot2::aes(x = xmin, xend = xmax, y = y_span_ul, yend = y_span_ul),
      linewidth = 0.45, color = "#4A4A4A"
    ) +
    ggplot2::geom_segment(ggplot2::aes(x = 0.05, xend = x_max, y = y_mid_rule, yend = y_mid_rule),
                          linewidth = 0.55, color = "#1A1A1A") +
    ggplot2::geom_segment(ggplot2::aes(x = 0.05, xend = x_max, y = y_bot_rule, yend = y_bot_rule),
                          linewidth = 0.85, color = "#1A1A1A") +
    # Headers
    ggplot2::annotate("text", x = x_method, y = y_subhdr, label = "Method",
                      hjust = 0, vjust = 0.5, fontface = "bold", size = 3.8, color = "#1A1A1A") +
    ggplot2::geom_text(
      data = df_spanner,
      ggplot2::aes(x = x, y = y, label = label),
      parse = TRUE, vjust = 0.5, fontface = "bold", size = 4.0, color = "#1A1A1A"
    ) +
    ggplot2::geom_text(
      data = df_subhdr,
      ggplot2::aes(x = x, y = y, label = label),
      vjust = 0.5, fontface = "bold", size = 3.4, color = "#333333"
    ) +
    # Row labels & values
    ggplot2::geom_text(
      data = df_methods,
      ggplot2::aes(x = x, y = y, label = label),
      hjust = 0, vjust = 0.5, fontface = "bold", size = 3.6, color = "#1A1A1A"
    ) +
    ggplot2::geom_text(
      data = df_cells,
      ggplot2::aes(x = x, y = y, label = label, fontface = fontface, color = color),
      vjust = 0.5, size = 3.45
    ) +
    ggplot2::scale_color_identity() +
    ggplot2::annotate(
      "text",
      x = 0.05, y = y_caption,
      label = "Out-of-sample statistics over 30 spatial CV folds. Bold blue highlights the lowest Mean and Median per metric.",
      hjust = 0, vjust = 0.5, size = 3.0, color = "#4A4A4A", fontface = "italic"
    ) +
    ggplot2::labs(title = "30-Fold Spatial Cross-Validation Summary Metrics") +
    ggplot2::coord_cartesian(xlim = c(0, x_max + 0.1), ylim = c(-0.2, n_rows + 2.55), clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 13.5, margin = ggplot2::margin(b = 6)),
      plot.margin = ggplot2::margin(t = 12, r = 14, b = 10, l = 14)
    )

  ggplot2::ggsave(
    filename = out_path,
    plot = p,
    device = "png",
    width = 16.5,
    height = 4.7,
    dpi = 300,
    bg = "white"
  )
  invisible(out_path)
}
