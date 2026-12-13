plot_mqsr_gcv <- function(fit_dir, fig_dir, fig_dir_selected = fig_dir) {
  suppressPackageStartupMessages({
    library(ggplot2)
  })
  ensure_dir(fig_dir)
  ensure_dir(fig_dir_selected)

  scores_path <- file.path(fit_dir, "gcv_scores.csv")
  sel_path    <- file.path(fit_dir, "lambda_selected.csv")
  if (!file.exists(scores_path) || !file.exists(sel_path)) {
    stop("Missing GCV CSV files in ", fit_dir)
  }

  scores <- read.csv(scores_path, stringsAsFactors = FALSE)
  sel    <- read.csv(sel_path, stringsAsFactors = FALSE)
  sel    <- sel[order(sel$alpha), , drop = FALSE]

  u_alphas <- sort(unique(scores$alpha))

  build_clean_gcv_facet <- function(sub_alphas, ncol_val, nrow_val, x_min = -7.0) {
    sc_sub  <- scores[scores$alpha %in% sub_alphas & scores$log10_lambda >= x_min - 1e-9, , drop = FALSE]
    sel_sub <- sel[sel$alpha %in% sub_alphas, , drop = FALSE]
    min_sub <- sc_sub[sc_sub$selected == 1L, , drop = FALSE]

    lvl_expr <- sprintf("alpha == %.2f", sort(sub_alphas))
    to_expr <- function(a) factor(sprintf("alpha == %.2f", a), levels = lvl_expr)

    sc_sub$alpha_expr  <- to_expr(sc_sub$alpha)
    sel_sub$alpha_expr <- to_expr(sel_sub$alpha)
    min_sub$alpha_expr <- to_expr(min_sub$alpha)

    ggplot(sc_sub, aes(x = log10_lambda, y = gcv_station)) +
      geom_line(color = "#1F4E79", linewidth = 0.75) +
      geom_point(color = "#1F4E79", size = 1.3) +
      geom_vline(
        data = sel_sub,
        aes(xintercept = log10_lambda),
        linetype = "dashed", color = "#C00000", linewidth = 0.65
      ) +
      geom_point(data = min_sub, color = "#C00000", size = 2.1) +
      scale_x_continuous(breaks = seq(x_min, -3, by = 1)) +
      scale_y_continuous(labels = function(x) format(x, digits = 3, scientific = FALSE, trim = TRUE)) +
      facet_wrap(~ alpha_expr, nrow = nrow_val, ncol = ncol_val, scales = "free_y", labeller = label_parsed) +
      labs(
        x = expression(log[10](lambda)),
        y = "GCV"
      ) +
      theme_bw(base_size = 11) +
      theme(
        strip.background = element_rect(fill = "#E6E9EF", color = "grey75"),
        strip.text = element_text(size = 10.5, face = "bold", color = "black", margin = margin(t = 3, b = 3)),
        panel.grid.minor = element_blank(),
        legend.position = "none"
      )
  }

  # 1. Clean multi-page PDF covering all 50 quantiles (D1 fit only; 5 pages x 10 panels)
  out_pdf <- file.path(fig_dir, "fig_mqsr_gcv_all_alphas.pdf")
  per_page <- 10L
  n_pages <- ceiling(length(u_alphas) / per_page)
  grDevices::pdf(file = out_pdf, width = 9.0, height = 11.2, useDingbats = FALSE)
  tryCatch({
    for (pg in seq_len(n_pages)) {
      i1 <- (pg - 1L) * per_page + 1L
      i2 <- min(length(u_alphas), pg * per_page)
      sub_a <- u_alphas[i1:i2]
      n_rows_pg <- ceiling(length(sub_a) / 2L)
      x_min_pg <- if (max(sub_a) <= 0.59 + 1e-9) -6.0 else -7.0
      p_pg <- build_clean_gcv_facet(sub_a, ncol_val = 2L, nrow_val = n_rows_pg, x_min = x_min_pg)
      print(p_pg)
    }
  }, finally = {
    grDevices::dev.off()
  })

  # 2. Clean single-panel PNG of selected log10(lambda(alpha)) for the D1 fit only
  p_sel <- ggplot(sel, aes(x = alpha, y = log10_lambda)) +
    geom_line(color = "#1F4E79", linewidth = 0.85) +
    geom_point(color = "#1F4E79", size = 2.3) +
    scale_x_continuous(breaks = seq(0.05, 0.95, by = 0.10)) +
    scale_y_continuous(breaks = seq(-8.0, -3.0, by = 0.5), limits = c(-8.05, -2.95)) +
    labs(
      x = expression(Quantile ~ level ~ alpha),
      y = expression("Selected " * log[10](lambda))
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank()
    )

  out_sel <- file.path(fig_dir_selected, "fig_mqsr_gcv_selected.png")
  ggsave(filename = out_sel, plot = p_sel, device = "png", width = 9.5, height = 5.0, dpi = 300, bg = "white")

  invisible(list(pdf_all = out_pdf, selected = out_sel))
}

plot_mqsr_gcv_nested_stability <- function(d1_sel_path, cv_dir, boot_dir, n_fold, B, out_mqsr_dir, fig_dir) {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
  })
  ensure_dir(fig_dir)
  ensure_dir(out_mqsr_dir)

  d1_sel <- read.csv(d1_sel_path, stringsAsFactors = FALSE)
  d1_sel <- d1_sel[order(d1_sel$alpha), , drop = FALSE]
  alphas <- d1_sel$alpha

  collect_mat <- function(paths, tag) {
    mats <- lapply(paths, function(p) {
      if (!file.exists(p)) stop("Missing nested GCV selection file (", tag, "): ", p)
      d <- read.csv(p, stringsAsFactors = FALSE)
      d <- d[order(d$alpha), , drop = FALSE]
      d$log10_lambda
    })
    do.call(cbind, mats)
  }

  cv_paths   <- file.path(cv_dir, paste0("fold", seq_len(n_fold)), "lambda_selected.csv")
  boot_paths <- file.path(boot_dir, sprintf("rep_%03d", seq_len(B)), "lambda_selected.csv")
  mat_cv   <- collect_mat(cv_paths, "CV")
  mat_boot <- collect_mat(boot_paths, "Bootstrap")

  make_summary_df <- function(mat, source_lbl) {
    data.frame(
      alpha  = alphas,
      source = source_lbl,
      d1     = d1_sel$log10_lambda,
      med    = apply(mat, 1L, stats::median),
      mean   = rowMeans(mat),
      q10    = apply(mat, 1L, stats::quantile, probs = 0.10, names = FALSE),
      q25    = apply(mat, 1L, stats::quantile, probs = 0.25, names = FALSE),
      q75    = apply(mat, 1L, stats::quantile, probs = 0.75, names = FALSE),
      q90    = apply(mat, 1L, stats::quantile, probs = 0.90, names = FALSE),
      stringsAsFactors = FALSE
    )
  }

  df_cv   <- make_summary_df(mat_cv,   'Selected ~ lambda ~ "-" ~ CV')
  df_boot <- make_summary_df(mat_boot, 'Selected ~ lambda ~ "-" ~ bootstrap')
  df_all  <- rbind(df_cv, df_boot)
  df_all$source <- factor(
    df_all$source,
    levels = c('Selected ~ lambda ~ "-" ~ CV', 'Selected ~ lambda ~ "-" ~ bootstrap')
  )

  write.csv(df_all, file.path(out_mqsr_dir, "nested_gcv_lambda_stability.csv"), row.names = FALSE)

  p <- ggplot(df_all, aes(x = alpha)) +
    geom_ribbon(aes(ymin = q25, ymax = q75, fill = "IQR (25%-75%)"), alpha = 0.50) +
    geom_line(aes(y = med, color = "Median"), linewidth = 0.85) +
    scale_fill_manual(
      name = NULL,
      values = c("IQR (25%-75%)" = "#6BAED6")
    ) +
    scale_color_manual(
      name = NULL,
      values = c("Median" = "#08519C")
    ) +
    scale_x_continuous(breaks = seq(0.05, 0.95, by = 0.10)) +
    scale_y_continuous(breaks = seq(-8.0, -3.0, by = 1.0), limits = c(-8.15, -2.85)) +
    facet_wrap(~ source, ncol = 1L, labeller = label_parsed) +
    labs(
      x = expression(Quantile ~ level ~ alpha),
      y = expression("Selected " * log[10](lambda))
    ) +
    theme_bw(base_size = 12) +
    theme(
      strip.background = element_rect(fill = "#B3B3B3", color = NA),
      strip.text = element_text(size = 12.5, face = "bold", color = "black"),
      panel.grid.minor = element_blank(),
      legend.position = "bottom"
    )

  out_stab <- file.path(fig_dir, "fig_mqsr_gcv_nested_stability.png")
  ggsave(filename = out_stab, plot = p, device = "png", width = 10.5, height = 7.0, dpi = 300, bg = "white")
  invisible(list(summary_df = df_all, fig_path = out_stab))
}
