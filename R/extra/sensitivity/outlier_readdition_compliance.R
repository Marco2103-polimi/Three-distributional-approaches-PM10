compute_upper_outlier_readdition_stats <- function(cfg, sh_area) {
  trim_path <- file.path(cfg$paths$outputs_trim, "misurazioni_trimmed.rds")
  d1_meta_path <- file.path(cfg$paths$d1_trimmed, "D1_metadata.rds")
  if (!file.exists(trim_path) || !file.exists(d1_meta_path)) {
    stop("Missing trimming or D1 metadata files for outlier re-addition check.")
  }

  df_obs_trim <- readRDS(trim_path)
  d1_meta <- readRDS(d1_meta_path)

  vec_locs_id_comuni <- map_stations_to_municipalities(
    locs = d1_meta$locs,
    sh_area = sh_area,
    lon_scale = cfg$lon_scale
  )
  st_codes <- as.character(d1_meta$df_centraline$air_quality_station_nat_code)
  st_to_muni <- stats::setNames(as.character(vec_locs_id_comuni), st_codes)

  obs_st <- as.character(df_obs_trim$air_quality_station_nat_code)
  obs_muni <- unname(st_to_muni[obs_st])
  valid <- !is.na(obs_muni)
  if (!all(valid)) {
    stop("Unmatched stations in misurazioni_trimmed.rds during outlier re-addition check.")
  }

  df_work <- data.frame(
    id_area        = obs_muni,
    is_clean       = as.integer(df_obs_trim$UO == 0 & df_obs_trim$LO == 0),
    is_uo          = as.integer(df_obs_trim$UO == 1),
    is_uo_over_thr = as.integer(df_obs_trim$UO == 1 & df_obs_trim$values_numeric > as.numeric(cfg$exceedance_threshold)),
    stringsAsFactors = FALSE
  )

  agg <- stats::aggregate(
    cbind(is_clean, is_uo, is_uo_over_thr) ~ id_area,
    data = df_work,
    FUN = sum
  )
  colnames(agg) <- c("id_area", "n_clean", "n_uo", "n_uo_over_thr")
  agg
}

plot_outlier_decision_change_1x3 <- function(sh_area,
                                             sens_all,
                                             out_path,
                                             model_order = c("CFRK", "MQSR", "BSA-FRK")) {
  ensure_dir(dirname(out_path))
  avail_models <- model_order[model_order %in% as.character(unique(sens_all$method))]
  if (length(avail_models) == 0L) {
    stop("No model decision comparisons supplied to plot_outlier_decision_change_1x3().")
  }

  sens_all$method <- factor(sens_all$method, levels = avail_models, ordered = TRUE)
  sh_base <- sh_area
  sh_base$id_area <- as.character(sh_base$id_area)

  sf_sens <- merge(
    sh_base[, c("id_area", "COMUNE", "geometry")],
    sens_all,
    by = "id_area",
    all = FALSE
  )

  cols_sens <- c(
    "Decision kept"    = "grey35",
    "Decision changed" = "#d7191c"
  )

  p <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = sh_base, fill = "white", color = "grey85", linewidth = 0.05) +
    ggplot2::geom_sf(data = sf_sens, ggplot2::aes(fill = status), color = NA) +
    ggplot2::scale_fill_manual(values = cols_sens, name = "", drop = FALSE) +
    ggplot2::facet_wrap(~ method, nrow = 1) +
    ggplot2::theme_light() +
    ggplot2::theme(
      plot.margin = ggplot2::unit(c(0.1, 0.1, 0.1, 1), "cm"),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 12),
      strip.text = ggplot2::element_text(size = 16, face = "bold", colour = "black")
    )

  ggplot2::ggsave(
    filename = out_path,
    plot = p,
    device = "pdf",
    width = 16,
    height = 7,
    bg = "white"
  )
  invisible(out_path)
}

run_extra_outlier_readdition_check <- function(cfg) {
  cat("=== Extra [Sensitivity]: Upper-outlier (UO > Q99) ex-post re-addition compliance check ===\n")
  sens_dir <- file.path(cfg$paths$outputs_extra_sens, "outlier_readdition")
  ensure_dir(sens_dir)
  ensure_dir(cfg$paths$paper_figures_supp)

  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  sh_area_north_geocoord$id_area <- as.character(sh_area_north_geocoord$id_area)

  comuni_uo_stats <- compute_upper_outlier_readdition_stats(cfg, sh_area = sh_area_north_geocoord)
  muni_names <- setNames(as.character(sh_area_north_geocoord$COMUNE), sh_area_north_geocoord$id_area)

  exc_prob_fname <- paste0("df_areal_solution-", cfg$exceedance_threshold, ".rds")
  sol_paths <- list(
    "CFRK"    = file.path(cfg$paths$outputs_cfrk, exc_prob_fname),
    "MQSR"    = file.path(cfg$paths$outputs_mqsr, exc_prob_fname),
    "BSA-FRK" = file.path(cfg$paths$outputs_bsa_frk, exc_prob_fname)
  )

  sens_parts <- list()
  summary_rows <- list()

  for (m_name in names(sol_paths)) {
    p_sol <- sol_paths[[m_name]]
    if (!file.exists(p_sol)) {
      stop("Missing exceedance probability file for ", m_name, ": ", p_sol)
    }
    df_sol <- readRDS(p_sol)
    df_sol$id_area <- as.character(df_sol$id_area)
    df_join <- merge(
      df_sol[, c("id_area", "z"), drop = FALSE],
      comuni_uo_stats,
      by = "id_area",
      all = FALSE,
      sort = FALSE
    )

    df_join$z_new <- (df_join$z * df_join$n_clean + df_join$n_uo_over_thr) /
      (df_join$n_clean + df_join$n_uo)
    df_join$dec_base <- (df_join$z * 365) > cfg$exceedance_days_limit
    df_join$dec_new <- (df_join$z_new * 365) > cfg$exceedance_days_limit
    df_join$changed <- df_join$dec_base != df_join$dec_new
    df_join$direction <- ifelse(
      !df_join$changed,
      "Unchanged",
      ifelse(!df_join$dec_base & df_join$dec_new, "Compliant -> Non-compliant", "Non-compliant -> Compliant")
    )
    df_join$status <- factor(
      ifelse(df_join$changed, "Decision changed", "Decision kept"),
      levels = c("Decision kept", "Decision changed")
    )
    df_join$method <- m_name
    df_join$COMUNE <- unname(muni_names[df_join$id_area])

    n_chg <- sum(df_join$changed, na.rm = TRUE)
    n_tot <- nrow(df_join)
    pct_chg <- 100 * n_chg / n_tot
    cat(sprintf(
      "  [%s] %d / %d station municipalities changed decision (%.2f%%)\n",
      m_name, n_chg, n_tot, pct_chg
    ))

    sens_parts[[m_name]] <- df_join
    summary_rows[[m_name]] <- data.frame(
      method = m_name,
      n_changed = n_chg,
      n_total = n_tot,
      pct_changed = pct_chg,
      changed_municipalities = paste(
        sprintf("%s (%s: %.1fd -> %.1fd)",
                df_join$COMUNE[df_join$changed],
                df_join$id_area[df_join$changed],
                df_join$z[df_join$changed] * 365,
                df_join$z_new[df_join$changed] * 365),
        collapse = "; "
      ),
      stringsAsFactors = FALSE
    )
  }

  sens_all <- do.call(rbind, sens_parts)
  rownames(sens_all) <- NULL
  summary_df <- do.call(rbind, summary_rows)
  rownames(summary_df) <- NULL

  out_pdf <- file.path(cfg$paths$paper_figures_supp, "fig_supp_outlier_readdition_decision_change.pdf")
  plot_outlier_decision_change_1x3(
    sh_area = sh_area_north_geocoord,
    sens_all = sens_all,
    out_path = out_pdf
  )

  saveRDS(sens_all, file = file.path(sens_dir, "outlier_readdition_decisions.rds"))
  write.csv(summary_df, file = file.path(sens_dir, "outlier_readdition_summary.csv"), row.names = FALSE)
  cat("Saved supplementary outlier re-addition figure:", out_pdf, "\n")

  invisible(list(details = sens_all, summary = summary_df, out_pdf = out_pdf))
}
