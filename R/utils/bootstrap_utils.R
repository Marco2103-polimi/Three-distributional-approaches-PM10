list_to_padded_matrix <- function(data_list, fill_value = -1L) {
  max_len <- max(vapply(data_list, length, integer(1)))
  do.call(rbind, lapply(data_list, function(x) {
    c(as.integer(x), rep(as.integer(fill_value), max_len - length(x)))
  }))
}

resolve_boot_showcase_map <- function(cfg, sh_area) {
  sh_ids <- as.character(sh_area$id_area)
  sh_names <- as.character(sh_area$COMUNE)

  showcase_map <- list()
  for (nm in cfg$cv_showcase_municipalities) {
    hit <- which(sh_names == nm)
    if (length(hit) != 1L) {
      stop("Could not uniquely match cv_showcase municipality '", nm, "' in sh_area_north_geocoord.")
    }
    showcase_map[[nm]] <- list(id_area = sh_ids[hit[1L]], color = "black")
  }
  for (spec_group in list(cfg$showcase_municipalities, cfg$showcase_2_municipalities)) {
    for (nm in names(spec_group)) {
      if (nm %in% names(showcase_map)) next
      spec <- spec_group[[nm]]
      id_str <- as.character(spec$id)
      if (!(id_str %in% sh_ids)) {
        stop("Showcase municipality '", nm, "' id_area=", id_str, " not found in sh_area_north_geocoord.")
      }
      showcase_map[[nm]] <- list(id_area = id_str, color = spec$color)
    }
  }
  showcase_map
}

generate_mb_boot_splits <- function(cfg, out_boot_dir = cfg$paths$outputs_boot_mb) {
  ensure_dir(out_boot_dir)
  bp <- cfg$boot_params

  cat(sprintf(
    "=== Step 06 [Bootstrap Setup]: Generating %d moving-block bootstrap replicates on D0 (block_L = %.2f) ===\n",
    bp$B, bp$block_L
  ))
  d0_meta <- readRDS(file.path(cfg$paths$trim_inputs, "D0_metadata.rds"))
  df_centraline <- d0_meta$df_centraline
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))

  df_centraline_geo <- sf::st_transform(df_centraline, sf::st_crs(sh_area_north_geocoord))
  coords_geo <- sf::st_coordinates(sf::st_geometry(df_centraline_geo))

  set.seed(bp$seed)
  ids_boot <- ecostats::BlockBootID(
    x = coords_geo[, 1L],
    y = coords_geo[, 2L],
    block_L = bp$block_L,
    nBoot = bp$B
  )

  boot_indices_loc <- lapply(seq_len(nrow(ids_boot)), function(b) as.integer(ids_boot[b, ]))
  saveRDS(boot_indices_loc, file = file.path(out_boot_dir, "boot_idxs_loc.rds"))
  write.table(
    list_to_padded_matrix(boot_indices_loc, fill_value = -1L),
    file = file.path(out_boot_dir, "boot_idxs_loc.csv"),
    row.names = FALSE, col.names = FALSE, sep = ","
  )

  cat(sprintf(
    "Generated %d moving-block bootstrap replicates on D0 (avg stations=%.1f / %d, avg unique=%.1f).\n",
    bp$B,
    mean(vapply(boot_indices_loc, length, integer(1))),
    nrow(coords_geo),
    mean(vapply(boot_indices_loc, function(x) length(unique(x)), integer(1)))
  ))
  invisible(boot_indices_loc)
}

run_trimming_boot <- function(cfg,
                              boot_dir = cfg$paths$outputs_boot_mb,
                              n_workers = min(12L, as.integer(cfg$cv_workers)),
                              resume = isTRUE(cfg$use_cache)) {
  boot_idxs_loc <- readRDS(file.path(boot_dir, "boot_idxs_loc.rds"))
  B <- length(boot_idxs_loc)
  if (B < as.integer(cfg$boot_params$B)) {
    stop("boot_idxs_loc.rds contains only ", B, " replicates (expected ", cfg$boot_params$B, ").")
  }

  d0_meta <- readRDS(file.path(cfg$paths$trim_inputs, "D0_metadata.rds"))
  n_obs_rip_d0 <- d0_meta$n_obs_rip
  st_to_obs_d0 <- split(seq_len(sum(n_obs_rip_d0)), rep(seq_along(n_obs_rip_d0), times = n_obs_rip_d0))
  y_d0 <- read.csv(file.path(cfg$paths$trim_inputs, "y.csv"))$x
  locs_rip_d0 <- as.matrix(read.csv(file.path(cfg$paths$trim_inputs, "locs_rip.csv"))[, -1L, drop = FALSE])
  X_rip_d0 <- as.matrix(read.csv(file.path(cfg$paths$trim_inputs, "X_rip.csv"))[, -1L, drop = FALSE])

  rep_dirs <- file.path(boot_dir, sprintf("rep_%03d", seq_len(B)))
  pending <- integer(0)
  for (b in seq_len(B)) {
    rd <- rep_dirs[b]
    ensure_dir(rd)
    csv_paths <- file.path(rd, c("f_1.csv", "beta_1.csv", "f_99.csv", "beta_99.csv"))
    has_csv <- isTRUE(resume) && all(file.exists(csv_paths)) && all(file.info(csv_paths)$size > 0)
    if (!has_csv) pending <- c(pending, b)
  }

  cat(sprintf("=== Step 06 [Trimming Boot]: Running Q1/Q99 trimming for %d/%d pending bootstrap replicates ===\n",
              length(pending), B))
  if (length(pending) == 0L) {
    return(invisible(TRUE))
  }

  batch_size <- 24L
  batches <- split(pending, ceiling(seq_along(pending) / batch_size))
  for (batch_idx in seq_along(batches)) {
    b_reps <- batches[[batch_idx]]
    for (b in b_reps) {
      rd <- rep_dirs[b]
      idx_st <- boot_idxs_loc[[b]]
      g_idx <- unlist(st_to_obs_d0[idx_st], use.names = FALSE)
      write_csv_formatted(y_d0[g_idx],                       file.path(rd, "y_d0_boot.csv"),        digits = 16)
      write_csv_formatted(locs_rip_d0[g_idx, , drop = FALSE], file.path(rd, "locs_rip_d0_boot.csv"), digits = 16)
      write_csv_formatted(X_rip_d0[g_idx, , drop = FALSE],    file.path(rd, "X_rip_d0_boot.csv"),    digits = 16)
    }

    jobs_trim <- lapply(b_reps, function(b) {
      rd <- rep_dirs[b]
      list(
        tag = sprintf("rep%03d", b),
        args_named = c(
          "mesh-dir" = cfg$paths$mesh_dir,
          "y"        = file.path(rd, "y_d0_boot.csv"),
          "locs"     = file.path(rd, "locs_rip_d0_boot.csv"),
          "X"        = file.path(rd, "X_rip_d0_boot.csv"),
          "out-dir"  = rd
        ),
        expected_outputs = file.path(rd, c("f_1.csv", "beta_1.csv", "f_99.csv", "beta_99.csv"))
      )
    })

    run_cpp_parallel_jobs(
      cfg = cfg,
      binary_name = "mqsr_trimming",
      jobs_list = jobs_trim,
      n_workers = as.integer(n_workers),
      log_prefix = paste0("trim_boot_b", batch_idx),
      skip_existing = FALSE
    )

    for (b in b_reps) {
      rd <- rep_dirs[b]
      raw_csvs <- file.path(rd, c("y_d0_boot.csv", "locs_rip_d0_boot.csv", "X_rip_d0_boot.csv"))
      unlink(raw_csvs[file.exists(raw_csvs)])
    }
  }

  invisible(TRUE)
}

build_boot_trimmed_replicate_datasets <- function(cfg, boot_dir = cfg$paths$outputs_boot_mb) {
  suppressPackageStartupMessages(library(fdaPDE))

  boot_idxs_loc <- readRDS(file.path(boot_dir, "boot_idxs_loc.rds"))
  B <- length(boot_idxs_loc)
  cat(sprintf("=== Step 06 [Trimming Boot]: Validating Q1/Q99 and building trimmed datasets for %d replicates ===\n", B))

  d0_meta <- readRDS(file.path(cfg$paths$trim_inputs, "D0_metadata.rds"))
  df_centraline <- d0_meta$df_centraline
  df_obs_d0 <- d0_meta$df_observations_D0
  locs <- d0_meta$locs
  X_st <- d0_meta$X
  X_eval <- d0_meta$X_eval
  n_st <- nrow(locs)
  station_codes <- as.character(df_centraline$air_quality_station_nat_code)
  obs_by_station_d0 <- split(df_obs_d0, as.character(df_obs_d0$air_quality_station_nat_code))[station_codes]

  mesh <- readRDS(file.path(cfg$paths$geometries, "mesh_canotto_inla/mesh.RData"))
  FEMbasis <- fdaPDE::create.FEM.basis(mesh)
  eval_points_scaled <- readRDS(file.path(cfg$paths$geometries, "EvalPoints_grid.rds"))
  eval_points_scaled[, 1L] <- eval_points_scaled[, 1L] * cfg$lon_scale
  df_nodes_areas <- readRDS(file.path(cfg$paths$geometries, "df_nodesEval_areas_com.rds"))
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  sh_ids <- as.character(sh_area_north_geocoord$id_area)

  unique_eval_ids <- as.character(unique(df_nodes_areas$id_area))
  counts_area <- as.vector(table(df_nodes_areas$id_area)[unique_eval_ids])
  idx_sh_match <- match(sh_ids, unique_eval_ids)
  if (anyNA(idx_sh_match)) {
    stop("Missing EvalPoints municipal mapping for ", sum(is.na(idx_sh_match)), " municipalities.")
  }

  eval_trim_surface <- function(rd, alpha_int, target_locs, target_X) {
    f_vec <- read.csv(file.path(rd, paste0("f_", alpha_int, ".csv")), header = FALSE)$V1
    b_vec <- suppressWarnings(
      read.csv(file.path(rd, paste0("beta_", alpha_int, ".csv")), header = FALSE)$V1
    )
    f_at_locs <- as.vector(fdaPDE::eval.FEM(fdaPDE::FEM(coeff = f_vec, FEMbasis = FEMbasis), locations = target_locs))
    (f_at_locs + as.vector(target_X %*% b_vec)) * cfg$y_scale
  }

  trim_rows <- vector("list", B)
  for (b in seq_len(B)) {
    rd <- file.path(boot_dir, sprintf("rep_%03d", b))
    idx_st <- boot_idxs_loc[[b]]
    uniq_idx <- sort(unique(idx_st))

    q1_st <- eval_trim_surface(rd, 1L, locs, X_st)
    q99_st <- eval_trim_surface(rd, 99L, locs, X_st)
    gap_st <- min(q99_st - q1_st)

    q1_eval <- eval_trim_surface(rd, 1L, eval_points_scaled, X_eval)
    q99_eval <- eval_trim_surface(rd, 99L, eval_points_scaled, X_eval)
    mat_eval <- rowsum(cbind(q1_eval, q99_eval), group = df_nodes_areas$id_area, reorder = FALSE)
    mat_eval <- mat_eval[unique_eval_ids, , drop = FALSE] / counts_area
    q1_muni <- unname(mat_eval[idx_sh_match, 1L])
    q99_muni <- unname(mat_eval[idx_sh_match, 2L])
    gap_muni <- min(q99_muni - q1_muni)
    min_q99_m <- min(q99_muni)

    obs_trim_list <- vector("list", n_st)
    n_tot_st <- integer(n_st)
    n_trim_st <- integer(n_st)
    for (s in uniq_idx) {
      df_s <- obs_by_station_d0[[s]]
      n_tot_st[s] <- nrow(df_s)
      keep <- df_s$values_numeric >= q1_st[s] & df_s$values_numeric <= q99_st[s]
      df_s_trim <- df_s[keep, , drop = FALSE]
      n_trim_st[s] <- nrow(df_s_trim)
      obs_trim_list[[s]] <- df_s_trim
    }
    min_ntrim <- min(n_trim_st[uniq_idx])

    if (!is.finite(gap_st) || !is.finite(gap_muni) || !is.finite(min_q99_m) ||
        gap_st <= 0 || gap_muni <= 0 || min_q99_m <= 0 || min_ntrim < 10L) {
      stop(sprintf(
        "Bootstrap trimming validity failure in replicate %d (gap_st=%.3f, gap_muni=%.3f, min_Q99=%.3f, min_ntrim=%d).",
        b, gap_st, gap_muni, min_q99_m, min_ntrim
      ))
    }

    df_obs_trim_uniq <- do.call(rbind, obs_trim_list[uniq_idx])
    rownames(df_obs_trim_uniq) <- NULL

    if (!isTRUE(cfg$use_cache) || !file.exists(file.path(rd, "f_all.csv")) || !file.exists(file.path(rd, "beta_all.csv"))) {
      n_obs_boot_trim_vec <- n_trim_st[idx_st]
      y_boot_trim_scaled <- unlist(lapply(obs_trim_list[idx_st], function(d) d$values_numeric), use.names = FALSE) / cfg$y_scale
      locs_boot_trim <- locs[rep(idx_st, times = n_obs_boot_trim_vec), , drop = FALSE]
      X_boot_trim <- expand_covariates_by_station(X_st[idx_st, , drop = FALSE], n_obs_boot_trim_vec)

      write_csv_formatted(y_boot_trim_scaled, file.path(rd, "y_boot_trim.csv"),        digits = 16)
      write_csv_formatted(locs_boot_trim,     file.path(rd, "locs_rip_boot_trim.csv"), digits = 16)
      write_csv_formatted(X_boot_trim,        file.path(rd, "X_rip_boot_trim.csv"),    digits = 16)
    }

    n_obs_boot_d0 <- sum(n_tot_st[idx_st])
    n_obs_boot_trim <- sum(n_trim_st[idx_st])
    pct_removed_boot <- 100 * (n_obs_boot_d0 - n_obs_boot_trim) / n_obs_boot_d0

    muni_targets <- data.frame(
      id_area   = sh_ids,
      Q1        = q1_muni,
      Q99       = q99_muni,
      adj_thr   = (cfg$exceedance_threshold - q1_muni) / (q99_muni - q1_muni),
      adj_thr45 = (cfg$supp_exceedance_threshold - q1_muni) / (q99_muni - q1_muni),
      stringsAsFactors = FALSE
    )

    rep_data <- list(
      replicate        = as.integer(b),
      idx_st           = idx_st,
      uniq_idx         = uniq_idx,
      df_obs_trim_uniq = df_obs_trim_uniq,
      df_q1_st         = data.frame(sol = q1_st,  x = locs[, 1L], y = locs[, 2L], nat_code = station_codes, stringsAsFactors = FALSE),
      df_q99_st        = data.frame(sol = q99_st, x = locs[, 1L], y = locs[, 2L], nat_code = station_codes, stringsAsFactors = FALSE),
      muni_targets     = muni_targets,
      pct_removed_boot = pct_removed_boot,
      n_obs_boot_d0    = n_obs_boot_d0,
      n_obs_boot_trim  = n_obs_boot_trim
    )
    saveRDS(rep_data, file = file.path(rd, "rep_trim_data.rds"))

    trim_rows[[b]] <- data.frame(
      replicate         = b,
      n_stations_unique = length(uniq_idx),
      pct_removed_boot  = pct_removed_boot,
      min_Q1_muni       = min(q1_muni),
      min_Q99_muni      = min_q99_m,
      min_gap_muni      = gap_muni,
      max_Q99_muni      = max(q99_muni),
      stringsAsFactors  = FALSE
    )
  }

  trim_df <- do.call(rbind, trim_rows)
  write.csv(trim_df, file = file.path(boot_dir, "boot_trimming_summary.csv"), row.names = FALSE)
  cat(sprintf(
    "[Trimming Boot] Validated & saved %d replicates (0 inversions; worst_gap_muni=%.2f, min_Q99_muni=%.2f, mean_removed=%.2f%%).\n",
    B, min(trim_df$min_gap_muni), min(trim_df$min_Q99_muni), mean(trim_df$pct_removed_boot)
  ))
  invisible(trim_df)
}
