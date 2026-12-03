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
  for (nm in names(cfg$showcase_municipalities)) {
    spec <- cfg$showcase_municipalities[[nm]]
    id_str <- as.character(spec$id)
    if (!(id_str %in% sh_ids)) {
      stop("Showcase municipality '", nm, "' id_area=", id_str, " not found in sh_area_north_geocoord.")
    }
    showcase_map[[nm]] <- list(id_area = id_str, color = spec$color)
  }
  showcase_map
}

generate_mb_boot_splits <- function(cfg, out_boot_dir = cfg$paths$outputs_boot_mb) {
  ensure_dir(out_boot_dir)
  bp <- cfg$boot_params

  cat(sprintf("=== Step 06 [Bootstrap]: Generating %d moving-block bootstrap replicates ===\n", bp$B))
  d1_meta <- readRDS(file.path(cfg$paths$d1_trimmed, "D1_metadata.rds"))
  df_centraline <- d1_meta$df_centraline
  n_obs_rip <- d1_meta$n_obs_rip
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
  station_to_obs <- split(seq_len(sum(n_obs_rip)), rep(seq_along(n_obs_rip), times = n_obs_rip))

  boot_indices_glob <- vector("list", bp$B)
  n_obs_rip_boot <- vector("list", bp$B)
  for (b in seq_len(bp$B)) {
    idx_stations <- boot_indices_loc[[b]]
    boot_indices_glob[[b]] <- unlist(station_to_obs[idx_stations], use.names = FALSE)
    n_obs_rip_boot[[b]] <- as.integer(n_obs_rip[idx_stations])
  }

  saveRDS(boot_indices_loc,  file = file.path(out_boot_dir, "boot_idxs_loc.rds"))
  saveRDS(boot_indices_glob, file = file.path(out_boot_dir, "boot_idxs_glob.rds"))
  saveRDS(n_obs_rip_boot,    file = file.path(out_boot_dir, "n_obs_rip_boot.rds"))

  write.table(list_to_padded_matrix(boot_indices_loc, fill_value = -1L),
              file = file.path(out_boot_dir, "boot_idxs_loc.csv"),
              row.names = FALSE, col.names = FALSE, sep = ",")
  write.table(list_to_padded_matrix(boot_indices_glob, fill_value = -1L),
              file = file.path(out_boot_dir, "boot_idxs_glob.csv"),
              row.names = FALSE, col.names = FALSE, sep = ",")
  write.table(list_to_padded_matrix(n_obs_rip_boot, fill_value = -1L),
              file = file.path(out_boot_dir, "n_obs_rip_boot.csv"),
              row.names = FALSE, col.names = FALSE, sep = ",")

  cat(sprintf("Generated %d moving-block bootstrap replicates (avg stations=%.1f / %d).\n",
              bp$B, mean(vapply(boot_indices_loc, length, integer(1))), nrow(coords_geo)))
  invisible(list(
    boot_indices_loc = boot_indices_loc,
    boot_indices_glob = boot_indices_glob,
    n_obs_rip_boot = n_obs_rip_boot
  ))
}
