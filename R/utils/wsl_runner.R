to_wsl_path <- function(path_str) {
  norm <- normalizePath(path_str, winslash = "/", mustWork = FALSE)
  if (.Platform$OS.type == "windows" && grepl("^[A-Za-z]:/", norm)) {
    drive <- tolower(substr(norm, 1, 1))
    rest <- substring(norm, 3)
    return(paste0("/mnt/", drive, rest))
  }
  norm
}

is_windows <- function() {
  identical(.Platform$OS.type, "windows")
}

run_shell_command <- function(cmd) {
  tmp_sh <- tempfile(pattern = "mqsr_cmd_", fileext = ".sh")
  on.exit(if (file.exists(tmp_sh)) unlink(tmp_sh), add = TRUE)
  script_txt <- paste0("#!/usr/bin/env bash\nset -euo pipefail\n", cmd, "\n")
  con <- file(tmp_sh, open = "wb")
  writeBin(charToRaw(script_txt), con)
  close(con)

  if (is_windows()) {
    res <- system2("wsl", args = c("--", "bash", shQuote(to_wsl_path(tmp_sh), type = "cmd")))
  } else {
    res <- system2("bash", args = shQuote(tmp_sh, type = "sh"))
  }
  if (!identical(res, 0L)) {
    stop("Command failed with exit code ", res, ": ", cmd)
  }
  invisible(res)
}

ensure_cpp_binaries <- function(cfg, binary_name) {
  cpp_dir <- cfg$paths$cpp_dir
  bin_path <- file.path(cpp_dir, "build", binary_name)
  src_files <- c(
    file.path(cpp_dir, "CMakeLists.txt"),
    file.path(cpp_dir, "src", "io_utils.hpp"),
    file.path(cpp_dir, "src", paste0(binary_name, ".cpp")),
    file.path(cpp_dir, "src", "mqsr_station.hpp")
  )
  if (binary_name %in% c("mqsr_fit", "mqsr_cv")) {
    src_files <- c(src_files, file.path(cpp_dir, "src", "mqsr_gcv.hpp"))
  }

  needs_build <- !file.exists(bin_path)
  if (!needs_build) {
    bin_mtime <- file.info(bin_path)$mtime
    src_mtimes <- file.info(src_files)$mtime
    if (any(is.na(src_mtimes)) || any(src_mtimes > bin_mtime)) {
      needs_build <- TRUE
    }
  }

  if (needs_build) {
    cat("[C++] Building target", binary_name, "...\n")
    wsl_cpp_dir <- to_wsl_path(cpp_dir)
    cmd <- sprintf(
      "cd '%s' && mkdir -p build && cd build && cmake -Wno-dev .. && make -j$(nproc) %s",
      wsl_cpp_dir, binary_name
    )
    run_shell_command(cmd)
  }

  if (!file.exists(bin_path)) {
    stop("Expected compiled C++ binary not found: ", bin_path)
  }
  invisible(bin_path)
}

print_log_tail <- function(log_file, n_lines = 30L) {
  if (!file.exists(log_file)) return(invisible(NULL))
  lines <- tryCatch(readLines(log_file, warn = FALSE), error = function(e) character(0))
  if (length(lines) > 0L) {
    cat("--- Last lines of", log_file, "---\n")
    cat(paste(tail(lines, n_lines), collapse = "\n"), "\n")
  }
  invisible(NULL)
}

run_cpp_target <- function(cfg, binary_name, args_named, expected_outputs) {
  bin_path <- file.path(cfg$paths$cpp_dir, "build", binary_name)
  wsl_bin <- to_wsl_path(bin_path)
  path_keys <- c("mesh-dir", "y", "locs", "X", "out-dir", "lambdas-file", "boot-idxs")
  arg_flags <- vapply(names(args_named), function(k) {
    val <- as.character(args_named[[k]])
    if (k %in% path_keys && nzchar(val)) {
      val <- to_wsl_path(val)
    }
    sprintf("--%s '%s'", k, val)
  }, character(1))
  exec_cmd <- paste(c(sprintf("'%s'", wsl_bin), arg_flags), collapse = " ")

  if (identical(cfg$cpp_mode, "manual")) {
    if (all(file.exists(expected_outputs))) {
      cat("[C++] Manual mode: outputs already present for", binary_name, "\n")
      return(invisible(TRUE))
    }
    wsl_cpp_dir <- to_wsl_path(cfg$paths$cpp_dir)
    stop(
      "cpp_mode = 'manual' and C++ outputs are missing for '", binary_name, "'.\n",
      "Run in WSL:\n  cd '", wsl_cpp_dir, "' && bash build.sh && ", exec_cmd
    )
  }

  ensure_cpp_binaries(cfg, binary_name)
  ensure_dir(cfg$paths$logs)
  log_file <- file.path(cfg$paths$logs, paste0(binary_name, ".log"))
  if (file.exists(log_file)) unlink(log_file)

  cat("[C++] Running", binary_name, "(live log:", log_file, ") ...\n")
  exec_cmd_logged <- sprintf("%s > '%s' 2>&1", exec_cmd, to_wsl_path(log_file))

  tryCatch({
    run_shell_command(exec_cmd_logged)
  }, error = function(e) {
    print_log_tail(log_file, 30L)
    stop(conditionMessage(e), call. = FALSE)
  })

  missing <- expected_outputs[!file.exists(expected_outputs)]
  if (length(missing) > 0L) {
    print_log_tail(log_file, 30L)
    stop("C++ target '", binary_name, "' finished, but expected outputs are missing: ",
         paste(missing, collapse = ", "))
  }

  if (file.exists(log_file)) {
    lines <- readLines(log_file, warn = FALSE)
    chk <- grep("^\\[gcv-check\\]", lines, value = TRUE)
    if (length(chk) > 0L) cat(paste(chk, collapse = "\n"), "\n")
    unlink(log_file)
  }
  invisible(TRUE)
}

run_cpp_parallel_jobs <- function(cfg,
                                  binary_name,
                                  jobs_list,
                                  n_workers = cfg$cv_workers,
                                  log_prefix = binary_name,
                                  skip_existing = FALSE) {
  n_total <- length(jobs_list)
  if (n_total == 0L) {
    return(invisible(TRUE))
  }

  pending_jobs <- if (isTRUE(skip_existing)) {
    keep <- vapply(jobs_list, function(job) {
      eo <- job$expected_outputs
      is.null(eo) || length(eo) == 0L || !all(file.exists(eo))
    }, logical(1))
    jobs_list[keep]
  } else {
    jobs_list
  }

  if (length(pending_jobs) == 0L) {
    cat(sprintf("[C++] All %d %s jobs already have expected outputs; skipping.\n", n_total, binary_name))
    return(invisible(TRUE))
  }

  if (identical(cfg$cpp_mode, "manual")) {
    stop("cpp_mode = 'manual' and ", length(pending_jobs), " C++ jobs are missing outputs for '", binary_name, "'.")
  }

  ensure_cpp_binaries(cfg, binary_name)
  ensure_dir(cfg$paths$logs)

  for (job in pending_jobs) {
    if (!is.null(job$args_named[["out-dir"]])) {
      ensure_dir(job$args_named[["out-dir"]])
    }
  }

  bin_path <- file.path(cfg$paths$cpp_dir, "build", binary_name)
  wsl_bin <- to_wsl_path(bin_path)
  wsl_log_dir <- to_wsl_path(cfg$paths$logs)

  jobs_tsv <- file.path(cfg$paths$logs, paste0(log_prefix, "_jobs.tsv"))
  runner_sh <- file.path(cfg$paths$logs, paste0(log_prefix, "_runner.sh"))
  progress_log <- file.path(cfg$paths$logs, paste0(log_prefix, "_progress.log"))

  stale_logs <- list.files(
    cfg$paths$logs,
    pattern = paste0("^", log_prefix, "_.*\\.(log|tsv|sh)$"),
    full.names = TRUE
  )
  if (length(stale_logs) > 0L) unlink(stale_logs)

  tsv_lines <- vapply(pending_jobs, function(job) {
    a <- job$args_named
    boot_idxs_val <- if ("boot-idxs" %in% names(a) && nzchar(a[["boot-idxs"]])) to_wsl_path(a[["boot-idxs"]]) else "__NONE__"
    rep_val       <- if (!is.null(job$replicate)) as.character(job$replicate) else "__NONE__"
    grid_val      <- if ("log10-lambda-grid" %in% names(a) && nzchar(a[["log10-lambda-grid"]])) as.character(a[["log10-lambda-grid"]]) else "__NONE__"
    eps_val       <- if ("gcv-eps-power" %in% names(a) && nzchar(a[["gcv-eps-power"]])) as.character(a[["gcv-eps-power"]]) else "__NONE__"
    write_fn_val  <- if ("write-fn" %in% names(a) && nzchar(a[["write-fn"]])) as.character(a[["write-fn"]]) else "__NONE__"
    paste(
      job$tag,
      to_wsl_path(a[["mesh-dir"]]),
      to_wsl_path(a[["y"]]),
      to_wsl_path(a[["locs"]]),
      to_wsl_path(a[["X"]]),
      to_wsl_path(a[["out-dir"]]),
      boot_idxs_val,
      rep_val,
      grid_val,
      eps_val,
      write_fn_val,
      sep = "\t"
    )
  }, character(1))

  con_tsv <- file(jobs_tsv, open = "wb")
  writeBin(charToRaw(paste0(paste(tsv_lines, collapse = "\n"), "\n")), con_tsv)
  close(con_tsv)

  wsl_jobs_tsv <- to_wsl_path(jobs_tsv)
  runner_lines <- c(
    "#!/usr/bin/env bash",
    "set -u",
    "IDX=\"$1\"",
    sprintf("LINE=\"$(sed -n \"${IDX}p\" '%s')\"", wsl_jobs_tsv),
    "IFS=$'\\t' read -r TAG MESH_DIR Y_PATH LOCS_PATH X_PATH OUT_DIR BOOT_IDXS REPLICATE GRID_STR EPS_POW WRITE_FN <<< \"$LINE\"",
    sprintf("LOG_FILE='%s/%s_'\"${TAG}\"'.log'", wsl_log_dir, log_prefix),
    sprintf("PROGRESS_LOG='%s/%s_progress.log'", wsl_log_dir, log_prefix),
    "printf '[START] %s %s\\n' \"$TAG\" \"$(date '+%Y-%m-%d %H:%M:%S')\" >> \"$PROGRESS_LOG\"",
    "EXTRA_ARGS=()",
    "if [ \"$BOOT_IDXS\" != \"__NONE__\" ]; then EXTRA_ARGS+=(--boot-idxs \"$BOOT_IDXS\" --replicate \"$REPLICATE\"); fi",
    "if [ \"$GRID_STR\" != \"__NONE__\" ]; then EXTRA_ARGS+=(--log10-lambda-grid \"$GRID_STR\"); fi",
    "if [ \"$EPS_POW\" != \"__NONE__\" ]; then EXTRA_ARGS+=(--gcv-eps-power \"$EPS_POW\"); fi",
    "if [ \"$WRITE_FN\" != \"__NONE__\" ]; then EXTRA_ARGS+=(--write-fn \"$WRITE_FN\"); fi",
    sprintf("'%s' --mesh-dir \"$MESH_DIR\" --y \"$Y_PATH\" --locs \"$LOCS_PATH\" --X \"$X_PATH\" --out-dir \"$OUT_DIR\" \"${EXTRA_ARGS[@]}\" > \"$LOG_FILE\" 2>&1", wsl_bin),
    "RC=$?",
    "if [ \"$RC\" -eq 0 ]; then",
    "  printf '[DONE]  %s %s\\n' \"$TAG\" \"$(date '+%Y-%m-%d %H:%M:%S')\" >> \"$PROGRESS_LOG\"",
    "else",
    "  printf '[FAIL]  %s (rc=%d) %s\\n' \"$TAG\" \"$RC\" \"$(date '+%Y-%m-%d %H:%M:%S')\" >> \"$PROGRESS_LOG\"",
    "fi",
    "exit \"$RC\""
  )

  con_sh <- file(runner_sh, open = "wb")
  writeBin(charToRaw(paste0(paste(runner_lines, collapse = "\n"), "\n")), con_sh)
  close(con_sh)

  n_pending <- length(pending_jobs)
  eff_workers <- min(as.integer(n_workers), n_pending)
  cat(sprintf(
    "[C++] Running %d/%d %s jobs on %d parallel workers (live logs in %s)...\n",
    n_pending, n_total, binary_name, eff_workers, cfg$paths$logs
  ))

  wsl_runner_sh <- to_wsl_path(runner_sh)
  parallel_cmd <- sprintf("seq 1 %d | xargs -P %d -n 1 bash '%s'", n_pending, eff_workers, wsl_runner_sh)

  tryCatch({
    run_shell_command(parallel_cmd)
  }, error = function(e) {
    print_log_tail(progress_log, 30L)
    stop(conditionMessage(e), call. = FALSE)
  })

  missing_outputs <- unlist(lapply(pending_jobs, function(job) {
    job$expected_outputs[!file.exists(job$expected_outputs)]
  }), use.names = FALSE)

  if (length(missing_outputs) > 0L) {
    print_log_tail(progress_log, 30L)
    stop("Parallel C++ jobs finished, but expected outputs are missing: ",
         paste(missing_outputs, collapse = ", "))
  }

  cleanup_files <- list.files(
    cfg$paths$logs,
    pattern = paste0("^", log_prefix, "_.*\\.(log|tsv|sh)$"),
    full.names = TRUE
  )
  if (length(cleanup_files) > 0L) unlink(cleanup_files)

  cat(sprintf("[C++] Completed all %d %s jobs cleanly; temporary logs removed.\n", n_pending, binary_name))
  invisible(TRUE)
}