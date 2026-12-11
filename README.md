# Three Distributional Approaches for PM10 Assessment in Northern Italy


<!-- README.md is generated from README.Rmd. Please edit that file -->

Reproducible R and C++ pipeline for daily PM10 concentration modeling
across Northern Italy (2018–2022, 266 monitoring stations, 4,380
municipalities). Implements the full estimation, 30-fold spatial block
cross-validation, and moving-block bootstrap uncertainty quantification
for **CFRK**, **MQSR** and **BSA-FRK** models.

## Repository Contents

- `run_pipeline.R` — Main orchestrator for Steps 01–06 of the three core
  models (**CFRK**, **MQSR**,**BSA-FRK**): data preparation → quantile
  trimming → model fits → spatial CV → moving-block bootstrap UQ.
- `config.R` — Centralized paths, model hyperparameters, `use_cache`
  (default `FALSE` so every run recomputes from scratch), and
  `run_steps` flags (`cpp_mode`, `cv_workers`).
- `data/`
  - `D0_raw/` — Original station geometries (`.gpkg`) and daily
    measurements (`.csv`).
  - `covariates/` — Station/grid covariates (`density`, `altitude`) and
    pre-extracted 1600 m CFRK/BSA-FRK BAU grid
    (`cfrk_grid_baus_1600m.rds`).
  - `geometries/` — FEM triangulation (`mesh_canotto_inla/`), municipal
    polygons (`sh_area_north_geocoord.RData`), evaluation grid
    (`EvalPoints_grid.rds`), and grid-to-municipality mapping
    (`df_nodesEval_areas_com.rds`).
- `cpp/` — Standalone C++ CLI targets (`mqsr_trimming`, `mqsr_fit`,
  `mqsr_cv`) using bundled header-only `cpp/third_party/fdaPDE`
  (`pm10::MQSRStation` in `cpp/src/mqsr_station.hpp`, plus station-level
  GCV lambda selection `cpp/src/mqsr_gcv.hpp` in `mqsr_fit` and
  `mqsr_cv`) and system `Eigen3`.
- `R/steps/` — Sequential pipeline steps (`01_prepare_D0.R` through
  `06_bootstrap_uq.R`).
- `R/models/` — Core model implementations (`mqsr/`, `cfrk/`,
  `bsa_frk/`).
- `R/utils/` — Shared helpers (I/O, covariates, WSL/Linux runner, QP
  density reconstruction & exceedance probability, plots, CV
  splits/trimming/metrics, bootstrap splits & MBD UQ).

## Requirements

- **R** (`>= 4.3`) with packages: `fdaPDE`, `sf`, `sp`, `FRK`,
  `compositions`, `terra`, `exactextractr`, `akima`, `fields`,
  `robCompositions`, `fda`, `fdaACF`, `quadprog`, `spatialsample`,
  `ecostats`, `scoringRules`, `roahd`, `fdaPOIFD`, `data.table`,
  `dplyr`, `ggplot2`, `patchwork`, `viridis`, `colorspace`, `gridExtra`,
  `scales`, `coin`
- **C++ toolchain** (`g++`, `cmake`, `libeigen3-dev` \>= 3.4, OpenMP) on
  Linux/macOS or Windows + WSL (`wsl` available on `PATH`).
- **(Optional)**: The `quarto` publishing system and the `sessioninfo` R
  package are required to update the README file.

## Running the Pipeline from Scratch

1.  **(Optional) Build the C++ executables manually** (on Linux or
    inside WSL; when `cpp_mode = "auto"` in `config.R`, `run_pipeline.R`
    builds them automatically on demand):

    ``` bash
    cd cpp && bash build.sh
    ```

2.  **Run the complete pipeline (Steps 01–06)** from the repository
    root:

    ``` bash
    Rscript run_pipeline.R
    ```

    - By default, `use_cache = FALSE` and all flags under `run_steps` in
      `config.R` are `TRUE`, regenerating `data/D1_trimmed/`, all
      numerical `.rds`/`.csv` outputs under `outputs/`, and all model
      figures/tables under `outputs/paper_figures/` for **CFRK**,
      **MQSR** and **BSA-FRK**. Set `use_cache = TRUE` in `config.R`
      only when resuming an interrupted run from existing intermediate
      artifacts (CFRK BAUs, CV trimming, and bootstrap replicates).
    - Notice that `prepare_cfrk_baus_and_basis()` also respects
      `use_cache`: when `use_cache = FALSE`, it rebuilds the 1600 m BAU
      grid if the external EU-DEM raster (`cfg$paths$cfrk_eudem_tif`) is
      present, or falls back with a message to the committed pre-built
      `data/covariates/cfrk_grid_baus_1600m.rds` on standalone clones.
    - Adjust `cv_workers` in `config.R` to match available CPU/RAM
      (default `15L`; `run_bsa_frk_boot.R` caps workers at `6` by
      default for memory safety).
    - Set `cpp_mode = "manual"` if running compiled C++ binaries outside
      `run_pipeline.R`.

## Session info

``` r
sessioninfo::session_info(pkgs = "loaded")
```

    ─ Session info ───────────────────────────────────────────────────────────────
     setting  value
     version  R version 4.5.1 (2025-06-13)
     os       Ubuntu 24.04.5 LTS
     system   x86_64, linux-gnu
     ui       X11
     language (EN)
     collate  en_GB.UTF-8
     ctype    en_GB.UTF-8
     tz       Europe/Rome
     date     2026-12-11
     pandoc   3.10 @ /home/andre/.positron-server/bin/65d5626c70a2be9fa59a10ec373868a232bacaaf/quarto/bin/tools/x86_64/ (via rmarkdown)
     quarto   1.11.9 @ /home/andre/.positron-server/bin/65d5626c70a2be9fa59a10ec373868a232bacaaf/quarto/bin/quarto

    ─ Packages ───────────────────────────────────────────────────────────────────
     package         * version    date (UTC) lib source
     abind             1.4-8      2024-09-12 [1] CRAN (R 4.5.1)
     akima             0.6-3.6    2025-06-02 [1] CRAN (R 4.5.1)
     backports         1.5.0      2024-05-23 [1] CRAN (R 4.5.1)
     base64enc         0.1-3      2015-07-28 [1] CRAN (R 4.5.1)
     bayesm            3.1-7      2025-11-11 [1] CRAN (R 4.5.1)
     betareg           3.2-6      2026-08-26 [1] CRAN (R 4.5.1)
     bitops            1.0-9      2024-10-03 [1] CRAN (R 4.5.1)
     boot              1.3-31     2024-08-28 [2] CRAN (R 4.5.1)
     broom             1.0.10     2025-09-13 [1] CRAN (R 4.5.1)
     car               3.1-5      2026-02-03 [1] CRAN (R 4.5.1)
     carData           3.0-6      2026-01-30 [1] CRAN (R 4.5.1)
     checkmate         2.3.4      2026-02-03 [1] CRAN (R 4.5.1)
     class             7.3-23     2025-01-01 [2] CRAN (R 4.5.1)
     classInt          0.4-11     2025-01-08 [1] CRAN (R 4.5.1)
     cli               3.6.6      2026-04-09 [1] CRAN (R 4.5.1)
     cluster           2.1.8.1    2025-03-12 [2] CRAN (R 4.5.1)
     codetools         0.2-20     2024-03-31 [2] CRAN (R 4.5.1)
     coin              1.4-6      2026-09-30 [1] CRAN (R 4.5.1)
     colorspace        2.1-4      2026-10-08 [1] CRAN (R 4.5.1)
     compositions      2.0-9      2025-08-21 [1] CRAN (R 4.5.1)
     cvTools           0.3.3      2024-03-13 [1] CRAN (R 4.5.1)
     data.table        1.18.6.1   2026-08-24 [1] CRAN (R 4.5.1)
     DBI               1.3.0      2026-02-25 [1] CRAN (R 4.5.1)
     DEoptimR          1.1-4      2025-07-27 [1] CRAN (R 4.5.1)
     deSolve           1.40       2023-11-27 [1] CRAN (R 4.5.1)
     digest            0.6.37     2024-08-19 [1] CRAN (R 4.5.1)
     doParallel        1.0.17     2022-02-07 [1] CRAN (R 4.5.1)
     dotCall64         1.2        2024-10-04 [1] CRAN (R 4.5.1)
     dplyr             1.2.1      2026-04-03 [1] CRAN (R 4.5.1)
     e1071             1.7-16     2024-09-16 [1] CRAN (R 4.5.1)
     ecoCopula         1.0.6      2025-12-04 [1] CRAN (R 4.5.1)
     ecostats          1.2.2      2025-06-06 [1] CRAN (R 4.5.1)
     evaluate          1.0.5      2025-08-27 [1] CRAN (R 4.5.1)
     exactextractr     0.10.1     2025-12-01 [1] CRAN (R 4.5.1)
     farver            2.1.2      2024-05-13 [1] CRAN (R 4.5.1)
     fastmap           1.2.0      2024-05-15 [1] CRAN (R 4.5.1)
     fda               6.3.0      2025-05-21 [1] CRAN (R 4.5.1)
     fdaACF            1.0.0      2020-10-20 [1] CRAN (R 4.5.1)
     fdaPDE            1.1-24     2026-06-04 [1] CRAN (R 4.5.1)
     fdaPOIFD          2.0.1      2025-09-02 [1] CRAN (R 4.5.1)
     fds               1.8        2018-10-31 [1] CRAN (R 4.5.1)
     fields            18.0       2026-10-13 [1] CRAN (R 4.5.1)
     flexmix           2.3-21     2026-08-25 [1] CRAN (R 4.5.1)
     fmesher           0.5.0      2025-07-07 [1] CRAN (R 4.5.1)
     foreach           1.5.2      2022-02-02 [1] CRAN (R 4.5.1)
     foreign           0.8-90     2025-03-31 [2] CRAN (R 4.5.1)
     Formula           1.2-6      2026-08-03 [1] CRAN (R 4.5.1)
     FRK               2.3.3      2026-12-01 [1] CRAN (R 4.5.1)
     furrr             0.4.0      2026-03-31 [1] CRAN (R 4.5.1)
     future            1.70.0     2026-03-14 [1] CRAN (R 4.5.1)
     generics          0.1.4      2025-05-09 [1] CRAN (R 4.5.1)
     ggplot2           4.0.5      2026-12-03 [1] CRAN (R 4.5.1)
     ggpubr            1.0.0      2026-07-06 [1] CRAN (R 4.5.1)
     ggsignif          0.6.4      2022-10-13 [1] CRAN (R 4.5.1)
     glm2              1.2.1      2018-08-11 [1] CRAN (R 4.5.1)
     globals           0.19.1     2026-03-13 [1] CRAN (R 4.5.1)
     glue              1.8.1      2026-04-17 [1] CRAN (R 4.5.1)
     gridExtra         2.3.1      2026-06-25 [1] CRAN (R 4.5.1)
     gtable            0.3.6      2024-10-25 [1] CRAN (R 4.5.1)
     hdrcde            3.4        2021-01-18 [1] CRAN (R 4.5.1)
     Hmisc             5.3-1      2026-11-15 [1] CRAN (R 4.5.1)
     htmlTable         2.5.0      2026-04-22 [1] CRAN (R 4.5.1)
     htmltools         0.5.9      2025-12-04 [1] CRAN (R 4.5.1)
     htmlwidgets       1.6.4      2023-12-06 [1] CRAN (R 4.5.1)
     igraph            2.2.2      2026-02-12 [1] CRAN (R 4.5.1)
     intervals         0.15.5     2024-08-23 [1] CRAN (R 4.5.1)
     iterators         1.0.14     2022-02-05 [1] CRAN (R 4.5.1)
     jsonlite          2.0.0      2025-03-27 [1] CRAN (R 4.5.1)
     KernSmooth        2.23-26    2025-01-01 [2] CRAN (R 4.5.1)
     knitr             1.50       2025-03-16 [1] CRAN (R 4.5.1)
     ks                1.15.1     2025-05-04 [1] CRAN (R 4.5.1)
     laeken            0.5.3      2024-01-25 [1] CRAN (R 4.5.1)
     lattice           0.22-7     2025-04-02 [2] CRAN (R 4.5.1)
     libcoin           1.0-13     2026-06-04 [1] CRAN (R 4.5.1)
     lifecycle         1.0.5      2026-01-08 [1] CRAN (R 4.5.1)
     listenv           0.10.0     2025-11-02 [1] CRAN (R 4.5.1)
     lmtest            0.9-40     2022-03-21 [1] CRAN (R 4.5.1)
     magrittr          2.0.3      2022-03-30 [1] CRAN (R 4.5.1)
     maps              3.4.3      2025-05-26 [1] CRAN (R 4.5.1)
     MASS              7.3-65     2025-02-28 [2] CRAN (R 4.5.1)
     Matrix            1.7-3      2025-03-11 [2] CRAN (R 4.5.1)
     matrixStats       1.5.0      2025-01-07 [1] CRAN (R 4.5.1)
     mclust            6.1.2      2025-10-31 [1] CRAN (R 4.5.1)
     mgcv              1.9-3      2025-04-04 [2] CRAN (R 4.5.1)
     misc3d            0.9-1      2021-10-07 [1] CRAN (R 4.5.1)
     modeltools        0.2-25     2026-09-30 [1] CRAN (R 4.5.1)
     multcomp          1.4-29     2025-10-20 [1] CRAN (R 4.5.1)
     mvabund           4.2.8      2025-12-16 [1] CRAN (R 4.5.1)
     mvtnorm           1.3-3      2025-01-10 [1] CRAN (R 4.5.1)
     NADA              1.6-1.2    2025-08-29 [1] CRAN (R 4.5.1)
     nlme              3.1-168    2025-03-31 [2] CRAN (R 4.5.1)
     nnet              7.3-20     2025-01-01 [2] CRAN (R 4.5.1)
     numDeriv          2016.8-1.1 2019-06-06 [1] CRAN (R 4.5.1)
     ordinal           2026.7-26  2026-07-27 [1] CRAN (R 4.5.1)
     otel              0.2.0      2025-08-29 [1] CRAN (R 4.5.1)
     parallelly        1.45.1     2025-07-24 [1] CRAN (R 4.5.1)
     patchwork         1.3.2      2025-08-25 [1] CRAN (R 4.5.1)
     pcaPP             2.0-5      2024-08-19 [1] CRAN (R 4.5.1)
     perry             0.3.1      2021-11-03 [1] CRAN (R 4.5.1)
     pillar            1.11.0     2025-07-04 [1] CRAN (R 4.5.1)
     pkgconfig         2.0.3      2019-09-22 [1] CRAN (R 4.5.1)
     plot3D            1.4.2      2025-07-25 [1] CRAN (R 4.5.1)
     pls               2.9-0      2026-02-21 [1] CRAN (R 4.5.1)
     plyr              1.8.9      2023-10-02 [1] CRAN (R 4.5.1)
     pracma            2.4.6      2025-10-22 [1] CRAN (R 4.5.1)
     proxy             0.4-27     2022-06-09 [1] CRAN (R 4.5.1)
     purrr             1.2.2      2026-04-10 [1] CRAN (R 4.5.1)
     quadprog          1.5-8      2019-11-20 [1] CRAN (R 4.5.1)
     R6                2.6.1      2025-02-15 [1] CRAN (R 4.5.1)
     rainbow           3.8        2024-01-23 [1] CRAN (R 4.5.1)
     ranger            0.18.0     2026-01-16 [1] CRAN (R 4.5.1)
     raster            3.6-32     2025-03-28 [1] CRAN (R 4.5.1)
     RColorBrewer      1.1-3      2022-04-03 [1] CRAN (R 4.5.1)
     Rcpp              1.1.2      2026-07-05 [1] CRAN (R 4.5.1)
     RCurl             1.98-1.17  2025-03-22 [1] CRAN (R 4.5.1)
     reshape2          1.4.5      2025-11-12 [1] CRAN (R 4.5.1)
     rgl               1.3.24     2025-06-25 [1] CRAN (R 4.5.1)
     rlang             1.3.0      2026-07-05 [1] CRAN (R 4.5.1)
     rmarkdown         2.29       2024-11-04 [1] CRAN (R 4.5.1)
     roahd             1.4.3      2021-11-04 [1] CRAN (R 4.5.1)
     robCompositions   2.7.0      2026-10-31 [1] CRAN (R 4.5.1)
     robustbase        0.99-6     2025-09-04 [1] CRAN (R 4.5.1)
     robustHD          0.8.4      2026-01-20 [1] CRAN (R 4.5.1)
     rpart             4.1.24     2025-01-07 [2] CRAN (R 4.5.1)
     rrcov             1.7-7      2025-04-21 [1] CRAN (R 4.5.1)
     rsample           1.3.2      2026-01-30 [1] CRAN (R 4.5.1)
     rstatix           1.1.0      2026-07-23 [1] CRAN (R 4.5.1)
     rstudioapi        0.17.1     2024-10-22 [1] CRAN (R 4.5.1)
     S7                0.2.0      2024-11-07 [1] CRAN (R 4.5.1)
     sandwich          3.1-1      2024-09-15 [1] CRAN (R 4.5.1)
     scales            1.4.0      2025-04-24 [1] CRAN (R 4.5.1)
     scoringRules      1.1.3      2024-09-18 [1] CRAN (R 4.5.1)
     sessioninfo       1.2.4      2026-06-04 [1] CRAN (R 4.5.1)
     sf                1.1-4      2026-12-03 [1] CRAN (R 4.5.1)
     sp                2.2-4      2026-10-11 [1] CRAN (R 4.5.1)
     spacetime         1.3-3      2025-02-13 [1] CRAN (R 4.5.1)
     spam              2.11-1     2025-01-20 [1] CRAN (R 4.5.1)
     sparseinv         0.1.4      2026-07-20 [1] CRAN (R 4.5.1)
     sparsepca         1.0.0      2026-11-06 [1] CRAN (R 4.5.1)
     spatialsample     0.6.1      2025-12-02 [1] CRAN (R 4.5.1)
     statmod           1.5.2      2026-05-17 [1] CRAN (R 4.5.1)
     stringi           1.8.7      2025-03-27 [1] CRAN (R 4.5.1)
     stringr           1.5.2      2025-09-08 [1] CRAN (R 4.5.1)
     survival          3.8-3      2024-12-17 [2] CRAN (R 4.5.1)
     tensorA           0.36.2.1   2023-12-13 [1] CRAN (R 4.5.1)
     terra             1.9-60     2026-11-20 [1] CRAN (R 4.5.1)
     TH.data           1.1-4      2025-09-02 [1] CRAN (R 4.5.1)
     tibble            3.3.0      2025-06-08 [1] CRAN (R 4.5.1)
     tidyr             1.3.2      2025-12-19 [1] CRAN (R 4.5.1)
     tidyselect        1.2.1      2024-03-11 [1] CRAN (R 4.5.1)
     TMB               1.9.18     2025-10-13 [1] CRAN (R 4.5.1)
     truncnorm         1.0-9      2023-03-20 [1] CRAN (R 4.5.1)
     tweedie           3.2.2      2026-11-14 [1] CRAN (R 4.5.1)
     ucminf            1.2.3      2026-04-02 [1] CRAN (R 4.5.1)
     units             1.0-1      2026-03-11 [1] CRAN (R 4.5.1)
     vcd               1.4-14     2026-07-29 [1] CRAN (R 4.5.1)
     vctrs             0.7.3      2026-04-11 [1] CRAN (R 4.5.1)
     VIM               7.3.1      2026-09-11 [1] CRAN (R 4.5.1)
     viridis           0.6.5      2024-01-29 [1] CRAN (R 4.5.1)
     viridisLite       0.4.2      2023-05-02 [1] CRAN (R 4.5.1)
     xfun              0.53       2025-08-19 [1] CRAN (R 4.5.1)
     xgboost           3.2.1.1    2026-03-18 [1] CRAN (R 4.5.1)
     xts               0.14.1     2024-10-15 [1] CRAN (R 4.5.1)
     yaml              2.3.10     2024-07-26 [1] CRAN (R 4.5.1)
     zCompositions     1.6.2      2026-06-23 [1] CRAN (R 4.5.1)
     zoo               1.8-14     2025-04-10 [1] CRAN (R 4.5.1)

     [1] /home/andre/R/x86_64-pc-linux-gnu-library/4.5
     [2] /opt/R/4.5.1/lib/R/library

    ──────────────────────────────────────────────────────────────────────────────
