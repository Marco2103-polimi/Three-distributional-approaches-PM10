# Three Distributional Approaches for PM10 Assessment in Northern Italy

Reproducible R and C++ pipeline for daily PM10 concentration modeling across Northern Italy (2018–2022, 266 monitoring stations, 4,380 municipalities). Implements the full estimation, leakage-free 30-fold spatial block cross-validation (with nested per-fold quantile trimming on `D0`), and nested-trimming moving-block bootstrap uncertainty quantification (`B = 100`, `block_L = 0.05`, per-replicate quantile trimming on `D0`) for **MQSR**, **CFRK**, and **BSA-FRK**.

## Repository Contents

- `run_pipeline.R` — Main orchestrator for Steps 01–06 of the three core models (**MQSR**, **CFRK**, **BSA-FRK**): data preparation → full-domain quantile trimming → full model fits & figures → nested-trimming spatial CV → moving-block bootstrap UQ & figures.
- `config.R` — Centralized paths, model hyperparameters (including unified MQSR QP density reconstruction parameters `density_params`/`cv_params`: 50 adaptive Gaussian bases on municipal `[Q1, Q99]`, `scale_sd_denom = 12`, `lambda_reg = 5.0`, `normalize_pdf = TRUE`), `use_cache` (default `FALSE` so every run recomputes from scratch), and `run_steps` flags (`cpp_mode`, `cv_workers`).
- `data/`
  - `D0_raw/` — Original station geometries (`.gpkg`) and daily measurements (`.csv`).
  - `covariates/` — Station/grid covariates (`density`, `altitude`) and pre-extracted 1600 m CFRK/BSA-FRK BAU grid (`cfrk_grid_baus_1600m.rds`).
  - `geometries/` — FEM triangulation (`mesh_canotto_inla/`), municipal polygons (`sh_area_north_geocoord.RData`), evaluation grid (`EvalPoints_grid.rds`), and grid-to-municipality mapping (`df_nodesEval_areas_com.rds`).
- `cpp/` — Standalone C++ CLI targets (`mqsr_trimming`, `mqsr_fit`, `mqsr_cv`) using bundled header-only `cpp/third_party/fdaPDE` (`pm10::MQSRStation` in `cpp/src/mqsr_station.hpp`) and system `Eigen3`.
- `R/steps/` — Sequential pipeline steps (`01_prepare_D0.R` through `06_bootstrap_uq.R`).
- `R/models/` — Core model implementations (`mqsr/`, `cfrk/`, `bsa_frk/`).
- `R/utils/` — Shared helpers (I/O, covariates, WSL/Linux runner, QP density reconstruction & exceedance probability, paper plots, CV splits/trimming/metrics, bootstrap splits & MBD UQ).

> **Note:** Generated intermediate files, compiled C++ binaries (`cpp/build/`), trimmed data (`data/D1_trimmed/`), and output estimates/figures (`outputs/`) are excluded via `.gitignore` and regenerated automatically when running the pipeline.

## Requirements

- **R** (`>= 4.3`) with packages: `fdaPDE`, `sf`, `sp`, `FRK`, `compositions`, `terra`, `exactextractr`, `akima`, `fields`, `robCompositions`, `fda`, `fdaACF`, `quadprog`, `spatialsample`, `ecostats`, `scoringRules`, `roahd`, `fdaPOIFD`, `data.table`, `dplyr`, `ggplot2`, `patchwork`, `viridis`, `colorspace`, `gridExtra`, `scales`, `coin`
- **C++ toolchain** (`g++`, `cmake`, `libeigen3-dev` >= 3.4, OpenMP) on Linux/macOS or Windows + WSL (`wsl` available on `PATH`).

## Running the Pipeline from Scratch

1. **(Optional) Build the C++ executables manually** (on Linux or inside WSL; when `cpp_mode = "auto"` in `config.R`, `run_pipeline.R` builds them automatically on demand):
   ```bash
   cd cpp && bash build.sh
   ```
2. **Run the complete pipeline (Steps 01–06)** from the repository root:
   ```bash
   Rscript run_pipeline.R
   ```
   - By default, `use_cache = FALSE` and all flags under `run_steps` in `config.R` are `TRUE`, regenerating `data/D1_trimmed/`, all numerical `.rds`/`.csv` outputs under `outputs/`, and all model figures/tables under `outputs/paper_figures/` for **MQSR**, **CFRK**, and **BSA-FRK**. Set `use_cache = TRUE` in `config.R` only when resuming an interrupted run from existing intermediate artifacts (CFRK BAUs, CV trimming, and bootstrap replicates).
   - Notice that `prepare_cfrk_baus_and_basis()` also respects `use_cache`: when `use_cache = FALSE`, it rebuilds the 1600 m BAU grid if the external EU-DEM raster (`cfg$paths$cfrk_eudem_tif`) is present, or falls back with a message to the committed pre-built `data/covariates/cfrk_grid_baus_1600m.rds` on standalone clones.
   - Adjust `cv_workers` in `config.R` to match available CPU/RAM (default `15L`; `run_bsa_frk_boot.R` caps workers at `6` by default for memory safety).
   - For a faster run without bootstrap UQ (Steps 01–05 only), set `bootstrap_setup = FALSE` and `bootstrap_fit = FALSE` in `config.R`. Set `cpp_mode = "manual"` if running compiled C++ binaries outside `run_pipeline.R`.

## Generated Figures (`outputs/paper_figures/`)

- `main/`: `fig_compliance_50ug_35days.pdf`, `fig_compliance_agreement_trafficlight.pdf`, `fig_q95_comparison.pdf`, `fig_densities_imperia_parma_montichiari.pdf`, `fig_cv_boxplots_2x2.pdf`, `fig_cv_densities_milano_sondrio.pdf`, `fig_boot_uq_grid_3x3.png`
- `supplementary/`: `fig_supp_compliance_45ug_18days.pdf`, `fig_supp_who_classification.pdf`, `fig_supp_mqsr_crossing_maps.pdf`, `fig_supp_cv_wilcoxon_bonferroni_2x2.pdf`, `fig_supp_cv_rmse_p45_boxplot.pdf`, `fig_supp_cv_summary_table.pdf`, `fig_supp_boot_q95_sd_mqsr_vs_bsafrk.pdf`, `fig_supp_boot_densities_milano_sondrio.pdf`
- `supplementary/wilcoxon_tables/`: individual per-metric Wilcoxon–Bonferroni PDF tables (`wilcox_bonf_{RMSE_p,RMSE_q95,W2,CRPS}.pdf`).
