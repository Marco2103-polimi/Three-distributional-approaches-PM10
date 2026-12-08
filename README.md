# Three Distributional Approaches for PM10 Assessment in Northern Italy

Reproducible R and C++ pipeline for daily PM10 concentration modeling across Northern Italy (2018–2022, 266 monitoring stations, 4,380 municipalities). Implements the full estimation, 30-fold spatial block cross-validation, and moving-block bootstrap uncertainty quantification for **CFRK**, **MQSR** and **BSA-FRK** models.

## Repository Contents

- `run_pipeline.R` — Main orchestrator for Steps 01–06 of the three core models (**CFRK**, **MQSR**,**BSA-FRK**): data preparation → quantile trimming → model fits → spatial CV → moving-block bootstrap UQ.
- `config.R` — Centralized paths, model hyperparameters, `use_cache` (default `FALSE` so every run recomputes from scratch), and `run_steps` flags (`cpp_mode`, `cv_workers`).
- `data/`
  - `D0_raw/` — Original station geometries (`.gpkg`) and daily measurements (`.csv`).
  - `covariates/` — Station/grid covariates (`density`, `altitude`) and pre-extracted 1600 m CFRK/BSA-FRK BAU grid (`cfrk_grid_baus_1600m.rds`).
  - `geometries/` — FEM triangulation (`mesh_canotto_inla/`), municipal polygons (`sh_area_north_geocoord.RData`), evaluation grid (`EvalPoints_grid.rds`), and grid-to-municipality mapping (`df_nodesEval_areas_com.rds`).
- `cpp/` — Standalone C++ CLI targets (`mqsr_trimming`, `mqsr_fit`, `mqsr_cv`) using bundled header-only `cpp/third_party/fdaPDE` (`pm10::MQSRStation` in `cpp/src/mqsr_station.hpp`, plus station-level GCV lambda selection `cpp/src/mqsr_gcv.hpp` in `mqsr_fit` and `mqsr_cv`) and system `Eigen3`.
- `R/steps/` — Sequential pipeline steps (`01_prepare_D0.R` through `06_bootstrap_uq.R`).
- `R/models/` — Core model implementations (`mqsr/`, `cfrk/`, `bsa_frk/`).
- `R/utils/` — Shared helpers (I/O, covariates, WSL/Linux runner, QP density reconstruction & exceedance probability, plots, CV splits/trimming/metrics, bootstrap splits & MBD UQ).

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
   - By default, `use_cache = FALSE` and all flags under `run_steps` in `config.R` are `TRUE`, regenerating `data/D1_trimmed/`, all numerical `.rds`/`.csv` outputs under `outputs/`, and all model figures/tables under `outputs/paper_figures/` for **CFRK**, **MQSR** and **BSA-FRK**. Set `use_cache = TRUE` in `config.R` only when resuming an interrupted run from existing intermediate artifacts (CFRK BAUs, CV trimming, and bootstrap replicates).
   - Notice that `prepare_cfrk_baus_and_basis()` also respects `use_cache`: when `use_cache = FALSE`, it rebuilds the 1600 m BAU grid if the external EU-DEM raster (`cfg$paths$cfrk_eudem_tif`) is present, or falls back with a message to the committed pre-built `data/covariates/cfrk_grid_baus_1600m.rds` on standalone clones.
   - Adjust `cv_workers` in `config.R` to match available CPU/RAM (default `15L`; `run_bsa_frk_boot.R` caps workers at `6` by default for memory safety).
   - Set `cpp_mode = "manual"` if running compiled C++ binaries outside `run_pipeline.R`.

