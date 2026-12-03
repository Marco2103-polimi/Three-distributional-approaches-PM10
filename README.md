# Three Distributional Approaches for PM10 Assessment in Northern Italy

Modular, reproducible R + C++ (`fdaPDE`) pipeline for daily PM10 concentration modeling across Northern Italy (2018–2022, 266 monitoring stations, 4,380 municipalities). Implements the full estimation, 30-fold spatial block cross-validation (`s-30-CV`), and moving-block bootstrap (`B = 50`) uncertainty quantification for **MQSR**, **CFRK**, and **BSA-FRK**, while keeping **competitors** (**UBK**, **Fréchet**, **Empirical**) and **sensitivity analyses** (trimming CV bias check with Bonferroni correction, ex-post upper-outlier re-addition compliance) cleanly separated under `R/extra/`.

## Repository Contents

- `run_pipeline.R` — Main orchestrator for the core 3-model pipeline (data preparation → quantile trimming → full model fits & figures → 30-fold spatial CV → moving-block bootstrap UQ).
- `run_extra_analyses.R` — Separate orchestrator for non-core analyses (`R/extra/`), controlled by `cfg$extra_steps`.
- `config.R` — Centralized paths, model hyperparameters, and execution flags (`cpp_mode`, `run_steps`, `extra_steps`).
- `data/`
  - `D0_raw/` — Original station geometries (`.gpkg`) and daily measurements (`.csv`).
  - `covariates/` — Station/grid covariates (`density`, `altitude`) and pre-extracted 1600 m CFRK/BSA-FRK BAU grid (`cfrk_grid_baus_1600m.rds`).
  - `geometries/` — FEM triangulation (`mesh_canotto_inla/`), municipal polygons (`sh_area_north_geocoord.RData`), evaluation grid (`EvalPoints_grid.rds`), and grid-to-municipality mapping (`df_nodesEval_areas_com.rds`).
- `cpp/` — Standalone C++ CLI targets (`mqsr_trimming`, `mqsr_fit`, `mqsr_cv`, `mqsr_boot`) using bundled header-only `cpp/third_party/fdaPDE` and system `Eigen3`.
- `R/steps/` — Sequential core pipeline steps (`01_prepare_D0.R` through `06_bootstrap_uq.R`).
- `R/models/` — Core model implementations (`mqsr/`, `cfrk/`, `bsa_frk/`).
- `R/extra/` — Separate non-core analyses (`competitors/` for UBK/Fréchet/Empirical; `sensitivity/` for `trimming_cv_bias_check.R` and `outlier_readdition_compliance.R`).
- `R/utils/` — Shared helpers (I/O, covariates, WSL/Linux runner, QP density reconstruction, paper plots, CV metrics, bootstrap splits & MBD UQ).

> **Note:** Generated intermediate files, compiled C++ binaries (`cpp/build/`), trimmed data (`data/D1_trimmed/`), and output figures/estimates (`outputs/`) are excluded via `.gitignore` and regenerated automatically when running the pipeline.

## Requirements

- **R** (`>= 4.3`) with packages:
  - Core pipeline & plotting: `fdaPDE`, `sf`, `sp`, `FRK`, `compositions`, `terra`, `exactextractr`, `akima`, `fields`, `robCompositions`, `fda`, `fdaACF`, `quadprog`, `spatialsample`, `ecostats`, `scoringRules`, `roahd`, `fdaPOIFD`, `data.table`, `dplyr`, `ggplot2`, `patchwork`, `viridis`, `colorspace`, `gridExtra`, `scales`, `coin`
  - Extra competitor analyses (`R/extra/competitors/`): `gstat`, `frechet`
- **C++ toolchain** (`g++`, `cmake`, `libeigen3-dev`, OpenMP) on Linux or Windows + WSL.

## Running the Pipeline

1. Build the C++ executables manually (optional on Linux/WSL; `run_pipeline.R` with `cpp_mode = "auto"` compiles targets automatically on demand):
   ```bash
   cd cpp && bash build.sh
   ```
2. Edit execution flags under `run_steps` in `config.R` as needed (for example, enable `bootstrap_setup` and `bootstrap_fit` to run Step 06) and run the core pipeline from the repository root:
   ```bash
   Rscript run_pipeline.R
   ```
3. To run sensitivity checks or competitor benchmarks, enable the desired flags under `extra_steps` in `config.R` and run:
   ```bash
   Rscript run_extra_analyses.R
   ```
4. Set `cpp_mode = "manual"` in `config.R` if you prefer executing the compiled C++ binaries separately before running the R evaluation steps.
