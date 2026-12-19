---
name: soybean-biocro-analysis
description: Analyze soybean photosynthesis, growth, dry-matter partitioning, and yield with the official Soybean-BioCro, Soybean-Sensitivity, and BioCro-ePhotosynthesis repositories; covers preprocessing, EDA, model/sensitivity runs, visualization, and evidence-based conclusions, and verifies missing or upstream files against GitHub instead of assuming paths.
---

# Soybean BioCro Analysis

## Scope

Use this skill for soybean leaf/canopy photosynthesis, biomass partitioning, LAI, phenology, growth, and yield analysis based on the official repositories:

- `cropsinsilico/Soybean-BioCro` — https://github.com/cropsinsilico/Soybean-BioCro
- `cropsinsilico/Soybean-Sensitivity` — https://github.com/cropsinsilico/Soybean-Sensitivity
- `Matthews-Research-Group/BioCro-ePhotosynthesis` — https://github.com/Matthews-Research-Group/BioCro-ePhotosynthesis

Local clones are expected under `<project>/soybean-biocro-repos` unless the user specifies another root. On the current Windows workspace the verified checkout is `C:\Users\suif\Documents\ChatGPT\项目\soybean-biocro-repos`; when cloned elsewhere, pass the actual repository root to `scripts/verify_local_repos.ps1` or set up `soybean-biocro-repos` in the project directory. Read `references/repository-map.md` before using repository files. Read `references/analysis-workflow.md` for the full preprocessing-to-conclusion workflow and official metric definitions.

## Non-negotiable rules

1. **Verify before use.** Check that every repository file, script, CSV column, R object, and package exists before referencing or running it. Do not invent repository files, function names, columns, output files, or installed dependencies.
2. **Respect the actual local clone state.** The local copies were downloaded as GitHub ZIP archives because Git was unavailable. Directories corresponding to Git submodules (`biocro/`, `models/ePhotosynthesis_C`, `models/BML-ePhotosynthesis`, `biocro-dev/`) may be empty. Check them first; if contents are absent, use an installed compatible package, fetch the official submodule URL/tag from the repo documentation, or tell the user what is missing.
3. **Use web GitHub when needed.** When a local file is missing, a README path differs from the actual checkout, or upstream behavior may have changed, browse the official `github.com` repository page or file URL and record the URL. Do not guess raw URLs or fabricate repository contents.
4. **Watch known path traps.** In `Soybean-Sensitivity`, the real scripts are under `Sensitivity_run/running/` and `Sensitivity_run/plotting/`, not top-level `running/` and `plotting/`. In `BioCro-ePhotosynthesis`, the default `year = '2006'` branch of `run_biocro_ephoto.R` expects a weather file not present in that repository, and `Reproduce_Figs_isP/plotting_compare_BioCro.R` references `BioCro_standalone_doy240.rds`, which is absent locally. Verify or supply inputs before running.
5. **Preserve source data.** Write processed tables, model outputs, figures, and reports to a new user-specified output directory. Do not overwrite official repository data or result files.
6. **Evidence-backed conclusions only.** Do not state trends, effect sizes, optimal parameters, or significance without computed tables/figures. Distinguish field observations, simulation outputs, and inference; report uncertainty and scenario limits.

## Workflow

1. **Verify local resources and runtime.** Run `scripts/verify_local_repos.ps1` from this skill folder (if PowerShell blocks scripts, use `powershell.exe -NoProfile -ExecutionPolicy Bypass -File scripts/verify_local_repos.ps1 -RepoRoot <repo-root>`). The script defaults to `<current-directory>\soybean-biocro-repos`. Confirm whether R/Rscript, required R packages (`BioCro`, `BioCroSoyBean`, `BMLePhoto`, `ggplot2`, etc.), and model submodules are available. If a dependency is missing, report it and continue with non-executable analysis/planning only.
2. **Preprocess.** Ingest the verified CSV/RDS formats in `references/repository-map.md`: SoyFACE biomass and LAI, weather, parameter/module R files, and daily/hourly model outputs. Standardize time keys (`DOY`/`doy`, `time`, `hour`), preserve units (`Mg/ha`, `t/ha`), align observed and simulated records, and document every cleaning decision. For daily ePhotosynthesis RDS files, follow the official handling of the extra end-of-day record.
3. **Explore.** Produce missingness/coverage checks, group counts (year, CO2, treatment/scenario), summary statistics, organ/LAI trajectories, correlations, observed-vs-simulated alignment, and outlier/range checks. Save machine-readable summary tables.
4. **Run or adapt existing methods.** Reuse official scripts and definitions: `ReproduceFigures/SoybeanBioCro-Figures.R`, `ParameterOptimization/multiyear_BioCro_optim.R`, `Sensitivity_run/running/SoybeanBioCro-Sensitivity.R` and `SoybeanBioCro-Sensitivity_Bootstrap.R`, `run_biocro_ephoto.R`, and `Reproduce_Figs_isP` plotting scripts. Use the official normalized weighted MSE/RMSE and `calc_difference` definitions documented in `references/analysis-workflow.md`.
5. **Visualize.** Create publication-ready `ggplot2` figures from computed data: trajectory plots with error bars, sensitivity heatmaps, control-vs-treatment barplots, and residual/model-observation plots. Use verified units and the official colorblind-friendly palette where consistent with the source scripts; save to the user's output directory.
6. **Conclude from evidence.** Summarize computed effect sizes, model-observation metrics, sensitivity rankings, bootstrap uncertainty, and scenario comparisons. State data scope and limitations. If evidence is inconclusive, report that directly.

For a bundled example of this workflow on the official SoyFACE and precomputed BioCro datasets, use or adapt `analysis/run_analysis.R` and consult `analysis/WORKFLOW_LOG.md` for verified commands, reproduction checks, and known input gaps. The generated report is in `docs/index.html`.

## Deliverables

Keep a reproducible record containing:

- input files used and their provenance;
- preprocessing decisions and generated analysis tables;
- scripts/commands actually executed and any environment gaps;
- figures with units and scenario labels;
- conclusion memo with numbers traceable to computed tables/figures.
