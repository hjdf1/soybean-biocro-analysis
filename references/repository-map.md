# Repository Map and Verified File Inventory

Verified on 2026-12-19 against the local ZIP downloads. On the current Windows workspace they are under:

`C:\Users\suif\Documents\ChatGPT\项目\soybean-biocro-repos`

For a portable project, place the three folders under `<project>/soybean-biocro-repos` and pass that root to `scripts/verify_local_repos.ps1 -RepoRoot <path>`. Official repositories can also be fetched with the README commands (which require Git and support submodules):

```bash
git clone --recurse-submodules https://github.com/cropsinsilico/Soybean-BioCro.git
git clone --recurse-submodules https://github.com/cropsinsilico/Soybean-Sensitivity.git
git clone --recurse-submodules https://github.com/Matthews-Research-Group/BioCro-ePhotosynthesis.git
```

Before using any path below, confirm it exists. The repositories were downloaded as ZIP archives (not Git clones), so submodule directories exist but contain no files.

## 1. Soybean-BioCro

- Official repository: https://github.com/cropsinsilico/Soybean-BioCro
- Paper: Matthews et al. (2022), *in silico Plants* 4(1): diab032, https://doi.org/10.1093/insilicoplants/diab032
- Local root: `soybean-biocro-repos\Soybean-BioCro`
- README note: as of 2024-10-09, updated Soybean-BioCro versions are in https://github.com/biocro/biocro and CRAN.
- `.gitmodules`: submodule path `biocro`, URL `https://github.com/ebimodeling/biocro.git` (redirects to `biocro/biocro`), tag `soybean_1.0`. Local `Soybean-BioCro\biocro` is empty after ZIP download.

### Verified files

- `README.md`
- `Data\Soybean-BioCro_Parameters\soybean_initial_values.R` — initial state list `soybean_initial_values` (Leaf, Stem, Root, Grain, Litter, soil water, DVI, TTc).
- `Data\Soybean-BioCro_Parameters\soybean_parameters.R` — parameter list `soybean_parameters` (vmax1, jmax, phenology, partitioning, canopy/soil parameters).
- `Data\Soybean-BioCro_Parameters\soybean_modules.R` — `soybean_direct_modules`, `soybean_differential_modules`, `soybean_ode_solver`.
- `Data\SoyFACE_data\` — observed biomass/LAI CSVs for years 2002, 2004, 2005, 2006, including ambient/CO2 means and standard deviations.
- `Data\Weather_data\` — `2002_Bondville_IL_daylength.csv`, `2004_...`, `2005_...`, `2006_...`.
- `ReproduceFigures\SoybeanBioCro-Figures.R` — official figure reproduction script (loads BioCro, ggplot2, reshape2, data.table; runs ambient and elevated CO2; compares observed and simulated biomass/LAI; saves PDFs under `./figs/`).
- `ParameterOptimization\multiyear_BioCro_optim.R` — official multiyear optimization objective using scaled/weighted MSE for Leaf, Stem, Pod, and Root.
- `ParameterOptimization\multiyear_partitioning_senescence_coefs_optimization.R`
- `WeatherDataProcessing\get_weather_files.R`, `SURFRAD_weather_processing.R`, `day_length_script.R`, `WARM_precipitation.R`

### Verified observed-data schemas

- `2002_ambient_biomass.csv` (and other `*_biomass.csv`): `DOY,Leaf_Mg_per_ha,Stem_Mg_per_ha,Pod_Mg_per_ha`
- `*_biomass_std.csv`: same columns as above, containing standard deviations.
- `*_ambient_lai.csv` / `*_elevated_lai.csv`: `DOY,LAI_mean,LAI_std`
- Weather CSV: `year,doy,hour,zen,solar,netsolar,dw_solar,up_solar,temp,rh,windspeed,precip,day_length`

### Official README example

```r
result <- run_biocro(
  soybean_initial_values,
  soybean_parameters,
  soybean_weather2002,
  soybean_direct_modules,
  soybean_differential_modules,
  soybean_ode_solver
)
```

This example requires the `BioCro` package and the `soybean_weather2002` object to exist in the installed environment; verify with `exists("soybean_weather2002")`. The parameter/module objects can be sourced from the three R files above; the example weather can also be built from `Data\Weather_data\2002_Bondville_IL_daylength.csv` following `ReproduceFigures\SoybeanBioCro-Figures.R`.

### Execution caveat

`SoybeanBioCro-Figures.R` starts with `this.dir <- dirname(parent.frame(2)$ofile); setwd(this.dir)`. `ofile` is not guaranteed under plain `Rscript`; source the script from an R session/RStudio or set the working directory to `ReproduceFigures` after verifying path behavior. Run generated outputs to a separate working copy or redirect `path.figs`.

## 2. Soybean-Sensitivity

- Official repository: https://github.com/cropsinsilico/Soybean-Sensitivity
- Paper: He & Matthews (2023), *Field Crops Research* 296: 108907, https://doi.org/10.1016/j.fcr.2023.108907
- Local root: `soybean-biocro-repos\Soybean-Sensitivity`
- `.gitmodules`: submodule path `biocro`, URL `git@github.com:uphone87/biocro.git`, tag `soybean_1.0`. Local `Soybean-Sensitivity\biocro` is empty. README installation reference uses `ebimodeling/biocro` commit `5cbccbf9f0832e2a2be0a91a41a3f7048782b3cb`.

### Verified files (note the `Sensitivity_run` prefix)

- `README.md` mentions `running/SoybeanBioCro-Sensitivity.R` and `plotting/`; the actual checkout paths are:
  - `Sensitivity_run\running\SoybeanBioCro-Sensitivity.R`
  - `Sensitivity_run\running\SoybeanBioCro-Sensitivity_Bootstrap.R`
  - `Sensitivity_run\running\calc_GDD.R`
  - `Sensitivity_run\plotting\plot_functions.R`
  - `Sensitivity_run\plotting\plot_bootstrap_functions.R`
  - `Sensitivity_run\plotting\run_fig1.R` through `run_fig8.R` (including `.m` scripts `run_fig3a3b.m`, `run_fig5.m`)
- `Weather_data\2006_Bondville_IL_daylength.csv` through `2015_Bondville_IL_daylength.csv`
- `Weather_data\daily_boot_maker_MLM.R`
- `Sensitivity_run\results_rds\` — precomputed `results_CO2_*_stage0_05_withLAI_maxpod_new.rds` and `Ci_hourly_400.rds`.
- `Sensitivity_run\results_bootstrap\` — precomputed bootstrap RDS outputs.
- `Sensitivity_run\results_figs\` — precomputed `Fig1.pdf`, `Fig2.pdf`, `Fig4.pdf`.

### Official sensitivity definitions in `SoybeanBioCro-Sensitivity.R`

- `varying_step = 0.05`; `v_scaler = j_scaler = seq(0.5, 1.5, by = 0.05)` applied to `vmax1` and `jmax`.
- CO2 scenarios: `400, 600, 800, 1000`.
- Years: `2006:2015`; sow DOY 150, harvest DOY 280; `stage = 0` whole season (0), `1` vegetative, `2` reproductive; `doys = c(180, 220, 260)`; `solar_threshold = 10`; `lai_threshold = 0.5`.
- Script imports `library(BioCroSoyBean)` and `source("calc_GDD.R")`; run from `Sensitivity_run\running` because paths are relative (`../../Weather_Data/`, `../results_rds/`). Check package availability and path case on non-Windows systems.

### Official difference and plotting logic

`Sensitivity_run\plotting\run_fig1.R` (and `run_fig2.R`, `run_fig4.R`, etc.) define:

```r
calc_difference <- function(x1, x0, thres, method) {
  x0[abs(x0) < thres] = NaN
  if (method == 1) y = (x1 - x0) / abs(x0) * 100   # percentage
  else if (method == 2) y = x1 - x0               # absolute difference
  else if (method == 3) y = x1                    # no difference
  else stop("wrong difference method!")
  y
}
```

The precomputed RDS object indices used in the official plotting scripts are:

- `X1[[1]]` layer assimilation sunlit; `X1[[2]]` layer assimilation shaded
- `X1[[3]]` total assimilation at specific DOYs; `X1[[4]]` pod mass; `X1[[5]]` shoot mass
- `X1[[6]]` Ci sunlit; `X1[[7]]` Ci shaded; `X1[[8]]` daily total assimilation max/mean/sum
- `X1[[11]]` WUE; `X1[[12]]` transpiration; `X1[[13]]` iWUE; `X1[[14]]` LAI

Verify indices against the actual RDS structure before use; do not assume a different save version has identical indices.

## 3. BioCro-ePhotosynthesis

- Official repository: https://github.com/Matthews-Research-Group/BioCro-ePhotosynthesis (default branch `master`)
- Paper: He et al. (2024), *in silico Plants* 6(2): diae009, https://doi.org/10.1093/insilicoplants/diae009
- Local root: `soybean-biocro-repos\BioCro-ePhotosynthesis`
- `.gitmodules`: `biocro-dev` (`https://github.com/ebimodeling/biocro-dev.git`, branch `soybean-biocro`), `models/ePhotosynthesis_C` (`https://github.com/cropsinsilico/ePhotosynthesis_C.git`), `models/BML-ePhotosynthesis` (`https://github.com/Matthews-Research-Group/BML-ePhotosynthesis.git`). Local submodule folders are empty after ZIP download.

### Verified files

- `README.md`
- `run_biocro_ephoto.R` — official example runner; imports `BioCro` and `BMLePhoto`, builds `steady_state_modules` from `soybean$direct_modules`, overwrites canopy modules with `BMLePhoto:*`, runs daily output files.
- `Einput7.txt`, `InputATPCost.txt`, `InputEvn.txt` — ePhotosynthesis input files.
- `weather_data\NASA_data\BioCroInputs\site_1_2010_2022.csv` — verified weather input; columns `year,doy,hour,temp,rh,windspeed,precip,solar,tz,jday,daylength`.
- `weather_data\NASA_data\POWERNASA_to_BioCroInputs.R`, `solar_function_NOAA.R`, `weather_processing.R`, `wget_weather_data.R`.
- `Reproduce_Figs_isP\` — precomputed results and reproduction scripts:
  - `BioCro_standalone_CO2_372ppm.rds`, `BioCro_standalone_CO2_400ppm.rds`
  - `plotting_barplot.R`, `plotting_compare_BioCro.R`, `plotting_compare_two_runs.R`, `plot_FigS1.R`, `plot_functions_compareOBS.R`
  - `biomasses_with_seed\` — observed biomass files with columns `DOY,Leaf_Mg_per_ha,Stem_Mg_per_ha,Rep_Mg_per_ha,Seed_Mg_per_ha,Litter_Mg_per_ha,CumLitter_Mg_per_ha`
  - `results_r2_V2V13_sf1_2002` ... `_2006`, `results_r2_V2V13_sf2_2002` ... `_2006` — precomputed daily result folders.

### Official run example and caveats

```r
# from BioCro-ePhotosynthesis repository root, after building/installing dependencies
Rscript run_biocro_ephoto.R
```

- `run_biocro_ephoto.R` sets `year <- '2006'`, `test_T_and_CO2 <- FALSE`, `enzyme_sf <- 1`. For `year <= 2006`, it expects `weather_data/<year>_Bondville_IL_daylength.csv`, which is **not present** in this repository. For years after 2006, it reads `weather_data/NASA_data/BioCroInputs/site_1_2010_2022.csv`; choose a year present in that file or supply the missing weather CSV from an official source.
- The script renames `daylength` to `day_length` and adds `time_zone_offset = -6` if absent.
- Official build steps require `conda`/`miniconda`, R, CMake, Boost, Sundials, and compiling `models/ePhotosynthesis_C` then installing `BioCro` and `models/BML-ePhotosynthesis`; verify these prerequisites before execution.
- `Reproduce_Figs_isP/plotting_compare_BioCro.R` references `../Github/BioCro-ePhotosynthesis/BioCro_standalone_doy240.rds`, which is absent locally. Do not run it until that input is obtained or the path is corrected with user approval.

## 4. Web GitHub verification rule

When a required local path is missing or a README differs from the checkout, open the official GitHub repository page/file with the web browser tool and record the exact URL and what you verified. Prefer repository file pages over guesses about raw URLs. Do not copy unverified commands or filenames into analysis scripts.
