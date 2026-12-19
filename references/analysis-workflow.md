# End-to-End Analysis Workflow

This workflow follows the actual scripts and data structures in the three official repositories. Verify file existence before each step; never assume a path, column, R object, or package is present.

## 1. Entry checks

1. Confirm the repository root and required files. On Windows run `scripts/verify_local_repos.ps1` from the skill folder or use `Test-Path`.
2. Confirm the runtime: `Rscript --version`, R package availability (`BioCro`, `BioCroSoyBean`, `BMLePhoto`, `ggplot2`, `reshape2`, `data.table`, etc.), and whether `biocro/` or model submodule directories are populated.
3. If Git submodules are empty, do not assume they contain code. Either use an installed compatible package or report/fetch the official submodule from the URL in `repository-map.md` (verify with web GitHub).
4. Create a separate user-specified output directory (for example `analysis_output/`). Never write into source repo result folders.

## 2. Data preprocessing

### 2.1 Observed biomass and LAI (SoyFACE format)

Verified files: `Soybean-BioCro\Data\SoyFACE_data\*.csv`. Biomass columns are `DOY,Leaf_Mg_per_ha,Stem_Mg_per_ha,Pod_Mg_per_ha`; LAI files are `DOY,LAI_mean,LAI_std`.

Preprocessing checks:

- parse `DOY` as numeric/integer and verify range against the growing season;
- verify units are `Mg/ha` (equivalent to `t/ha`) and keep them explicit in every table/figure;
- keep observed means and standard deviations paired; do not silently drop replicates or convert standard deviations to standard errors without documenting it;
- check for duplicated DOY, non-finite values, negative biomass, and missing dates;
- for model-observation alignment, match simulated time to observed `DOY` rather than assuming row order.

Official growing-season dates in `ReproduceFigures/SoybeanBioCro-Figures.R`:

| Year | Sow DOY | Harvest DOY |
|---|---:|---:|
| 2002 | 152 | 288 |
| 2004 | 149 | 289 |
| 2005 | 148 | 270 |
| 2006 | 148 | 270 |

### 2.2 Weather inputs

Soybean-BioCro / Soybean-Sensitivity weather files use:

`year,doy,hour,zen,solar,netsolar,dw_solar,up_solar,temp,rh,windspeed,precip,day_length`

Soybean-Sensitivity running scripts use years 2006–2015, sow DOY 150, harvest DOY 280. `SoybeanBioCro-Sensitivity.R` uses relative paths `../../Weather_Data/` and `../results_rds/`, while the actual folder in the checkout is `Weather_data`; on Windows the case difference is harmless, on Linux verify and adjust only with a documented decision.

BioCro-ePhotosynthesis NASA weather file:

`weather_data/NASA_data/BioCroInputs/site_1_2010_2022.csv`

Columns: `year,doy,hour,temp,rh,windspeed,precip,solar,tz,jday,daylength`. `run_biocro_ephoto.R` performs:

```r
colnames(weather_all)[colnames(weather_all) == "daylength"] <- "day_length"
if (!"time_zone_offset" %in% colnames(weather)) weather$time_zone_offset <- -6
```

Verify that the selected `year` has rows; the script's default `year = '2006'` expects `weather_data/2006_Bondville_IL_daylength.csv` (not present in this repo), whereas years present in the NASA CSV follow the else branch.

### 2.3 Daily BioCro-ePhotosynthesis RDS assembly

`run_biocro_ephoto.R` writes files such as `results_ephoto_doy{d}.rds`. Official plotting scripts assemble them by day and remove the extra end-of-day record except for the final day:

```r
for (dayi in sowdate:enddate) {
  fn <- paste0(folder_prefix, year_to_run, "/results_ephoto_doy", dayi, ".rds")
  result <- readRDS(fn)
  if (dayi < enddate) result <- result[1:24, ]
  result_ctl <- rbind(result_ctl, result)
}
```

Confirm the file names, row counts, and time columns (`doy`, `hour`) from the actual directory before using this loop.

### 2.4 RDS sensitivity outputs

In `Soybean-Sensitivity`, precomputed RDS files are under `Sensitivity_run/results_rds/` and bootstrap outputs under `Sensitivity_run/results_bootstrap/`. Plotting scripts index list elements directly (`X1[[3]]`, `X1[[4]]`, etc.; see `repository-map.md`). Before analysis, inspect dimensions and save a small validation table of array dimensions for each CO2/stage case. Do not assume a modified or newer RDS has the same list order.

## 3. Exploratory data analysis (EDA)

For every dataset, compute and save:

| Check | What to report |
|---|---|
| Structure | rows, columns, types, unique years/DOY range, groups |
| Missingness | count/percent by column and group; list explicit handling decisions |
| Validity | negative biomass, duplicate DOY, out-of-range LAI, non-finite values |
| Summaries | n, mean, SD, min, median, max by year, CO2 scenario, organ, DOY |
| Trajectories | Leaf/Stem/Pod (or Rep/Seed) and LAI over DOY; observed mean ± SD and simulated series |
| Relationships | correlation matrix among biomass components, LAI, yield, and assimilation indicators |
| Model fit inputs | matched observed/simulated pairs by DOY; residual summaries and missing matches |

Recommended EDA outputs: `eda_summary.csv`, `missingness.csv`, `model_observation_pairs.csv`, and figures generated from the same cleaned tables used in modeling.

## 4. Model evaluation, reproduction, and sensitivity methods

### 4.1 Official normalized weighted MSE/RMSE objective

`Soybean-BioCro/ParameterOptimization/multiyear_BioCro_optim.R` scales each organ by its maximum observed value and computes weighted mean squared error:

```r
err.stem <- sum(wts$Stem * (((Pred$Stem - TrueValues$Stem) / scale.stem)^2)) / length(Pred$Stem)
err.leaf <- sum(wts$Leaf * (((Pred$Leaf - TrueValues$Leaf) / scale.leaf)^2)) / length(Pred$Leaf)
err.pod  <- sum(wts$Pod  * (((Pred$Pod  - TrueValues$Pod)  / scale.pod )^2)) / length(Pred$Pod)
cost <- wts2$Stem * err.stem + wts2$Pod * err.pod + wts2$Leaf * err.leaf
cost <- round(100 * cost, 2) / length(biocro.fun)
```

Use this objective and weighting scheme when evaluating the official multiyear optimization. For interpretable reporting, you may additionally report standard RMSE/MAE/bias and R² on matched observed-simulated pairs, but keep the official normalized cost separate and label it clearly.

### 4.2 Sensitivity grid and effect calculations

Use the official definitions from `SoybeanBioCro-Sensitivity.R` and plotting scripts:

- `v_scaler = j_scaler = seq(0.5, 1.5, by = 0.05)` scaling `vmax1` and `jmax`;
- CO2 scenarios `c(400, 600, 800, 1000)`;
- years `2006:2015`, `sow_day = 150`, `harvest_day = 280`;
- evaluation days `c(180, 220, 260)`, stages `0` (whole season), `1` (vegetative), `2` (reproductive);
- percentage or absolute change relative to baseline via `calc_difference(x1, x0, thres, method)` with `thres = 1e-5` where official scripts use it.

Important: official scripts use `method = 3` in several plotting scripts (no difference) and `method = 1` (percentage) in others; never assume one method globally. Inspect the target script and label the chosen method in outputs.

### 4.3 BioCro-ePhotosynthesis control-vs-treatment comparison

Official reproduction scripts compare `results_r2_V2V13_sf1_*` (control, `sf = 1`) against `results_r2_V2V13_sf2_*` (sensitivity, `sf = 2`) and/or `BioCro_standalone_CO2_*ppm.rds`. They extract:

- final seed yield: `tail(result$Grain, 1)`;
- canopy assimilation: `canopy_assimilation_rate` and cumulative `cumsum(canopy_assimilation_rate)`;
- selected days (for example DOY 180, 210, 240) for diurnal curves.

Check that all required precomputed directories/files exist before running; do not create substitute results silently.

### 4.4 Bootstrap uncertainty

`SoybeanBioCro-Sensitivity_Bootstrap.R` uses 1000 bootstrap weather samples generated by `Weather_data/daily_boot_maker_MLM.R`. For uncertainty reporting, summarize the bootstrap distribution with mean/median, 2.5th and 97.5th percentiles, and probability of positive/negative effect where appropriate. Use the actual precomputed bootstrap RDS if present and verify dimensions/contents first.

## 5. Visualization

Use `ggplot2` and save to the user's output directory. Follow official style where relevant:

- `theme_classic()` or `theme_bw()`;
- colorblind-friendly palette used in `SoybeanBioCro-Figures.R`: `#332288`, `#117733`, `#999933`, `#882255`;
- observed means as points (official script uses shape 22) with `geom_errorbar` for standard deviations; simulated series as lines;
- sensitivity results as heatmaps over `v_scaler` × `j_scaler`, faceted by CO2/scenario;
- control-vs-treatment or year comparisons as dodged bar charts using the official `plotting_barplot.R` pattern;
- always label units: biomass/yield `Mg/ha` or `t/ha`; assimilation flux as defined by the source output; do not mix hourly and cumulative quantities.

For every figure, record: input table, script, filter, units, and output file path. Do not claim a file such as `Fig1A.pdf` exists until the script has actually generated it.

## 6. Evidence-based conclusion synthesis

Build conclusions only from computed tables/figures:

1. **Effect direction and magnitude:** report baseline value, treatment/scenario value, absolute difference, and percentage difference (using the official `calc_difference` definition when comparing model scenarios).
2. **Model agreement:** report official normalized weighted MSE/RMSE cost and, if computed, RMSE/MAE/bias/R² with sample size.
3. **Sensitivity ranking:** compare the range/spread of response variables across `v_scaler`/`j_scaler` and CO2 scenarios; identify where sign or magnitude changes.
4. **Uncertainty:** report bootstrap intervals if using the official bootstrap outputs.
5. **Scope and limitations:** identify year range, climate inputs, cultivar/maturity group, model structure, and whether conclusions are simulation-based or field-observed.

Conclusion memo template:

```text
Question:
Data and scope:
Preprocessing decisions:
Methods (files/formulas used):
Key computed results (table/figure references):
Uncertainty and robustness:
Limitations:
Conclusion:
Next check / needed input:
```

If a result does not support a clear conclusion, state that explicitly instead of extrapolating beyond the tested scenarios.

## 7. When to consult web GitHub

Use web browsing when:

- a referenced local file is missing or empty;
- README paths differ from the checkout (as in `Soybean-Sensitivity`);
- a submodule/package version must be verified;
- the user asks for upstream or updated files from `biocro/biocro` or another official repository.

Open the official repository page/file and record the URL before using the information. Never invent a raw GitHub URL or claim a nonexistent file.
