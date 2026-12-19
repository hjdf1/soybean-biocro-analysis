#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(reshape2)
  library(jsonlite)
})
has_patchwork <- requireNamespace("patchwork", quietly = TRUE)
if (has_patchwork) suppressPackageStartupMessages(library(patchwork))
has_pdftools <- requireNamespace("pdftools", quietly = TRUE)
if (has_pdftools) suppressPackageStartupMessages(library(pdftools))

options(stringsAsFactors = FALSE, warn = 1)

parse_args <- function(args) {
  out <- list()
  for (a in args) {
    if (grepl("^--[^=]+=", a)) {
      key <- sub("^--([^=]+)=.*$", "\\1", a)
      val <- sub("^--[^=]+=", "", a)
      out[[key]] <- val
    }
  }
  out
}

full_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", full_args, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else "run_analysis.R"
script_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = FALSE)
args <- parse_args(commandArgs(trailingOnly = TRUE))

env_repo <- Sys.getenv("SOYBEAN_BIOCRO_REPOS", unset = "")
default_repo <- if (nzchar(env_repo)) env_repo else normalizePath(file.path(script_dir, "..", "..", "soybean-biocro-repos"), winslash = "/", mustWork = FALSE)
repo_root <- if (!is.null(args[["repo-root"]])) args[["repo-root"]] else default_repo
out_dir <- if (!is.null(args[["out-dir"]])) args[["out-dir"]] else normalizePath(file.path(script_dir, "..", "docs"), winslash = "/", mustWork = FALSE)
repro_dir <- if (!is.null(args[["repro-dir"]])) args[["repro-dir"]] else normalizePath(file.path(script_dir, "..", "..", "repro_official"), winslash = "/", mustWork = FALSE)

fig_dir <- file.path(out_dir, "assets", "figures")
data_dir <- file.path(out_dir, "data")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

must_exist <- function(path, label = path) {
  if (!file.exists(path)) stop("Required input missing: ", label, " (", path, ")", call. = FALSE)
  invisible(TRUE)
}
write_out_csv <- function(df, filename) {
  write.csv(df, file.path(data_dir, filename), row.names = FALSE, quote = TRUE, na = "")
}
save_plot <- function(p, filename, width = 8, height = 6, dpi = 180) {
  ggsave(file.path(fig_dir, filename), plot = p, width = width, height = height, dpi = dpi, bg = "white")
}

sbc <- file.path(repo_root, "Soybean-BioCro")
sens <- file.path(repo_root, "Soybean-Sensitivity")
eph <- file.path(repo_root, "BioCro-ePhotosynthesis")
must_exist(sbc, "Soybean-BioCro repo")
must_exist(sens, "Soybean-Sensitivity repo")
must_exist(eph, "BioCro-ePhotosynthesis repo")

ref_dir <- file.path(script_dir, "reference")
must_exist(file.path(ref_dir, "official_fig4_console_values.csv"), "official Fig4 console reference")
must_exist(file.path(ref_dir, "official_seed_yield_barplot_data.csv"), "official seed-yield reference")

theme_pub <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "#f3f3f3", colour = "#cccccc"),
    legend.position = "bottom",
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9.5, colour = "#444444"),
    axis.title = element_text(size = 10.5),
    legend.title = element_blank()
  )

pal_co2 <- c(ambient = "#332288", elevated = "#882255")
pal_organs <- c(Leaf = "#117733", Stem = "#999933", Shell = "#44AA99", Seed = "#882255", RepTotal = "#332288", TotalAbove = "#000000")

safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_sd <- function(x) if (sum(is.finite(x)) < 2) NA_real_ else sd(x, na.rm = TRUE)
calc_pct <- function(x1, x0, thres = 1e-5) {
  x0[abs(x0) < thres] <- NaN
  (x1 - x0) / abs(x0) * 100
}
calc_pct_direct <- function(x1, x0) (x1 - x0) / x0 * 100
rmse_fun <- function(obs, pred) sqrt(mean((pred - obs)^2, na.rm = TRUE))
mae_fun <- function(obs, pred) mean(abs(pred - obs), na.rm = TRUE)
bias_fun <- function(obs, pred) mean(pred - obs, na.rm = TRUE)
r2_fun <- function(obs, pred) {
  ok <- is.finite(obs) & is.finite(pred)
  if (sum(ok) < 2) return(NA_real_)
  sst <- sum((obs[ok] - mean(obs[ok]))^2)
  if (sst == 0) return(NA_real_)
  1 - sum((pred[ok] - obs[ok])^2) / sst
}

years <- c(2002, 2004, 2005, 2006)
metrics_long <- list()

## ---------------------------------------------------------------------------
## 1. Observed SoyFACE biomass and LAI preprocessing / EDA
## ---------------------------------------------------------------------------
read_biomass_pair <- function(year, co2) {
  if (co2 == "ambient") {
    f_mean <- file.path(sbc, "Data", "SoyFACE_data", paste0(year, "_ambient_biomass.csv"))
    f_sd <- file.path(sbc, "Data", "SoyFACE_data", paste0(year, "_ambient_biomass_std.csv"))
  } else {
    f_mean <- file.path(sbc, "Data", "SoyFACE_data", paste0(year, "_co2_biomass.csv"))
    f_sd <- file.path(sbc, "Data", "SoyFACE_data", paste0(year, "_co2_biomass_std.csv"))
  }
  must_exist(f_mean, basename(f_mean))
  must_exist(f_sd, basename(f_sd))
  m <- read.csv(f_mean, check.names = FALSE)
  s <- read.csv(f_sd, check.names = FALSE)
  if (ncol(m) != 4 || ncol(s) != 4) stop("Unexpected SoyFACE biomass columns in ", basename(f_mean))
  colnames(m) <- c("DOY", "Leaf", "Stem", "Pod")
  colnames(s) <- c("DOY", "Leaf_sd", "Stem_sd", "Pod_sd")
  out <- merge(m, s, by = "DOY", all = FALSE, sort = TRUE)
  out$Year <- as.integer(year)
  out$CO2 <- co2
  out$Total <- out$Leaf + out$Stem + out$Pod
  out$Total_sd <- sqrt(out$Leaf_sd^2 + out$Stem_sd^2 + out$Pod_sd^2)
  out[, c("Year", "CO2", "DOY", "Leaf", "Stem", "Pod", "Total", "Leaf_sd", "Stem_sd", "Pod_sd", "Total_sd")]
}

obs_bio <- do.call(rbind, lapply(years, function(y) do.call(rbind, lapply(c("ambient", "elevated"), function(c0) read_biomass_pair(y, c0)))))
obs_bio <- obs_bio[order(obs_bio$Year, obs_bio$CO2, obs_bio$DOY), ]
write_out_csv(obs_bio, "observed_biomass_clean.csv")

lai_rows <- list()
for (y in c(2004, 2005, 2006)) {
  for (c0 in c("ambient", "elevated")) {
    suffix <- if (c0 == "ambient") "_ambient_lai.csv" else "_elevated_lai.csv"
    f <- file.path(sbc, "Data", "SoyFACE_data", paste0(y, suffix))
    must_exist(f, basename(f))
    d <- read.csv(f, check.names = FALSE)
    colnames(d) <- c("DOY", "LAI_mean", "LAI_std")
    d$Year <- y
    d$CO2 <- c0
    lai_rows[[paste(y, c0)]] <- d
  }
}
obs_lai <- do.call(rbind, lai_rows)
obs_lai <- obs_lai[order(obs_lai$Year, obs_lai$CO2, obs_lai$DOY), c("Year", "CO2", "DOY", "LAI_mean", "LAI_std")]
write_out_csv(obs_lai, "observed_lai_clean.csv")

quality <- list()
add_quality <- function(dataset, check, value, status) {
  quality[[length(quality) + 1]] <<- data.frame(dataset = dataset, check = check, value = as.character(value), status = status)
}
add_quality("observed_biomass", "rows", nrow(obs_bio), "OK")
add_quality("observed_biomass", "duplicate_year_co2_doy", sum(duplicated(obs_bio[, c("Year", "CO2", "DOY")])), ifelse(any(duplicated(obs_bio[, c("Year", "CO2", "DOY")])), "WARN", "OK"))
add_quality("observed_biomass", "missing_values", sum(is.na(obs_bio)), ifelse(anyNA(obs_bio), "WARN", "OK"))
add_quality("observed_biomass", "negative_values", sum(obs_bio[, c("Leaf", "Stem", "Pod", "Total")] < 0), ifelse(any(obs_bio[, c("Leaf", "Stem", "Pod", "Total")] < 0), "WARN", "OK"))
add_quality("observed_lai", "rows", nrow(obs_lai), "OK")
add_quality("observed_lai", "duplicate_year_co2_doy", sum(duplicated(obs_lai[, c("Year", "CO2", "DOY")])), ifelse(any(duplicated(obs_lai[, c("Year", "CO2", "DOY")])), "WARN", "OK"))
add_quality("observed_lai", "missing_values", sum(is.na(obs_lai)), ifelse(anyNA(obs_lai), "WARN", "OK"))
add_quality("observed_lai", "negative_values", sum(obs_lai$LAI_mean < 0), ifelse(any(obs_lai$LAI_mean < 0), "WARN", "OK"))

## Weather preprocessing (SoyFACE 2002/2004/2005/2006 and sensitivity 2006-2015)
weather_sbc_rows <- list()
sow_map <- c(`2002` = 152, `2004` = 149, `2005` = 148, `2006` = 148)
harv_map <- c(`2002` = 288, `2004` = 289, `2005` = 270, `2006` = 270)
for (yr in years) {
  f <- file.path(sbc, "Data", "Weather_data", paste0(yr, "_Bondville_IL_daylength.csv"))
  must_exist(f, basename(f))
  w <- read.csv(f, check.names = FALSE)
  expected_cols <- c("year", "doy", "hour", "zen", "solar", "netsolar", "dw_solar", "up_solar", "temp", "rh", "windspeed", "precip", "day_length")
  if (!identical(colnames(w), expected_cols)) stop("Unexpected weather columns in ", basename(f))
  w$Year <- yr
  w$in_season <- w$doy >= sow_map[as.character(yr)] & w$doy <= harv_map[as.character(yr)]
  weather_sbc_rows[[as.character(yr)]] <- w
}
weather_sbc_hourly <- do.call(rbind, weather_sbc_rows)
weather_sbc_growing <- weather_sbc_hourly[weather_sbc_hourly$in_season, ]
weather_sbc_daily <- do.call(rbind, lapply(split(weather_sbc_growing, list(weather_sbc_growing$Year, weather_sbc_growing$doy), drop = TRUE), function(d) {
  data.frame(Year = d$Year[1], DOY = d$doy[1], temp_mean = mean(d$temp, na.rm = TRUE), rh_mean = mean(d$rh, na.rm = TRUE), precip_sum = sum(d$precip, na.rm = TRUE), solar_mean = mean(d$solar, na.rm = TRUE), day_length_mean = mean(d$day_length, na.rm = TRUE))
}))
rownames(weather_sbc_daily) <- NULL
weather_sbc_daily <- weather_sbc_daily[order(weather_sbc_daily$Year, weather_sbc_daily$DOY), ]
weather_sbc_daily$cum_precip <- ave(weather_sbc_daily$precip_sum, weather_sbc_daily$Year, FUN = cumsum)
write_out_csv(weather_sbc_daily, "weather_souface_growing_season_daily.csv")
weather_sbc_summary <- do.call(rbind, lapply(split(weather_sbc_growing, weather_sbc_growing$Year), function(d) {
  data.frame(Year = d$Year[1], n_hours = nrow(d), n_days = length(unique(d$doy)), mean_temp = mean(d$temp, na.rm = TRUE), total_precip = sum(d$precip, na.rm = TRUE), mean_rh = mean(d$rh, na.rm = TRUE), mean_solar = mean(d$solar, na.rm = TRUE), mean_day_length = mean(d$day_length, na.rm = TRUE))
}))
rownames(weather_sbc_summary) <- NULL
write_out_csv(weather_sbc_summary, "weather_souface_growing_season_summary.csv")
add_quality("weather_souface_hourly", "rows", nrow(weather_sbc_hourly), "OK")
add_quality("weather_souface_hourly", "missing_values", sum(is.na(weather_sbc_hourly)), ifelse(anyNA(weather_sbc_hourly), "WARN", "OK"))
add_quality("weather_souface_hourly", "duplicate_year_doy_hour", sum(duplicated(weather_sbc_hourly[, c("Year", "doy", "hour")])), ifelse(any(duplicated(weather_sbc_hourly[, c("Year", "doy", "hour")])), "WARN", "OK"))

weather_sens_rows <- list()
for (yr in 2006:2015) {
  f <- file.path(sens, "Weather_data", paste0(yr, "_Bondville_IL_daylength.csv"))
  must_exist(f, basename(f))
  w <- read.csv(f, check.names = FALSE)
  w_gs <- w[w$doy >= 150 & w$doy <= 280, ]
  daily <- do.call(rbind, lapply(split(w_gs, w_gs$doy), function(d) data.frame(DOY = d$doy[1], temp = mean(d$temp, na.rm = TRUE), precip = sum(d$precip, na.rm = TRUE), solar = mean(d$solar, na.rm = TRUE))))
  weather_sens_rows[[as.character(yr)]] <- data.frame(Year = yr, n_days = nrow(daily), mean_temp = mean(daily$temp, na.rm = TRUE), total_precip = sum(daily$precip, na.rm = TRUE), mean_solar = mean(daily$solar, na.rm = TRUE))
}
weather_sens_summary <- do.call(rbind, weather_sens_rows)
rownames(weather_sens_summary) <- NULL
write_out_csv(weather_sens_summary, "weather_sensitivity_years_summary.csv")
add_quality("weather_sensitivity_2006_2015", "years", nrow(weather_sens_summary), "OK")
add_quality("weather_sensitivity_2006_2015", "years_with_131_growing_season_days", sum(weather_sens_summary$n_days == 131), ifelse(all(weather_sens_summary$n_days == 131), "OK", "WARN"))

write_out_csv(do.call(rbind, quality), "quality_checks.csv")

summ_bio <- do.call(rbind, lapply(split(obs_bio, list(obs_bio$Year, obs_bio$CO2), drop = TRUE), function(d) {
  d <- d[order(d$DOY), ]
  data.frame(
    Year = d$Year[1], CO2 = d$CO2[1], n_obs = nrow(d),
    DOY_min = min(d$DOY), DOY_max = max(d$DOY),
    max_Leaf = max(d$Leaf), max_Stem = max(d$Stem), max_Pod = max(d$Pod), max_Total = max(d$Total),
    final_DOY = d$DOY[nrow(d)], final_Pod = d$Pod[nrow(d)], final_Total = d$Total[nrow(d)]
  )
}))
rownames(summ_bio) <- NULL
summ_bio <- summ_bio[order(summ_bio$Year, summ_bio$CO2), ]
write_out_csv(summ_bio, "eda_observed_summary.csv")

summ_lai <- do.call(rbind, lapply(split(obs_lai, list(obs_lai$Year, obs_lai$CO2), drop = TRUE), function(d) {
  d <- d[order(d$DOY), ]
  data.frame(Year = d$Year[1], CO2 = d$CO2[1], n_obs = nrow(d), DOY_min = min(d$DOY), DOY_max = max(d$DOY), max_LAI_mean = max(d$LAI_mean), final_LAI_mean = d$LAI_mean[nrow(d)])
}))
rownames(summ_lai) <- NULL
summ_lai <- summ_lai[order(summ_lai$Year, summ_lai$CO2), ]
write_out_csv(summ_lai, "eda_lai_summary.csv")

## Observed CO2 effects by matched DOY
co2_eff <- list()
for (y in years) {
  a <- obs_bio[obs_bio$Year == y & obs_bio$CO2 == "ambient", ]
  e <- obs_bio[obs_bio$Year == y & obs_bio$CO2 == "elevated", ]
  m <- merge(a, e, by = "DOY", suffixes = c("_amb", "_elev"))
  for (org in c("Leaf", "Stem", "Pod", "Total")) {
    v0 <- m[[paste0(org, "_amb")]]; v1 <- m[[paste0(org, "_elev")]]
    d <- calc_pct(v1, v0)
    co2_eff[[length(co2_eff) + 1]] <- data.frame(
      Year = y, CO2 = "elevated_vs_ambient", Organ = org, n_matched = nrow(m),
      mean_pct_change = safe_mean(d), median_pct_change = if (all(is.na(d))) NA_real_ else median(d, na.rm = TRUE),
      min_pct_change = if (all(is.na(d))) NA_real_ else min(d, na.rm = TRUE),
      max_pct_change = if (all(is.na(d))) NA_real_ else max(d, na.rm = TRUE),
      final_pct_change = calc_pct(v1[nrow(m)], v0[nrow(m)])
    )
  }
}
for (y in c(2004, 2005, 2006)) {
  a <- obs_lai[obs_lai$Year == y & obs_lai$CO2 == "ambient", ]
  e <- obs_lai[obs_lai$Year == y & obs_lai$CO2 == "elevated", ]
  m <- merge(a, e, by = "DOY", suffixes = c("_amb", "_elev"))
  d <- calc_pct(m$LAI_mean_elev, m$LAI_mean_amb)
  co2_eff[[length(co2_eff) + 1]] <- data.frame(
    Year = y, CO2 = "elevated_vs_ambient", Organ = "LAI", n_matched = nrow(m),
    mean_pct_change = safe_mean(d), median_pct_change = if (all(is.na(d))) NA_real_ else median(d, na.rm = TRUE),
    min_pct_change = if (all(is.na(d))) NA_real_ else min(d, na.rm = TRUE),
    max_pct_change = if (all(is.na(d))) NA_real_ else max(d, na.rm = TRUE),
    final_pct_change = calc_pct(m$LAI_mean_elev[nrow(m)], m$LAI_mean_amb[nrow(m)])
  )
}
co2_eff <- do.call(rbind, co2_eff)
write_out_csv(co2_eff, "observed_co2_effect.csv")

cor_vars <- c("Leaf", "Stem", "Pod", "Total")
cor_mat <- cor(obs_bio[, cor_vars], use = "complete.obs", method = "pearson")
cor_df <- as.data.frame(as.table(cor_mat)); colnames(cor_df) <- c("Var1", "Var2", "Pearson_r")
write_out_csv(cor_df, "eda_biomass_correlation.csv")
merged_lai <- merge(obs_bio[, c("Year", "CO2", "DOY", "Leaf", "Stem", "Pod", "Total")], obs_lai[, c("Year", "CO2", "DOY", "LAI_mean")], by = c("Year", "CO2", "DOY"))
cor_lai_df <- data.frame(Variable = c("Leaf", "Stem", "Pod", "Total"), Pearson_r_with_LAI = sapply(c("Leaf", "Stem", "Pod", "Total"), function(v) cor(merged_lai$LAI_mean, merged_lai[[v]], use = "complete.obs")))
write_out_csv(cor_lai_df, "eda_lai_correlation.csv")

## ---------------------------------------------------------------------------
## 2. BioCro standalone example outputs vs observed SoyFACE data
## ---------------------------------------------------------------------------
b372 <- readRDS(file.path(eph, "Reproduce_Figs_isP", "BioCro_standalone_CO2_372ppm.rds"))
b400 <- readRDS(file.path(eph, "Reproduce_Figs_isP", "BioCro_standalone_CO2_400ppm.rds"))
must_exist(file.path(eph, "Reproduce_Figs_isP", "biomasses_with_seed", "2002_ambient_biomass.csv"), "biomasses_with_seed example")

sim_year <- function(sim_list, yr) {
  for (d in sim_list) if (unique(d$year)[1] == yr) return(d)
  stop("Model output year not found: ", yr)
}

read_seed_obs <- function(yr) {
  f <- file.path(eph, "Reproduce_Figs_isP", "biomasses_with_seed", paste0(yr, "_ambient_biomass.csv"))
  fs <- file.path(eph, "Reproduce_Figs_isP", "biomasses_with_seed", paste0(yr, "_ambient_biomass_std.csv"))
  must_exist(f, basename(f)); must_exist(fs, basename(fs))
  d <- read.csv(f, check.names = FALSE); s <- read.csv(fs, check.names = FALSE)
  colnames(d) <- c("DOY", "Leaf", "Stem", "Rep", "Seed", "Litter", "CumLitter")
  colnames(s) <- c("DOY", "Leaf_sd", "Stem_sd", "Rep_sd", "Seed_sd", "Litter_sd", "CumLitter_sd")
  d$Shell <- d$Rep - d$Seed
  d$TotalAbove <- d$Leaf + d$Stem + d$Rep
  s$Shell_sd <- sqrt(s$Rep_sd^2 + s$Seed_sd^2)
  s$TotalAbove_sd <- sqrt(s$Leaf_sd^2 + s$Stem_sd^2 + s$Rep_sd^2)
  merge(d, s, by = "DOY", sort = TRUE)
}

pair_rows <- list(); metric_rows <- list(); plot_obs_rows <- list(); plot_sim_rows <- list()

for (yr in years) {
  obs <- read_seed_obs(yr)
  sim <- sim_year(b372, yr)
  idx <- match(obs$DOY, sim$time)
  if (anyNA(idx)) stop("Unmatched observed DOY in BioCro output for year ", yr)
  ss <- sim[idx, ]
  obs_lai_yr <- obs_lai[obs_lai$Year == yr & obs_lai$CO2 == "ambient", ]
  if (nrow(obs_lai_yr) > 0) {
    lai_idx <- match(obs_lai_yr$DOY, sim$time)
    ok_lai <- !is.na(lai_idx)
    obs_lai_yr$sim_LAI <- NA_real_; obs_lai_yr$sim_LAI[ok_lai] <- sim$lai[lai_idx[ok_lai]]
  }
  p <- data.frame(
    Year = yr, DOY = obs$DOY,
    obs_Leaf = obs$Leaf, sim_Leaf = ss$Leaf,
    obs_Stem = obs$Stem, sim_Stem = ss$Stem,
    obs_Shell = obs$Shell, sim_Shell = ss$Shell,
    obs_Seed = obs$Seed, sim_Seed = ss$Grain,
    obs_RepTotal = obs$Rep, sim_RepTotal = ss$Grain + ss$Shell,
    obs_TotalAbove = obs$TotalAbove, sim_TotalAbove = ss$Leaf + ss$Stem + ss$Grain + ss$Shell,
    obs_Leaf_sd = obs$Leaf_sd, obs_Stem_sd = obs$Stem_sd, obs_Shell_sd = obs$Shell_sd, obs_Seed_sd = obs$Seed_sd, obs_RepTotal_sd = obs$Rep_sd, obs_TotalAbove_sd = obs$TotalAbove_sd
  )
  pair_rows[[as.character(yr)]] <- p
  for (organ in c("Leaf", "Stem", "Shell", "Seed", "RepTotal", "TotalAbove")) {
    o <- p[[paste0("obs_", organ)]]; s <- p[[paste0("sim_", organ)]]
    metric_rows[[length(metric_rows) + 1]] <- data.frame(
      Year = as.character(yr), Organ = organ, n = sum(is.finite(o) & is.finite(s)),
      obs_mean = safe_mean(o), sim_mean = safe_mean(s),
      RMSE = rmse_fun(o, s), MAE = mae_fun(o, s), Bias = bias_fun(o, s), R2 = r2_fun(o, s),
      Pearson_r = if (sum(is.finite(o) & is.finite(s)) >= 2) cor(o, s, use = "complete.obs") else NA_real_,
      NRMSE_over_max_obs = rmse_fun(o, s) / max(o, na.rm = TRUE)
    )
  }
  if (nrow(obs_lai_yr) > 0) {
    ok <- is.finite(obs_lai_yr$sim_LAI)
    metric_rows[[length(metric_rows) + 1]] <- data.frame(
      Year = as.character(yr), Organ = "LAI", n = sum(ok),
      obs_mean = safe_mean(obs_lai_yr$LAI_mean[ok]), sim_mean = safe_mean(obs_lai_yr$sim_LAI[ok]),
      RMSE = rmse_fun(obs_lai_yr$LAI_mean[ok], obs_lai_yr$sim_LAI[ok]), MAE = mae_fun(obs_lai_yr$LAI_mean[ok], obs_lai_yr$sim_LAI[ok]),
      Bias = bias_fun(obs_lai_yr$LAI_mean[ok], obs_lai_yr$sim_LAI[ok]), R2 = r2_fun(obs_lai_yr$LAI_mean[ok], obs_lai_yr$sim_LAI[ok]),
      Pearson_r = cor(obs_lai_yr$LAI_mean[ok], obs_lai_yr$sim_LAI[ok], use = "complete.obs"),
      NRMSE_over_max_obs = rmse_fun(obs_lai_yr$LAI_mean[ok], obs_lai_yr$sim_LAI[ok]) / max(obs_lai_yr$LAI_mean[ok], na.rm = TRUE)
    )
  }
  # long data for plotting
  for (organ in c("Leaf", "Stem", "Shell", "Seed")) {
    plot_obs_rows[[length(plot_obs_rows) + 1]] <- data.frame(Year = yr, DOY = p$DOY, Organ = organ, value = p[[paste0("obs_", organ)]], sd = p[[paste0("obs_", organ, "_sd")]])
    plot_sim_rows[[length(plot_sim_rows) + 1]] <- data.frame(Year = yr, DOY = p$DOY, Organ = organ, value = p[[paste0("sim_", organ)]])
  }
}

pairs_wide <- do.call(rbind, pair_rows)
write_out_csv(pairs_wide, "model_observation_pairs_wide.csv")
metric_df <- do.call(rbind, metric_rows)
write_out_csv(metric_df, "model_observation_metrics.csv")

## Pooled metrics across years
pooled_metrics <- list()
for (organ in unique(metric_df$Organ)) {
  sub <- metric_df[metric_df$Organ == organ, ]
  if (organ == "LAI") {
    obs_all <- unlist(lapply(pairs_wide$Year, function(y) {
      ol <- obs_lai[obs_lai$Year == y & obs_lai$CO2 == "ambient", ]
      if (!nrow(ol)) return(NULL)
      sim <- sim_year(b372, y); ii <- match(ol$DOY, sim$time); data.frame(o = ol$LAI_mean, s = sim$lai[ii])
    }), recursive = FALSE)
    # rebuild pooled LAI pairs cleanly
    tmp <- list()
    for (y in years) {
      ol <- obs_lai[obs_lai$Year == y & obs_lai$CO2 == "ambient", ]
      if (!nrow(ol)) next
      sim <- sim_year(b372, y); ii <- match(ol$DOY, sim$time)
      tmp[[length(tmp) + 1]] <- data.frame(o = ol$LAI_mean, s = sim$lai[ii])
    }
    pp <- do.call(rbind, tmp); o <- pp$o; s <- pp$s
  } else {
    o <- pairs_wide[[paste0("obs_", organ)]]; s <- pairs_wide[[paste0("sim_", organ)]]
  }
  ok <- is.finite(o) & is.finite(s)
  pooled_metrics[[length(pooled_metrics) + 1]] <- data.frame(
    Year = "Pooled", Organ = organ, n = sum(ok),
    obs_mean = safe_mean(o[ok]), sim_mean = safe_mean(s[ok]),
    RMSE = rmse_fun(o[ok], s[ok]), MAE = mae_fun(o[ok], s[ok]), Bias = bias_fun(o[ok], s[ok]), R2 = r2_fun(o[ok], s[ok]),
    Pearson_r = cor(o[ok], s[ok], use = "complete.obs"),
    NRMSE_over_max_obs = rmse_fun(o[ok], s[ok]) / max(o[ok], na.rm = TRUE)
  )
}
pooled_df <- do.call(rbind, pooled_metrics)
write_out_csv(rbind(metric_df, pooled_df), "model_observation_metrics.csv")

## Model CO2 effect (372 vs 400 ppm)
model_co2 <- list()
for (yr in years) {
  d372 <- sim_year(b372, yr); d400 <- sim_year(b400, yr)
  out <- data.frame(Year = yr, CO2 = c(372, 400), final_Grain = c(tail(d372$Grain, 1), tail(d400$Grain, 1)), final_RepTotal = c(tail(d372$Grain + d372$Shell, 1), tail(d400$Grain + d400$Shell, 1)), max_LAI = c(max(d372$lai, na.rm = TRUE), max(d400$lai, na.rm = TRUE)), cum_canopy_assimilation = c(tail(cumsum(d372$canopy_assimilation_rate), 1), tail(cumsum(d400$canopy_assimilation_rate), 1)))
  model_co2[[length(model_co2) + 1]] <- out
}
model_co2 <- do.call(rbind, model_co2)
write_out_csv(model_co2, "model_co2_effect_raw.csv")
model_co2_wide <- reshape(model_co2, idvar = "Year", timevar = "CO2", direction = "wide")
model_co2_effect <- data.frame(
  Year = model_co2_wide$Year,
  final_Grain_pct_400_vs_372 = calc_pct(model_co2_wide$final_Grain.400, model_co2_wide$final_Grain.372),
  final_RepTotal_pct_400_vs_372 = calc_pct(model_co2_wide$final_RepTotal.400, model_co2_wide$final_RepTotal.372),
  max_LAI_pct_400_vs_372 = calc_pct(model_co2_wide$max_LAI.400, model_co2_wide$max_LAI.372),
  cum_assimilation_pct_400_vs_372 = calc_pct(model_co2_wide$cum_canopy_assimilation.400, model_co2_wide$cum_canopy_assimilation.372)
)
write_out_csv(model_co2_effect, "model_co2_effect.csv")

## Official normalized weighted MSE/RMSE objective reproduction
official_cost_years <- function(use_years) {
  rows <- list()
  for (yr in use_years) {
    f_mean <- file.path(sbc, "Data", "SoyFACE_data", paste0(yr, "_ambient_biomass.csv"))
    f_sd <- file.path(sbc, "Data", "SoyFACE_data", paste0(yr, "_ambient_biomass_std.csv"))
    obs <- read.csv(f_mean, check.names = FALSE); sds <- read.csv(f_sd, check.names = FALSE)
    colnames(obs) <- c("DOY", "Leaf", "Stem", "Pod"); colnames(sds) <- c("DOY", "Leaf_sd", "Stem_sd", "Pod_sd")
    sim <- sim_year(b372, yr); ii <- match(obs$DOY, sim$time)
    if (anyNA(ii)) stop("Unmatched DOY in official cost computation for ", yr)
    ss <- sim[ii, ]
    Pred <- data.frame(DOY = obs$DOY, Stem = ss$Stem, Leaf = ss$Leaf, Pod = ss$Grain + ss$Shell)
    scale_leaf <- max(obs$Leaf); scale_stem <- max(obs$Stem); scale_pod <- max(obs$Pod)
    wts <- log(1 / (sds[, c("Leaf_sd", "Stem_sd", "Pod_sd")] + 1e-5))
    err_stem <- sum(wts$Stem_sd * ((Pred$Stem - obs$Stem) / scale_stem)^2) / length(Pred$Stem)
    err_leaf <- sum(wts$Leaf_sd * ((Pred$Leaf - obs$Leaf) / scale_leaf)^2) / length(Pred$Leaf)
    err_pod <- sum(wts$Pod_sd * ((Pred$Pod - obs$Pod) / scale_pod)^2) / length(Pred$Pod)
    root_doy <- obs$DOY[5]; root_obs <- 0.17 * sum(obs[5, c("Leaf", "Stem", "Pod")])
    root_pred <- sim$Root[which(sim$time %in% root_doy)][1]
    scale_root <- max(root_obs)
    err_root <- ((root_pred - root_obs) / scale_root)^2
    cost_raw <- 1 * err_stem + 1 * err_pod + 1 * err_leaf + 0.125 * err_root
    rows[[length(rows) + 1]] <- data.frame(Year = yr, err_stem = err_stem, err_leaf = err_leaf, err_pod = err_pod, err_root = err_root, cost_raw = cost_raw)
  }
  do.call(rbind, rows)
}
cost_two <- official_cost_years(c(2002, 2005))
cost_four <- official_cost_years(years)
cost_summary <- rbind(
  data.frame(Set = "Official optimization years (2002, 2005)", N_years = 2, official_weighted_cost = sum(round(100 * cost_two$cost_raw, 2) / 2), mean_raw_cost = mean(cost_two$cost_raw), RMSE_equivalent = sqrt(mean(cost_two$cost_raw))),
  data.frame(Set = "All four example years (2002, 2004, 2005, 2006)", N_years = 4, official_weighted_cost = sum(round(100 * cost_four$cost_raw, 2) / 4), mean_raw_cost = mean(cost_four$cost_raw), RMSE_equivalent = sqrt(mean(cost_four$cost_raw)))
)
write_out_csv(cost_four, "official_weighted_cost_by_year.csv")
write_out_csv(cost_summary, "official_weighted_cost_summary.csv")

## ---------------------------------------------------------------------------
## 3. BioCro-ePhotosynthesis control vs sensitivity reproduction
## ---------------------------------------------------------------------------
dates <- data.frame(year = 2001:2006, sow = c(143, 152, 147, 149, 148, 148), harvest = c(291, 288, 289, 289, 270, 270))

assemble_ephoto <- function(yr, sf) {
  sow <- dates$sow[dates$year == yr]; harv <- dates$harvest[dates$year == yr]
  end_day <- harv - 1
  folder <- file.path(eph, "Reproduce_Figs_isP", paste0("results_r2_V2V13_", sf, "_", yr))
  must_exist(folder, basename(folder))
  rows <- list()
  for (dayi in sow:end_day) {
    f <- file.path(folder, paste0("results_ephoto_doy", dayi, ".rds"))
    must_exist(f, basename(f))
    r <- readRDS(f)
    if (dayi < end_day) r <- r[1:24, ]
    rows[[length(rows) + 1]] <- r
  }
  out <- do.call(rbind, rows)
  out
}

ephoto_summary <- list(); ephoto_daily <- list()
for (yr in years) {
  for (sf in c("sf1", "sf2")) {
    d <- assemble_ephoto(yr, sf)
    d$time <- d$doy + d$hour / 24
    d$cum_assim <- cumsum(d$canopy_assimilation_rate)
    label <- if (sf == "sf1") "Control_sf1" else "Sensitivity_sf2"
    ephoto_summary[[length(ephoto_summary) + 1]] <- data.frame(
      Year = yr, Scenario = label,
      final_Grain = tail(d$Grain, 1), final_Shell = tail(d$Shell, 1), final_Leaf = tail(d$Leaf, 1), final_Stem = tail(d$Stem, 1),
      final_RepTotal = tail(d$Grain + d$Shell, 1), max_LAI = max(d$lai, na.rm = TRUE),
      cum_canopy_assimilation = tail(d$cum_assim, 1), n_rows = nrow(d), doy_min = min(d$doy), doy_max = max(d$doy)
    )
    ephoto_daily[[paste(yr, label, sep = "_")]] <- d
  }
}
ephoto_summary <- do.call(rbind, ephoto_summary)
write_out_csv(ephoto_summary, "ephoto_summary_by_year_scenario.csv")

ephoto_wide <- reshape(ephoto_summary[, c("Year", "Scenario", "final_Grain", "final_RepTotal", "max_LAI", "cum_canopy_assimilation")], idvar = "Year", timevar = "Scenario", direction = "wide")
ephoto_gain <- data.frame(
  Year = ephoto_wide$Year,
  seed_control_sf1 = ephoto_wide$final_Grain.Control_sf1,
  seed_sensitivity_sf2 = ephoto_wide$final_Grain.Sensitivity_sf2,
  seed_gain_pct = calc_pct(ephoto_wide$final_Grain.Sensitivity_sf2, ephoto_wide$final_Grain.Control_sf1),
  rep_total_control_sf1 = ephoto_wide$final_RepTotal.Control_sf1,
  rep_total_sensitivity_sf2 = ephoto_wide$final_RepTotal.Sensitivity_sf2,
  rep_total_gain_pct = calc_pct(ephoto_wide$final_RepTotal.Sensitivity_sf2, ephoto_wide$final_RepTotal.Control_sf1),
  max_LAI_control_sf1 = ephoto_wide$max_LAI.Control_sf1,
  max_LAI_sensitivity_sf2 = ephoto_wide$max_LAI.Sensitivity_sf2,
  max_LAI_gain_pct = calc_pct(ephoto_wide$max_LAI.Sensitivity_sf2, ephoto_wide$max_LAI.Control_sf1),
  cum_assim_control_sf1 = ephoto_wide$cum_canopy_assimilation.Control_sf1,
  cum_assim_sensitivity_sf2 = ephoto_wide$cum_canopy_assimilation.Sensitivity_sf2,
  cum_assim_gain_pct = calc_pct(ephoto_wide$cum_canopy_assimilation.Sensitivity_sf2, ephoto_wide$cum_canopy_assimilation.Control_sf1)
)
write_out_csv(ephoto_gain, "ephoto_control_vs_sensitivity.csv")

## Compare our independent reconstruction to official plotting_barplot.R output
official_bar <- read.csv(file.path(ref_dir, "official_seed_yield_barplot_data.csv"))
ephoto_yield_check <- merge(data.frame(year = ephoto_gain$Year, seed_sen_recomputed = ephoto_gain$seed_sensitivity_sf2, seed_ctl_recomputed = ephoto_gain$seed_control_sf1), official_bar, by = "year")
ephoto_yield_check$abs_diff_sen <- abs(ephoto_yield_check$seed_sen_recomputed - ephoto_yield_check$seed_sen)
ephoto_yield_check$abs_diff_ctl <- abs(ephoto_yield_check$seed_ctl_recomputed - ephoto_yield_check$seed_ctl)
write_out_csv(ephoto_yield_check, "ephoto_yield_reproduction_check.csv")

## 2006 cumulative assimilation plot data
d2006_ctl <- ephoto_daily[["2006_Control_sf1"]]
d2006_sen <- ephoto_daily[["2006_Sensitivity_sf2"]]
compare_2006 <- rbind(
  data.frame(Scenario = "Wildtype (sf1)", doy = d2006_ctl$doy, hour = d2006_ctl$hour, time = d2006_ctl$time, cum_assim = d2006_ctl$cum_assim, lai = d2006_ctl$lai, Grain = d2006_ctl$Grain),
  data.frame(Scenario = "PGK-PRK (sf2)", doy = d2006_sen$doy, hour = d2006_sen$hour, time = d2006_sen$time, cum_assim = d2006_sen$cum_assim, lai = d2006_sen$lai, Grain = d2006_sen$Grain)
)
write_out_csv(compare_2006, "ephoto_2006_timeseries.csv")

## ---------------------------------------------------------------------------
## 4. Soybean-Sensitivity official precomputed outputs
## ---------------------------------------------------------------------------
v_scaler <- seq(0.5, 1.5, by = 0.05)
j_scaler <- seq(0.5, 1.5, by = 0.05)
v_base <- which(abs(v_scaler - 1.0) < 1e-8); j_base <- which(abs(j_scaler - 1.0) < 1e-8)
v_plus20 <- which(abs(v_scaler - 1.2) < 1e-8); j_plus20 <- which(abs(j_scaler - 1.2) < 1e-8)

get_sens_metric_array <- function(x, metric) {
  switch(metric,
    Pod = x[[4]][, , , 3],
    Shoot = x[[5]][, , , 3],
    An_DailyMax = x[[8]][, , , 1],
    An_DailyMean = x[[8]][, , , 2],
    An_DailySum = x[[8]][, , , 3],
    WUE = x[[11]],
    Trans = x[[12]],
    iWUE = x[[13]],
    LAI = x[[14]],
    stop("Unknown metric: ", metric)
  )
}
sens_metrics <- c("Pod", "Shoot", "An_DailyMax", "An_DailyMean", "An_DailySum", "WUE", "Trans", "iWUE", "LAI")
sens_co2 <- c(400, 600, 800, 1000)
sens_effect_rows <- list(); sens_grid_rows <- list(); sens_grid_summary_rows <- list()
for (co2 in sens_co2) {
  f <- file.path(sens, "Sensitivity_run", "results_rds", paste0("results_CO2_", co2, "_stage0_05_withLAI_maxpod_new.rds"))
  must_exist(f, basename(f))
  x <- readRDS(f)
  for (met in sens_metrics) {
    arr <- get_sens_metric_array(x, met)
    ctl <- arr[v_base, j_base, ]
    val_v20j20 <- arr[v_plus20, j_plus20, ]
    d_direct <- calc_pct_direct(val_v20j20, ctl)
    d_calc <- calc_pct(val_v20j20, ctl)
    sens_effect_rows[[length(sens_effect_rows) + 1]] <- data.frame(
      CO2 = co2, Metric = met, n_valid = sum(is.finite(d_direct)),
      mean_control = safe_mean(ctl), mean_V20J20 = safe_mean(val_v20j20),
      mean_pct_change = safe_mean(d_direct), sd_pct_change = safe_sd(d_direct),
      min_pct_change = if (all(is.na(d_direct))) NA_real_ else min(d_direct, na.rm = TRUE),
      max_pct_change = if (all(is.na(d_direct))) NA_real_ else max(d_direct, na.rm = TRUE),
      mean_pct_change_calc_difference = safe_mean(d_calc)
    )
    for (vi in seq_along(v_scaler)) {
      for (ji in seq_along(j_scaler)) {
        d <- calc_pct(arr[vi, ji, ], ctl)
        sens_grid_rows[[length(sens_grid_rows) + 1]] <- data.frame(CO2 = co2, Metric = met, Vcmax_scaler = v_scaler[vi], Jmax_scaler = j_scaler[ji], mean_pct_change = safe_mean(d), n_valid = sum(is.finite(d)))
      }
    }
  }
}
sens_effects <- do.call(rbind, sens_effect_rows)
sens_grid <- do.call(rbind, sens_grid_rows)
write_out_csv(sens_effects, "sensitivity_effects_co2_doy260.csv")
write_out_csv(sens_grid, "sensitivity_grid_all.csv")

for (key in unique(paste(sens_grid$CO2, sens_grid$Metric, sep = "|"))) {
  sp <- strsplit(key, "\\|")[[1]]
  sub <- sens_grid[sens_grid$CO2 == as.numeric(sp[1]) & sens_grid$Metric == sp[2], ]
  imax <- which.max(sub$mean_pct_change); imin <- which.min(sub$mean_pct_change)
  sens_grid_summary_rows[[length(sens_grid_summary_rows) + 1]] <- data.frame(
    CO2 = as.numeric(sp[1]), Metric = sp[2],
    min_mean_pct_change = sub$mean_pct_change[imin], min_Vcmax_scaler = sub$Vcmax_scaler[imin], min_Jmax_scaler = sub$Jmax_scaler[imin],
    max_mean_pct_change = sub$mean_pct_change[imax], max_Vcmax_scaler = sub$Vcmax_scaler[imax], max_Jmax_scaler = sub$Jmax_scaler[imax],
    V20J20_mean_pct_change = sens_effects$mean_pct_change[sens_effects$CO2 == as.numeric(sp[1]) & sens_effects$Metric == sp[2]]
  )
}
sens_grid_summary <- do.call(rbind, sens_grid_summary_rows)
write_out_csv(sens_grid_summary, "sensitivity_grid_summary.csv")

## Official Fig4 console-value reproduction check (CO2=800, V20J20 vs control)
fig4_ref <- read.csv(file.path(ref_dir, "official_fig4_console_values.csv"))
fig4_check <- merge(fig4_ref, sens_effects[sens_effects$CO2 == 800, c("Metric", "mean_pct_change")], by.x = "metric", by.y = "Metric")
fig4_check$recomputed_mean_pct_change <- fig4_check$mean_pct_change
fig4_check$abs_diff <- abs(fig4_check$recomputed_mean_pct_change - fig4_check$official_mean_pct_change)
fig4_check$within_1e_4 <- fig4_check$abs_diff < 1e-4
fig4_check$mean_pct_change <- NULL
write_out_csv(fig4_check, "sensitivity_official_fig4_check.csv")

## Bootstrap analysis (CO2=400)
boot_layers_path <- file.path(sens, "Sensitivity_run", "results_bootstrap", "results_layers_CO2_400_stage0_05_bootstrap_set1000.rds")
boot_daily_path <- file.path(sens, "Sensitivity_run", "results_bootstrap", "results_CO2_400_stage0_05_bootstrap_daily_StomaWS_allday_wholegrowingseason_newBSset1000.rds")
must_exist(boot_layers_path, basename(boot_layers_path)); must_exist(boot_daily_path, basename(boot_daily_path))
boot_layers <- readRDS(boot_layers_path)
boot_daily <- readRDS(boot_daily_path)

boot_layer_rows <- list()
layer_names <- c("An_sunlit", "An_shaded", "An_max_sunlit", "An_max_shaded", "Q_sunlit", "Q_shaded", "Qmax_sunlit", "Qmax_shaded", "An_weighted")
for (idx in 1:4) {
  ctl <- boot_layers[[idx]][1, 1, , ]; sen <- boot_layers[[idx]][2, 2, , ]
  ctl_m <- rowMeans(ctl, na.rm = TRUE); sen_m <- rowMeans(sen, na.rm = TRUE)
  pct <- calc_pct(sen_m, ctl_m)
  q <- quantile(pct, c(0.025, 0.975), na.rm = TRUE)
  boot_layer_rows[[length(boot_layer_rows) + 1]] <- data.frame(
    Metric = layer_names[idx], n_boot = sum(is.finite(pct)), mean_control = safe_mean(ctl_m), mean_V20J20 = safe_mean(sen_m),
    mean_pct_change = safe_mean(pct), sd_pct_change = safe_sd(pct), ci_low = q[[1]], ci_high = q[[2]], prob_positive = mean(pct > 0, na.rm = TRUE)
  )
}
boot_layer_df <- do.call(rbind, boot_layer_rows)
write_out_csv(boot_layer_df, "bootstrap_layer_assimilation_summary.csv")

final_from_matrix <- function(mat) apply(mat, 2, function(z) { z <- z[is.finite(z)]; if (length(z)) tail(z, 1) else NA_real_ })
max_from_matrix <- function(mat) apply(mat, 2, function(z) { z <- z[is.finite(z)]; if (length(z)) max(z) else NA_real_ })
pod_ctl <- final_from_matrix(boot_daily[[1]][1, 1, , ]); pod_sen <- final_from_matrix(boot_daily[[1]][2, 2, , ])
shoot_ctl <- final_from_matrix(boot_daily[[2]][1, 1, , ]); shoot_sen <- final_from_matrix(boot_daily[[2]][2, 2, , ])
lai_ctl <- max_from_matrix(boot_daily[[7]][1, 1, , ]); lai_sen <- max_from_matrix(boot_daily[[7]][2, 2, , ])

boot_summary <- list()
add_boot_summary <- function(name, ctl, sen) {
  pct <- calc_pct(sen, ctl)
  q <- quantile(pct, c(0.025, 0.975), na.rm = TRUE)
  data.frame(Metric = name, n_boot = sum(is.finite(pct)), mean_control = safe_mean(ctl), mean_V20J20 = safe_mean(sen), mean_pct_change = safe_mean(pct), sd_pct_change = safe_sd(pct), ci_low = q[[1]], ci_high = q[[2]], prob_positive = mean(pct > 0, na.rm = TRUE))
}
boot_summary[[1]] <- add_boot_summary("Final pod mass (Mg/ha)", pod_ctl, pod_sen)
boot_summary[[2]] <- add_boot_summary("Final shoot mass (Mg/ha)", shoot_ctl, shoot_sen)
boot_summary[[3]] <- add_boot_summary("Maximum LAI", lai_ctl, lai_sen)
boot_summary_df <- do.call(rbind, boot_summary)
write_out_csv(boot_summary_df, "bootstrap_yield_lai_summary.csv")
write_out_csv(data.frame(pct_change_final_pod_mass = calc_pct(pod_sen, pod_ctl), pct_change_max_LAI = calc_pct(lai_sen, lai_ctl)), "bootstrap_distributions.csv")

## ---------------------------------------------------------------------------
## 5. PDF reproduction comparison (optional, if repro_dir exists)
## ---------------------------------------------------------------------------
pdf_comp <- data.frame()
if (has_pdftools && dir.exists(repro_dir)) {
  pairs <- list(
    list(name = "Sensitivity_Fig1", official = file.path(sens, "Sensitivity_run", "results_figs", "Fig1.pdf"), reproduced = file.path(repro_dir, "sensitivity", "Sensitivity_run", "results_figs", "Fig1.pdf")),
    list(name = "Sensitivity_Fig2", official = file.path(sens, "Sensitivity_run", "results_figs", "Fig2.pdf"), reproduced = file.path(repro_dir, "sensitivity", "Sensitivity_run", "results_figs", "Fig2.pdf")),
    list(name = "Sensitivity_Fig4", official = file.path(sens, "Sensitivity_run", "results_figs", "Fig4.pdf"), reproduced = file.path(repro_dir, "sensitivity", "Sensitivity_run", "results_figs", "Fig4.pdf")),
    list(name = "ePhoto_FigS1", official = file.path(eph, "Reproduce_Figs_isP", "figures", "FigS1.pdf"), reproduced = file.path(repro_dir, "ephoto", "Reproduce_Figs_isP", "figures", "FigS1.pdf"))
  )
  rows <- list()
  for (p in pairs) {
    if (file.exists(p$official) && file.exists(p$reproduced)) {
      io <- tryCatch(pdf_info(p$official), error = function(e) NULL)
      ir <- tryCatch(pdf_info(p$reproduced), error = function(e) NULL)
      cor_val <- NA_real_; mae_val <- NA_real_
      if (!is.null(io) && !is.null(ir) && io$pages == ir$pages && io$pages >= 1) {
        a <- tryCatch(pdf_render_page(p$official, page = 1, dpi = 36, numeric = TRUE), error = function(e) NULL)
        b <- tryCatch(pdf_render_page(p$reproduced, page = 1, dpi = 36, numeric = TRUE), error = function(e) NULL)
        if (!is.null(a) && !is.null(b) && identical(dim(a), dim(b))) {
          ga <- (a[, , 1] + a[, , 2] + a[, , 3]) / 3
          gb <- (b[, , 1] + b[, , 2] + b[, , 3]) / 3
          cor_val <- cor(as.vector(ga), as.vector(gb))
          mae_val <- mean(abs(ga - gb))
        }
      }
      rows[[length(rows) + 1]] <- data.frame(
        artifact = p$name, official_bytes = file.size(p$official), reproduced_bytes = file.size(p$reproduced),
        official_pages = if (is.null(io)) NA_integer_ else io$pages, reproduced_pages = if (is.null(ir)) NA_integer_ else ir$pages,
        pixel_correlation_dpi36 = cor_val, pixel_MAE_dpi36 = mae_val,
        status = ifelse(!is.na(cor_val), "reproduced_and_compared", "reproduced_files_exist")
      )
    }
  }
  if (length(rows)) pdf_comp <- do.call(rbind, rows)
}
if (nrow(pdf_comp) > 0) write_out_csv(pdf_comp, "pdf_reproduction_comparison.csv")

## ---------------------------------------------------------------------------
## 6. Figures
## ---------------------------------------------------------------------------
## Figure 1: observed total aboveground biomass, ambient vs elevated CO2
p1 <- ggplot(obs_bio, aes(x = DOY, y = Total, colour = CO2, fill = CO2, group = interaction(Year, CO2))) +
  geom_errorbar(aes(ymin = pmax(0, Total - Total_sd), ymax = Total + Total_sd), width = 2.5, alpha = 0.28, linewidth = 0.35) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.8) +
  facet_wrap(~ Year, nrow = 2, scales = "free_x") +
  scale_colour_manual(values = pal_co2, labels = c(ambient = "Ambient CO2", elevated = "Elevated CO2")) +
  scale_fill_manual(values = pal_co2, labels = c(ambient = "Ambient CO2", elevated = "Elevated CO2")) +
  labs(title = "Observed SoyFACE aboveground biomass", subtitle = "Mean +/- SD by observed DOY; ambient vs elevated CO2", x = "Day of year (DOY)", y = "Aboveground biomass (Mg/ha)") + theme_pub
save_plot(p1, "01_observed_biomass_total.png", width = 8.5, height = 6.2)

## Figure 2: observed organs under ambient CO2
amb <- obs_bio[obs_bio$CO2 == "ambient", ]
org_long <- melt(amb[, c("Year", "DOY", "Leaf", "Stem", "Pod")], id.vars = c("Year", "DOY"), variable.name = "Organ", value.name = "Biomass")
sd_long <- melt(amb[, c("Year", "DOY", "Leaf_sd", "Stem_sd", "Pod_sd")], id.vars = c("Year", "DOY"), variable.name = "Organ", value.name = "SD")
org_long$SD <- sd_long$SD
org_long$Organ <- factor(as.character(org_long$Organ), levels = c("Leaf", "Stem", "Pod"))
p2 <- ggplot(org_long, aes(x = DOY, y = Biomass, colour = Organ, fill = Organ, group = Organ)) +
  geom_errorbar(aes(ymin = pmax(0, Biomass - SD), ymax = Biomass + SD), width = 2.5, alpha = 0.25, linewidth = 0.35) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.6) +
  facet_wrap(~ Year, nrow = 2, scales = "free_x") +
  scale_colour_manual(values = c(Leaf = "#117733", Stem = "#999933", Pod = "#882255")) +
  scale_fill_manual(values = c(Leaf = "#117733", Stem = "#999933", Pod = "#882255")) +
  labs(title = "Observed organ biomass under ambient CO2", subtitle = "SoyFACE means +/- SD for Leaf, Stem and Pod", x = "Day of year (DOY)", y = "Biomass (Mg/ha)") + theme_pub
save_plot(p2, "02_observed_organ_ambient.png", width = 8.5, height = 6.2)

## Figure 3: observed LAI
p3 <- ggplot(obs_lai, aes(x = DOY, y = LAI_mean, colour = CO2, fill = CO2, group = interaction(Year, CO2))) +
  geom_errorbar(aes(ymin = pmax(0, LAI_mean - LAI_std), ymax = LAI_mean + LAI_std), width = 2.5, alpha = 0.28, linewidth = 0.35) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.8) +
  facet_wrap(~ Year, nrow = 1) +
  scale_colour_manual(values = pal_co2, labels = c(ambient = "Ambient CO2", elevated = "Elevated CO2")) +
  scale_fill_manual(values = pal_co2, labels = c(ambient = "Ambient CO2", elevated = "Elevated CO2")) +
  labs(title = "Observed SoyFACE leaf area index (LAI)", subtitle = "Mean +/- SD; LAI records are available for 2004-2006", x = "Day of year (DOY)", y = "LAI (m2 m-2)") + theme_pub
save_plot(p3, "03_observed_lai.png", width = 8.5, height = 3.7)

## Figure 4: observed CO2 effect summary
co2_plot <- co2_eff[co2_eff$Organ %in% c("Leaf", "Stem", "Pod", "Total", "LAI"), ]
co2_plot$Organ <- factor(co2_plot$Organ, levels = c("Leaf", "Stem", "Pod", "Total", "LAI"))
p4 <- ggplot(co2_plot, aes(x = factor(Year), y = mean_pct_change, fill = Organ)) +
  geom_col(position = position_dodge(0.75), width = 0.7, colour = "#333333", linewidth = 0.2) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  facet_wrap(~ Organ, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = c(Leaf = "#117733", Stem = "#999933", Pod = "#882255", Total = "#332288", LAI = "#44AA99")) +
  labs(title = "Observed elevated-vs-ambient CO2 effect by year", subtitle = "Mean percentage difference across matched observation DOYs (descriptive; treatment means only)", x = "Year", y = "Mean difference (%)") + theme_pub + theme(legend.position = "none")
save_plot(p4, "04_observed_co2_effect.png", width = 8.0, height = 5.8)

## Figure 5: model-observation comparison (BioCro 372 ppm vs SoyFACE ambient)
obs_plot <- do.call(rbind, plot_obs_rows); sim_plot <- do.call(rbind, plot_sim_rows)
obs_plot$Organ <- factor(obs_plot$Organ, levels = c("Leaf", "Stem", "Shell", "Seed"))
sim_plot$Organ <- factor(sim_plot$Organ, levels = c("Leaf", "Stem", "Shell", "Seed"))
p5 <- ggplot() +
  geom_line(data = sim_plot, aes(x = DOY, y = value, colour = Organ, group = Organ), linewidth = 0.75) +
  geom_errorbar(data = obs_plot, aes(x = DOY, ymin = pmax(0, value - sd), ymax = value + sd, colour = Organ), width = 2.5, alpha = 0.25, linewidth = 0.35) +
  geom_point(data = obs_plot, aes(x = DOY, y = value, fill = Organ), shape = 21, size = 2.0, stroke = 0.7, colour = "white") +
  facet_wrap(~ Year, nrow = 2, scales = "free_x") +
  scale_colour_manual(values = c(Leaf = "#117733", Stem = "#999933", Shell = "#44AA99", Seed = "#882255")) +
  scale_fill_manual(values = c(Leaf = "#117733", Stem = "#999933", Shell = "#44AA99", Seed = "#882255")) +
  labs(title = "BioCro standalone (372 ppm) vs observed SoyFACE biomass", subtitle = "Lines: simulated; points/error bars: observed mean +/- SD (Seed = model Grain; Shell = Rep - Seed)", x = "Day of year (DOY)", y = "Biomass (Mg/ha)") + theme_pub
save_plot(p5, "05_model_vs_observation.png", width = 9.0, height = 6.6)

## Figure 6: model fit metrics (pooled)
fit_plot <- pooled_df[pooled_df$Organ != "LAI", ]
fit_plot$Organ <- factor(fit_plot$Organ, levels = c("Leaf", "Stem", "Shell", "Seed", "RepTotal", "TotalAbove"))
fit_long <- melt(fit_plot[, c("Organ", "RMSE", "MAE", "Bias", "R2")], id.vars = "Organ", variable.name = "Metric", value.name = "Value")
fit_long$Metric <- factor(as.character(fit_long$Metric), levels = c("RMSE", "MAE", "Bias", "R2"))
p6 <- ggplot(fit_long, aes(x = Organ, y = Value, fill = Organ)) +
  geom_col(width = 0.7, colour = "#333333", linewidth = 0.2) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = pal_organs[c("Leaf", "Stem", "Shell", "Seed", "RepTotal", "TotalAbove")]) +
  labs(title = "Model-observation fit across 2002, 2004, 2005 and 2006", subtitle = "BioCro standalone 372 ppm vs ambient SoyFACE observations; RMSE/MAE/Bias in Mg/ha, R2 dimensionless", x = "Organ", y = "Metric value") + theme_pub + theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "none")
save_plot(p6, "06_model_fit_metrics.png", width = 9.0, height = 4.2)

## Figure 7: ePhoto seed yield reproduction
yield_long <- rbind(
  data.frame(Year = ephoto_gain$Year, Scenario = "Wildtype (sf1)", Yield = ephoto_gain$seed_control_sf1),
  data.frame(Year = ephoto_gain$Year, Scenario = "PGK-PRK (sf2)", Yield = ephoto_gain$seed_sensitivity_sf2)
)
yield_long$Scenario <- factor(yield_long$Scenario, levels = c("Wildtype (sf1)", "PGK-PRK (sf2)"))
p7 <- ggplot(yield_long, aes(x = factor(Year), y = Yield, fill = Scenario)) +
  geom_col(position = position_dodge(0.75), width = 0.68, colour = "#333333", linewidth = 0.25) +
  geom_text(data = ephoto_gain, aes(x = factor(Year), y = pmax(seed_control_sf1, seed_sensitivity_sf2) + 0.18, label = sprintf("+%.2f%%", seed_gain_pct)), inherit.aes = FALSE, size = 3.2) +
  scale_fill_manual(values = c("Wildtype (sf1)" = "#332288", "PGK-PRK (sf2)" = "#882255")) +
  labs(title = "BioCro-ePhotosynthesis seed yield", subtitle = "Reconstruction from official daily RDS files; labels show sf2 vs sf1 percentage gain", x = "Year", y = "Seed yield (t/ha)") + theme_pub
save_plot(p7, "07_ephoto_seed_yield_reproduction.png", width = 7.4, height = 4.8)

## Figure 8: cumulative assimilation for 2006
p8 <- ggplot(compare_2006, aes(x = time, y = cum_assim, colour = Scenario)) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = c("Wildtype (sf1)" = "#332288", "PGK-PRK (sf2)" = "#882255")) +
  labs(title = "BioCro-ePhotosynthesis cumulative canopy assimilation (2006)", subtitle = "Control (sf1) vs PGK-PRK sensitivity scenario (sf2)", x = "Day of year (DOY)", y = "Cumulative canopy assimilation (t/ha)") + theme_pub
save_plot(p8, "08_ephoto_cumulative_assimilation_2006.png", width = 7.4, height = 4.8)

## Figure 9-10: sensitivity heatmaps at CO2 400 and 1000
make_heatmap <- function(co2_val) {
  sub <- sens_grid[sens_grid$CO2 == co2_val & sens_grid$Metric %in% c("Pod", "Shoot", "An_DailyMean", "LAI"), ]
  sub$Metric <- factor(sub$Metric, levels = c("Pod", "Shoot", "An_DailyMean", "LAI"), labels = c("Pod mass", "Shoot mass", "Daily mean An", "LAI"))
  lim <- max(abs(quantile(sub$mean_pct_change, c(0.02, 0.98), na.rm = TRUE)))
  if (!is.finite(lim) || lim == 0) lim <- 1
  ggplot(sub, aes(x = Vcmax_scaler, y = Jmax_scaler, fill = mean_pct_change)) +
    geom_tile() +
    geom_vline(xintercept = 1.0, linewidth = 0.35, linetype = "dashed") +
    geom_hline(yintercept = 1.0, linewidth = 0.35, linetype = "dashed") +
    facet_wrap(~ Metric, nrow = 2) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim, lim), oob = scales::squish, name = "% change") +
    labs(title = paste0("Vcmax x Jmax sensitivity at CO2 = ", co2_val, " ppm"), subtitle = "Mean percentage change vs Vcmax=Jmax=1.0 across 2006-2015 (DOY 260)", x = "Vcmax scaling factor", y = "Jmax scaling factor") + theme_pub
}
save_plot(make_heatmap(400), "09_sensitivity_heatmap_co2_400.png", width = 8.6, height = 6.6)
save_plot(make_heatmap(1000), "10_sensitivity_heatmap_co2_1000.png", width = 8.6, height = 6.6)

## Figure 11: V20J20 effect across CO2 levels
comp_metrics <- c("Pod", "Shoot", "An_DailyMax", "An_DailyMean", "LAI", "WUE")
comp_df <- sens_effects[sens_effects$Metric %in% comp_metrics, ]
comp_df$Metric <- factor(comp_df$Metric, levels = comp_metrics)
p11 <- ggplot(comp_df, aes(x = CO2, y = mean_pct_change, colour = Metric, group = Metric)) +
  geom_hline(yintercept = 0, linewidth = 0.3, linetype = "dashed") +
  geom_errorbar(aes(ymin = mean_pct_change - sd_pct_change, ymax = mean_pct_change + sd_pct_change), width = 12, alpha = 0.3) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  facet_wrap(~ Metric, scales = "free_y", nrow = 2) +
  scale_x_continuous(breaks = c(400, 600, 800, 1000)) +
  labs(title = "Vcmax +20% and Jmax +20% effect under four CO2 scenarios", subtitle = "Mean +/- SD of year-level percentage changes across 2006-2015 (DOY 260)", x = "Atmospheric CO2 (ppm)", y = "Mean percentage change (%)") + theme_pub + theme(legend.position = "none")
save_plot(p11, "11_sensitivity_co2_comparison.png", width = 8.8, height = 6.2)

## Figure 12: bootstrap uncertainty
boot_dist <- read.csv(file.path(data_dir, "bootstrap_distributions.csv"))
p12a <- ggplot(boot_dist, aes(x = pct_change_final_pod_mass)) +
  geom_histogram(bins = 35, fill = "#332288", alpha = 0.75, colour = "white") +
  geom_vline(xintercept = boot_summary_df$mean_pct_change[boot_summary_df$Metric == "Final pod mass (Mg/ha)"], colour = "#882255", linewidth = 0.8) +
  geom_vline(xintercept = c(boot_summary_df$ci_low[boot_summary_df$Metric == "Final pod mass (Mg/ha)"], boot_summary_df$ci_high[boot_summary_df$Metric == "Final pod mass (Mg/ha)"]), colour = "#882255", linetype = "dashed", linewidth = 0.6) +
  labs(title = "Bootstrap: final pod mass", subtitle = "Vcmax+20% & Jmax+20% vs control (CO2=400), 1000 resamples", x = "Percentage change (%)", y = "Count") + theme_pub
boot_layer_df$Metric <- factor(boot_layer_df$Metric, levels = c("An_sunlit", "An_shaded", "An_max_sunlit", "An_max_shaded"), labels = c("An sunlit", "An shaded", "An max sunlit", "An max shaded"))
p12b <- ggplot(boot_layer_df, aes(x = Metric, y = mean_pct_change, colour = Metric)) +
  geom_hline(yintercept = 0, linewidth = 0.3, linetype = "dashed") +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.18, linewidth = 0.7) +
  geom_point(size = 2.3) +
  labs(title = "Bootstrap: layer assimilation", subtitle = "Mean and 95% bootstrap interval (% change vs control)", x = "", y = "Percentage change (%)") + theme_pub + theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "none")
if (has_patchwork) {
  p12 <- p12a + p12b + plot_layout(nrow = 1, widths = c(1.05, 1))
  save_plot(p12, "12_bootstrap_uncertainty.png", width = 9.5, height = 4.4)
} else {
  save_plot(p12a, "12a_bootstrap_pod_mass.png", width = 7.0, height = 4.5)
  save_plot(p12b, "12b_bootstrap_layer_assimilation.png", width = 7.0, height = 4.5)
}

## Figure 13: PDF reproduction similarity
if (nrow(pdf_comp) > 0) {
  pdf_comp$label <- sub("_", " ", pdf_comp$artifact)
  p13 <- ggplot(pdf_comp, aes(x = label, y = pixel_correlation_dpi36, fill = label)) +
    geom_col(width = 0.65, colour = "#333333", linewidth = 0.2) +
    geom_hline(yintercept = 1, linewidth = 0.3, linetype = "dashed") +
    geom_text(aes(label = sprintf("r=%.3f\nMAE=%.4f", pixel_correlation_dpi36, pixel_MAE_dpi36)), vjust = -0.25, size = 3.1) +
    ylim(c(0, 1.18)) +
    labs(title = "Official-figure reproduction check (page 1, 36 dpi raster)", subtitle = "Pearson r and mean absolute pixel error between official and regenerated PDFs", x = "", y = "Raster correlation (r)") + theme_pub + theme(legend.position = "none")
  save_plot(p13, "13_reproduction_similarity.png", width = 7.8, height = 4.6)
}

## Figure 14: growing-season weather (SoyFACE example years)
p14a <- ggplot(weather_sbc_daily, aes(x = DOY, y = temp_mean, colour = factor(Year))) +
  geom_line(linewidth = 0.8) +
  labs(title = "Daily mean air temperature", x = "Day of year (DOY)", y = "Temperature (C)") + theme_pub
p14b <- ggplot(weather_sbc_daily, aes(x = DOY, y = cum_precip, colour = factor(Year))) +
  geom_line(linewidth = 0.8) +
  labs(title = "Cumulative growing-season precipitation", x = "Day of year (DOY)", y = "Cumulative precipitation") + theme_pub
if (has_patchwork) {
  save_plot(p14a + p14b + plot_layout(nrow = 1), "14_weather_growing_season.png", width = 9.4, height = 4.2)
} else {
  save_plot(p14a, "14a_weather_temperature.png", width = 6.4, height = 4.2)
  save_plot(p14b, "14b_weather_precipitation.png", width = 6.4, height = 4.2)
}

## ---------------------------------------------------------------------------
## 7. Summary JSON for report rendering
## ---------------------------------------------------------------------------
summary <- list(
  generated_at = as.character(Sys.time()),
  repo_root = repo_root,
  observed = list(
    biomass_rows = nrow(obs_bio), lai_rows = nrow(obs_lai),
    years = years,
    max_total_mean = max(summ_bio$max_Total), max_lai_mean = max(summ_lai$max_LAI_mean),
    co2_effect_mean_pct = as.list(tapply(co2_eff$mean_pct_change, co2_eff$Organ, mean, na.rm = TRUE))
  ),
  model_fit_pooled = split(pooled_df, pooled_df$Organ),
  official_weighted_cost = split(cost_summary, cost_summary$Set),
  ephoto = list(
    mean_seed_gain_pct = mean(ephoto_gain$seed_gain_pct),
    min_seed_gain_pct = min(ephoto_gain$seed_gain_pct), max_seed_gain_pct = max(ephoto_gain$seed_gain_pct),
    max_abs_yield_diff = max(c(ephoto_yield_check$abs_diff_sen, ephoto_yield_check$abs_diff_ctl))
  ),
  sensitivity = list(
    fig4_verified = all(fig4_check$within_1e_4),
    fig4_max_abs_diff = max(fig4_check$abs_diff),
    v20j20_co2_400 = sens_effects[sens_effects$CO2 == 400 & sens_effects$Metric %in% c("Pod", "Shoot", "An_DailyMean", "LAI", "WUE"), c("Metric", "mean_pct_change")],
    v20j20_co2_1000 = sens_effects[sens_effects$CO2 == 1000 & sens_effects$Metric %in% c("Pod", "Shoot", "An_DailyMean", "LAI", "WUE"), c("Metric", "mean_pct_change")]
  ),
  bootstrap = split(boot_summary_df, boot_summary_df$Metric),
  weather = split(weather_sbc_summary, weather_sbc_summary$Year),
  pdf_reproduction = if (nrow(pdf_comp) > 0) pdf_comp else NULL
)
write_json(summary, file.path(data_dir, "summary_metrics.json"), pretty = TRUE, auto_unbox = TRUE, digits = 6, na = "null")

cat("Analysis complete. Outputs written to:", out_dir, "\n")
cat("Figures:", length(list.files(fig_dir, pattern = "\\.png$")), "\n")
cat("CSV tables:", length(list.files(data_dir, pattern = "\\.csv$")), "\n")
