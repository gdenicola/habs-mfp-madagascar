################################################################################
# 05_sensitivity_analyses.R
#
# Sensitivity analyses reported in the Supplementary Information:
#   1. 5th-95th percentile odds contrasts for the marine terms (Results text)
#   2. Prior-month marine exposures                  (Supplementary Table S2)
#   3. Separate CSB1 and CSB2 models                 (Supplementary Table S3)
#   4. Seasonal adjustment, routine-only outcome     (Supplementary Table S4)
#      and district-level aggregation                (Supplementary Table S5)
#   5. Smooth chlorophyll-a term                     (Supplementary Figure S5)
#
# Run after 02_build_analysis_data.R. Reads data/derived/analysis_bundle.rds
# and data/derived/main_model.rds; never modifies them.
#
# Fitted models are cached in data/derived/sensitivity_fits/ and reused on the
# next run if the inputs and settings are unchanged. Delete that folder to
# refit everything.
################################################################################

if (!file.exists("habs-mfp-madagascar.Rproj") &&
    requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(file.path(dirname(rstudioapi::getActiveDocumentContext()$path), ".."))
}
source("scripts/00_setup.R")
check_inputs("analysis_bundle", "main_model")

suppressPackageStartupMessages({
  library(sf)
  library(mgcv)
  library(dplyr)
  library(ggplot2)
})

################################################################################
# 0. DATA AND HELPERS
################################################################################

cases_all <- sf::st_drop_geometry(readRDS(paths$analysis_bundle)$cases_with_all)
invisible(gc())
primary_fit <- readRDS(paths$main_model)
input_hashes <- tools::md5sum(c(paths$analysis_bundle, paths$main_model))

# Fit a binomial GAM, or reuse the cached fit if inputs and settings match.
fit_or_load <- function(name, formula, dat, knots = NULL) {
  path <- file.path(paths$sensitivity_fits, paste0(name, ".rds"))
  metadata <- list(inputs = input_hashes, model = name,
                   formula = paste(deparse(formula), collapse = " "),
                   knots = knots, rows = nrow(dat), events = sum(dat$icam_event))
  fit <- if (file.exists(path)) readRDS(path) else NULL
  if (!is.null(fit) && identical(fit$cache_metadata, metadata)) {
    cat("Reusing cached fit:", name, "\n")
  } else {
    cat("Fitting", name, "on", nrow(dat), "rows and", sum(dat$icam_event), "events.\n")
    fit <- mgcv::gam(formula, data = dat, family = binomial(link = "logit"),
                     method = "GCV.Cp", knots = knots)
    if (!isTRUE(fit$converged) || any(!is.finite(coef(fit)))) {
      stop("Model did not converge or has non-finite coefficients: ", name)
    }
    fit$cache_metadata <- metadata
    saveRDS(fit, path)
  }
  stopifnot(stats::nobs(fit) == nrow(dat),
            identical(as.numeric(fit$y), as.numeric(dat$icam_event)))
  fit
}

# Odds ratios for the two marine terms of a fitted model.
focal_terms <- function(fit, model_name, chlorophyll_term, sst_term,
                        clinic_months, event_clinic_months,
                        exposure_labels = c("Chlorophyll-a (per 10 mg/m3)",
                                            "SST (per 1 deg C)")) {
  coefficients <- summary(fit)$p.table
  terms <- c(chlorophyll_term, sst_term)
  if (!all(terms %in% rownames(coefficients))) {
    stop("Missing focal coefficients in ", model_name)
  }
  tab <- coefficients[terms, , drop = FALSE]
  beta <- tab[, "Estimate"]
  se <- tab[, "Std. Error"]
  data.frame(
    model = model_name,
    exposure = exposure_labels,
    beta = unname(beta),
    se = unname(se),
    odds_ratio = unname(exp(beta)),
    or_low_95 = unname(exp(beta - 1.96 * se)),
    or_high_95 = unname(exp(beta + 1.96 * se)),
    p_value = unname(tab[, "Pr(>|z|)"]),
    clinic_months = clinic_months,
    event_clinic_months = event_clinic_months
  )
}

save_table <- function(x, name) {
  path <- file.path(paths$tables, name)
  write.csv(x, path, row.names = FALSE)
  print(x, row.names = FALSE)
  cat("Saved:", path, "\n\n")
}

################################################################################
# 1. PERCENTILE CONTRASTS AND PRIOR-MONTH EXPOSURES
################################################################################

required <- c(
  "clinic_ID", "cAnnee", "cPeriode", "icam_event", "coastal", "time",
  "max_chla_10", "sea_surface_temp_centered", "wealth_index_5",
  "population_10k", "pop_density_1000", "fs_type", "temperature_2m",
  "precipitation"
)
missing <- setdiff(required, names(cases_all))
if (length(missing)) stop("Missing analysis columns: ", paste(missing, collapse = ", "))

# The previous value must belong to the same clinic and the immediately
# preceding calendar month.
d <- cases_all[required]
d$month_index <- as.integer(d$cAnnee) * 12L + as.integer(d$cPeriode)
if (anyNA(d$month_index)) stop("Missing or invalid clinic-month dates.")
if (anyDuplicated(d[c("clinic_ID", "month_index")])) {
  stop("Duplicate clinic-months; lag assignment would be ambiguous.")
}
d <- d[order(d$clinic_ID, d$month_index), ]
n <- nrow(d)
previous_month <- c(
  FALSE,
  as.character(d$clinic_ID[-1L]) == as.character(d$clinic_ID[-n]) &
    d$month_index[-1L] - d$month_index[-n] == 1L
)
d$lag_max_chla_10 <- c(NA_real_, d$max_chla_10[-n])
d$lag_sst_centered <- c(NA_real_, d$sea_surface_temp_centered[-n])
d$lag_max_chla_10[!previous_month] <- NA_real_
d$lag_sst_centered[!previous_month] <- NA_real_

primary_columns <- c(
  "icam_event", "coastal", "time", "max_chla_10",
  "sea_surface_temp_centered", "wealth_index_5", "population_10k",
  "pop_density_1000", "fs_type", "temperature_2m", "precipitation"
)
primary_sample <- d[complete.cases(d[primary_columns]), ]
if (nrow(primary_sample) != stats::nobs(primary_fit) ||
    sum(primary_sample$icam_event) != sum(primary_fit$y)) {
  stop("Could not reproduce the main model sample.")
}

# 1a. Odds contrasts across the 5th-95th percentile range among coastal
# clinic-months in the main model sample.
primary_terms <- summary(primary_fit)$p.table
percentile_contrast <- function(label, values, scale_unit, unit, term) {
  values <- values[primary_sample$coastal == 1 & is.finite(values)]
  limits <- stats::quantile(values, c(0.05, 0.95), names = FALSE, type = 7)
  beta <- primary_terms[term, "Estimate"]
  se <- primary_terms[term, "Std. Error"]
  multiplier <- diff(limits) / scale_unit
  data.frame(
    exposure = label,
    coastal_clinic_months = length(values),
    percentile = "5th-95th",
    lower_5th = unname(limits[1]),
    upper_95th = unname(limits[2]),
    range = unname(diff(limits)),
    unit = unit,
    log_odds_multiplier = unname(multiplier),
    odds_ratio = unname(exp(beta * multiplier)),
    or_low_95 = unname(exp((beta - 1.96 * se) * multiplier)),
    or_high_95 = unname(exp((beta + 1.96 * se) * multiplier)),
    p_value = unname(primary_terms[term, "Pr(>|z|)"]),
    stringsAsFactors = FALSE
  )
}
save_table(rbind(
  percentile_contrast("Chlorophyll-a", primary_sample$max_chla_10 * 10, 10, "mg/m3",
                      "I(coastal * max_chla_10)"),
  percentile_contrast("Sea surface temperature", primary_sample$sea_surface_temp_centered,
                      1, "deg C", "I(coastal * sea_surface_temp_centered)")
), "percentile_contrasts.csv")

# 1b. Prior-month exposures (Supplementary Table S2). The concurrent refit uses
# exactly the lag model's rows, separating exposure timing from sample changes.
model_columns <- c(primary_columns, "lag_max_chla_10", "lag_sst_centered")
same_sample <- d[previous_month & complete.cases(d[model_columns]), ]
if (!nrow(same_sample)) stop("No complete clinic-months with prior-month exposures.")

concurrent_fit <- fit_or_load(
  "lag_concurrent_same_sample",
  icam_event ~ coastal + I(coastal * max_chla_10) +
    s(time, bs = "ps", k = 20) + wealth_index_5 + population_10k +
    pop_density_1000 + fs_type + temperature_2m +
    s(precipitation, bs = "ps", k = 20) +
    I(coastal * sea_surface_temp_centered),
  same_sample
)
lagged_fit <- fit_or_load(
  "lag_prior_month",
  icam_event ~ coastal + I(coastal * lag_max_chla_10) +
    s(time, bs = "ps", k = 20) + wealth_index_5 + population_10k +
    pop_density_1000 + fs_type + temperature_2m +
    s(precipitation, bs = "ps", k = 20) +
    I(coastal * lag_sst_centered),
  same_sample
)

same_n <- nrow(same_sample)
same_events <- sum(same_sample$icam_event)
save_table(rbind(
  focal_terms(primary_fit, "primary_full_sample", "I(coastal * max_chla_10)",
              "I(coastal * sea_surface_temp_centered)",
              stats::nobs(primary_fit), sum(primary_fit$y)),
  focal_terms(concurrent_fit, "concurrent_same_sample", "I(coastal * max_chla_10)",
              "I(coastal * sea_surface_temp_centered)", same_n, same_events),
  focal_terms(lagged_fit, "one_month_lag_same_sample", "I(coastal * lag_max_chla_10)",
              "I(coastal * lag_sst_centered)", same_n, same_events)
), "table_s2_prior_month_exposures.csv")

################################################################################
# 2. CLINIC TYPE (Supplementary Table S3)
################################################################################

# Clinic type is omitted from each subgroup formula because it is constant.
fit_clinic_type <- function(clinic_type) {
  subgroup <- primary_sample[as.character(primary_sample$fs_type) == clinic_type, ]
  if (nrow(subgroup) < 100L || sum(subgroup$icam_event) < 20L) {
    stop("Too few observations or events for ", clinic_type)
  }
  fit <- fit_or_load(
    paste0("clinic_type_", tolower(clinic_type)),
    icam_event ~ coastal + I(coastal * max_chla_10) +
      s(time, bs = "ps", k = 20) + wealth_index_5 + population_10k +
      pop_density_1000 + temperature_2m +
      s(precipitation, bs = "ps", k = 20) +
      I(coastal * sea_surface_temp_centered),
    subgroup
  )
  focal_terms(fit, paste0(tolower(clinic_type), "_only"), "I(coastal * max_chla_10)",
              "I(coastal * sea_surface_temp_centered)",
              nrow(subgroup), sum(subgroup$icam_event))
}

save_table(rbind(
  focal_terms(primary_fit, "primary_full_sample", "I(coastal * max_chla_10)",
              "I(coastal * sea_surface_temp_centered)",
              stats::nobs(primary_fit), sum(primary_fit$y)),
  fit_clinic_type("CSB1"),
  fit_clinic_type("CSB2")
), "table_s3_clinic_type.csv")

rm(d, same_sample, concurrent_fit, lagged_fit)
invisible(gc())

################################################################################
# 3. SEASONALITY, ROUTINE-ONLY OUTCOME, DISTRICT LEVEL (Tables S4 and S5)
################################################################################

local({
  clinic_formula <- as.formula(primary_fit$call$formula, env = environment())
  primary_variables <- all.vars(clinic_formula)
  extra_variables <- c("clinic_ID", "dist_uid", "cAnnee", "cPeriode",
                       "clinic_icam_event", "population", "area_km2",
                       "wealth_index", "icam_total_augmented")
  stopifnot(all(c(primary_variables, extra_variables) %in% names(cases_all)))
  stopifnot(!anyNA(cases_all[c("clinic_ID", "dist_uid", "cAnnee", "cPeriode")]))
  stopifnot(!anyDuplicated(cases_all[c("clinic_ID", "cAnnee", "cPeriode")]))
  primary_rows <- complete.cases(cases_all[primary_variables])
  d <- cases_all[primary_rows, unique(c(primary_variables, extra_variables)), drop = FALSE]
  stopifnot(nrow(d) == stats::nobs(primary_fit),
            identical(as.numeric(d$icam_event), as.numeric(primary_fit$y)))
  stopifnot(all(d$cPeriode %in% 1:12), all(d$clinic_icam_event %in% c(0, 1)))
  stopifnot(all(d$icam_event >= d$clinic_icam_event))

  extract_marine <- function(fit, label, unit, dat) {
    tab <- summary(fit)$p.table[c("I(coastal * max_chla_10)",
                                  "I(coastal * sea_surface_temp_centered)"), , drop = FALSE]
    stopifnot(all(is.finite(tab)))
    data.frame(model = label, analysis_unit = unit,
               observations = nrow(dat), events = sum(dat$icam_event),
               locations = dplyr::n_distinct(if (unit == "Clinic-month") dat$clinic_ID else dat$dist_uid),
               exposure = c("Chlorophyll-a (per 10 mg/m3)", "SST (per 1 deg C)"),
               beta = unname(tab[, "Estimate"]), se = unname(tab[, "Std. Error"]),
               odds_ratio = exp(unname(tab[, "Estimate"])),
               or_low_95 = exp(unname(tab[, "Estimate"] - 1.96 * tab[, "Std. Error"])),
               or_high_95 = exp(unname(tab[, "Estimate"] + 1.96 * tab[, "Std. Error"])),
               p_value = unname(tab[, "Pr(>|z|)"]))
  }

  # Annual seasonality on top of the study-time P-spline. Half-month endpoints
  # keep December and January adjacent on the 12-month cycle.
  seasonal_formula <- update(clinic_formula, . ~ . + s(cPeriode, bs = "cc", k = 12))
  season_fit <- fit_or_load("seasonality_clinic", seasonal_formula, d,
                            knots = list(cPeriode = c(0.5, 12.5)))

  # Routine clinic records only: same rows and predictors, outcome without the
  # externally reported events.
  routine_d <- d
  routine_d$icam_event <- routine_d$clinic_icam_event
  cat("Event indicators removed in the routine-only outcome:",
      sum(d$icam_event != routine_d$icam_event), "\n")
  routine_fit <- fit_or_load("routine_only", clinic_formula, routine_d)

  # District level, reusing the healthshed exposure assignments. Population and
  # area are summed and wealth is population-weighted over each district's
  # healthsheds per year.
  roster <- d %>% distinct(clinic_ID, cAnnee, dist_uid, population, area_km2,
                           wealth_index)
  stopifnot(!anyDuplicated(roster[c("clinic_ID", "cAnnee")]),
            all(roster$population >= 0), all(roster$area_km2 > 0))
  district_year <- roster %>% group_by(dist_uid, cAnnee) %>% summarise(
    wealth_index = weighted.mean(wealth_index, population),
    roster_clinics = n(), population = sum(population), area_km2 = sum(area_km2),
    .groups = "drop"
  )
  # A district is coastal if at least one of its healthsheds is coastal.
  # Missing monthly marine summaries in such districts stay missing.
  district_status <- d %>% group_by(dist_uid) %>% summarise(
    coastal = as.integer(any(coastal == 1)), .groups = "drop"
  )
  max_or_na <- function(x) if (length(x) && any(is.finite(x))) max(x[is.finite(x)]) else NA_real_
  mean_or_na <- function(x) if (length(x) && any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
  district_panel <- d %>% group_by(dist_uid, cAnnee, cPeriode, time) %>% summarise(
    event_clinics = sum(icam_event), icam_event = as.integer(any(icam_event == 1)),
    reporting_clinics = n(),
    coastal_reporting_clinics = sum(coastal == 1),
    csb2_share = mean(as.character(fs_type) == "CSB2"),
    max_chla_10 = max_or_na(max_chla_10[coastal == 1]),
    sea_surface_temp_centered = mean_or_na(sea_surface_temp_centered[coastal == 1]),
    temperature_2m = weighted.mean(temperature_2m, area_km2),
    precipitation = weighted.mean(precipitation, area_km2), .groups = "drop"
  ) %>% left_join(district_year, by = c("dist_uid", "cAnnee")) %>%
    left_join(district_status, by = "dist_uid") %>% mutate(
      population_10k = population / 10000,
      pop_density_1000 = population / area_km2 / 1000,
      wealth_index_5 = wealth_index / 5,
      log_reporting_clinics = log(reporting_clinics),
      # Marine terms are zero inland (no imputation for coastal districts).
      max_chla_10 = if_else(coastal == 0, 0, max_chla_10),
      sea_surface_temp_centered = if_else(coastal == 0, 0, sea_surface_temp_centered)
    ) %>% arrange(dist_uid, cAnnee, cPeriode)
  stopifnot(sum(district_panel$event_clinics) == sum(d$icam_event),
            sum(district_panel$reporting_clinics) == nrow(d),
            all(district_panel$reporting_clinics <= district_panel$roster_clinics),
            !anyDuplicated(district_panel[c("dist_uid", "cAnnee", "cPeriode")]),
            all(district_panel$csb2_share >= 0 & district_panel$csb2_share <= 1))
  district_formula <- icam_event ~ coastal + I(coastal * max_chla_10) +
    s(time, bs = "ps", k = 20) + wealth_index_5 + population_10k +
    pop_density_1000 + csb2_share + log_reporting_clinics + temperature_2m +
    s(precipitation, bs = "ps", k = 20) + I(coastal * sea_surface_temp_centered)
  district_season_formula <- update(district_formula, . ~ . + s(cPeriode, bs = "cc", k = 12))
  district_panel$in_model <- complete.cases(district_panel[all.vars(district_formula)])
  stopifnot(identical(!district_panel$in_model,
                      district_panel$coastal == 1 &
                        (is.na(district_panel$max_chla_10) |
                           is.na(district_panel$sea_surface_temp_centered))))
  district_d <- district_panel[district_panel$in_model, ]
  district_fit <- fit_or_load("district", district_formula, district_d)
  district_season_fit <- fit_or_load("district_seasonality", district_season_formula,
                                     district_d, knots = list(cPeriode = c(0.5, 12.5)))

  save_table(bind_rows(
    extract_marine(primary_fit, "Primary clinic model", "Clinic-month", d),
    extract_marine(season_fit, "Clinic model with seasonality", "Clinic-month", d),
    extract_marine(routine_fit, "Routine clinic outcome only", "Clinic-month", routine_d),
    extract_marine(district_fit, "District model", "District-month", district_d),
    extract_marine(district_season_fit, "District model with seasonality", "District-month", district_d)
  ), "table_s4_s5_seasonal_routine_district.csv")

  fits <- list(primary = primary_fit, seasonality = season_fit, routine_only = routine_fit,
               district = district_fit, district_seasonality = district_season_fit)
  write.csv(bind_rows(lapply(names(fits), function(name) {
    fit <- fits[[name]]
    data.frame(model = name, observations = nobs(fit), events = sum(fit$y),
               converged = fit$converged, method = fit$method, family = fit$family$family,
               link = fit$family$link, rank = fit$rank, coefficients = length(coef(fit)),
               smoothing_convergence = if (is.null(fit$outer.info$conv)) "not recorded" else fit$outer.info$conv)
  })), file.path(paths$tables, "sensitivity_model_diagnostics.csv"), row.names = FALSE)
  write.csv(bind_rows(lapply(names(fits), function(name) {
    tab <- summary(fits[[name]])$s.table
    data.frame(model = name, term = rownames(tab), edf = tab[, "edf"],
               reference_df = tab[, "Ref.df"], statistic = tab[, "Chi.sq"],
               p_value = tab[, "p-value"], row.names = NULL)
  })), file.path(paths$tables, "sensitivity_smooth_terms.csv"), row.names = FALSE)

  save_table(data.frame(
    metric = c("primary_clinic_months", "primary_events", "routine_only_events",
               "external_only_event_indicators_removed", "districts", "coastal_districts",
               "district_months_before_marine_missingness", "district_event_months_before_missingness",
               "district_months_retained", "district_event_months_retained",
               "district_months_missing_coastal_marine_exposure", "event_months_excluded",
               "clinic_months_excluded_before_aggregation", "events_excluded_before_aggregation"),
    value = c(nrow(d), sum(d$icam_event), sum(routine_d$icam_event),
              sum(d$icam_event != routine_d$icam_event), nrow(district_status), sum(district_status$coastal),
              nrow(district_panel), sum(district_panel$icam_event), nrow(district_d), sum(district_d$icam_event),
              sum(!district_panel$in_model), sum(district_panel$icam_event[!district_panel$in_model]),
              sum(!primary_rows), sum(cases_all$icam_event[!primary_rows]))
  ), "district_sample_audit.csv")

  # The district panel contains event data, so it stays with the derived data.
  write.csv(district_panel, "data/derived/district_month_panel.csv", row.names = FALSE)
})

################################################################################
# 4. SMOOTH CHLOROPHYLL-A (Supplementary Figure S5)
################################################################################

# Main model with a smooth coastal chlorophyll-a term. With by = coastal the
# smooth is uncentered and replaces both the coastal main effect and the linear
# chlorophyll-a term, so it is comparable with coastal + chlorophyll-a in the
# main model (log odds, SST at its mean).
local({
  primary_formula <- as.formula(primary_fit$call$formula, env = environment())
  primary_variables <- all.vars(primary_formula)
  d <- cases_all[complete.cases(cases_all[primary_variables]),
                 unique(c(primary_variables, "max_chla")), drop = FALSE]
  stopifnot(nrow(d) == stats::nobs(primary_fit),
            identical(as.numeric(d$icam_event), as.numeric(primary_fit$y)),
            is.numeric(d$coastal), all(d$coastal %in% c(0, 1)))

  smooth_formula <- update(
    primary_formula,
    . ~ . - coastal - I(coastal * max_chla_10) +
      s(max_chla_10, by = coastal, bs = "ps", k = 20)
  )
  smooth_fit <- fit_or_load("chla_smooth", smooth_formula, d)

  # Curve over the central 98% of coastal chlorophyll-a values.
  coastal_chla <- d$max_chla_10[d$coastal == 1]
  x_range <- as.numeric(quantile(coastal_chla, c(0.01, 0.99)))
  nd <- d[rep(1, 200), primary_variables, drop = FALSE]
  nd$coastal <- 1
  nd$max_chla_10 <- seq(x_range[1], x_range[2], length.out = 200)
  pred <- predict(smooth_fit, newdata = nd, type = "terms", se.fit = TRUE)
  term <- grep("max_chla_10", colnames(pred$fit), fixed = TRUE, value = TRUE)
  stopifnot(length(term) == 1)
  beta_linear <- unname(coef(primary_fit)["I(coastal * max_chla_10)"])
  alpha_coastal <- unname(coef(primary_fit)["coastal"])
  stopifnot(is.finite(beta_linear), is.finite(alpha_coastal))
  curve_df <- data.frame(
    chla = nd$max_chla_10 * 10,
    fit = as.numeric(pred$fit[, term]),
    se = as.numeric(pred$se.fit[, term]),
    linear = alpha_coastal + beta_linear * nd$max_chla_10
  )
  curve_df$lower <- curve_df$fit - 1.96 * curve_df$se
  curve_df$upper <- curve_df$fit + 1.96 * curve_df$se

  s_tab <- summary(smooth_fit)$s.table
  smooth_row <- grep("max_chla_10", rownames(s_tab), fixed = TRUE)
  save_table(data.frame(
    term = rownames(s_tab)[smooth_row],
    edf = s_tab[smooth_row, "edf"],
    reference_df = s_tab[smooth_row, "Ref.df"],
    chi_sq = s_tab[smooth_row, "Chi.sq"],
    p_value = s_tab[smooth_row, "p-value"],
    ubre_smooth = smooth_fit$gcv.ubre,
    ubre_primary = primary_fit$gcv.ubre,
    aic_smooth = AIC(smooth_fit),
    aic_primary = AIC(primary_fit),
    linear_or_per_10 = exp(beta_linear),
    row.names = NULL
  ), "chla_smooth_summary.csv")
  write.csv(curve_df, file.path(paths$tables, "figure_s5_chla_smooth_curve.csv"),
            row.names = FALSE)

  p_s5 <- ggplot(curve_df, aes(x = chla)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2) +
    geom_line(aes(y = fit, color = "Smooth (95% CI)", linetype = "Smooth (95% CI)"),
              linewidth = 0.9) +
    geom_line(aes(y = linear, color = "Linear (main model)", linetype = "Linear (main model)"),
              linewidth = 0.7) +
    scale_color_manual(NULL, values = c("Smooth (95% CI)" = "black",
                                        "Linear (main model)" = "#1F78B4")) +
    scale_linetype_manual(NULL, values = c("Smooth (95% CI)" = "solid",
                                           "Linear (main model)" = "longdash")) +
    theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(size = 12, face = "bold"),
          legend.position = c(0.02, 0.98), legend.justification = c(0, 1),
          legend.key.width = unit(1.2, "cm"),
          legend.background = element_rect(fill = "white", color = NA)) +
    labs(title = "Coastal chlorophyll-a: smooth and linear fits",
         x = "Coastal chlorophyll-a (mg/m³)",
         y = "Coastal vs inland (log odds)")
  stem <- file.path(paths$supplementary, "figure_s5_chla_smooth")
  ggsave(paste0(stem, ".png"), p_s5, width = 6, height = 4.4, dpi = 500, bg = "white")
  ggsave(paste0(stem, ".pdf"), p_s5, width = 6, height = 4.4, device = "pdf", bg = "white")
  cat("Saved", paste0(stem, ".png/.pdf"), "\n")
})

cat("\nSensitivity analyses complete.\n")
