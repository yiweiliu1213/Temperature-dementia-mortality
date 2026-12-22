###### 04  Decomposition of projected changes ----
projection <- readRDS(file.path(output_dir, "Future_Multi_Scenario_Projection.rds"))

period_gcm <- copy(projection$period_gcm)

disease_types <- c("Dementia", "AD", "nonAD")
lag_dimensions <- 13L
temperature_components <- c("total", "heat", "cold")
climate_scenarios <- c("ssp126", "ssp245", "ssp370", "ssp585")
future_periods <- paste0(seq(2020, 2090, by = 10), "s")
state_names <- c("C0P0A0", "C0P0A1", "C0P1A0", "C0P1A1", "C1P0A0", "C1P0A1", "C1P1A0", "C1P1A1")

###### Eight driver combinations by decade ----
period_gcm <- period_gcm[period %in% future_periods]

decomposition_gcm <- dcast(
  period_gcm,
  disease_type + max_lag + lag_period + temperature_component +
    climate_scenario + gcm + period ~ state,
  value.var = "AN"
)

stopifnot(
  nrow(decomposition_gcm) ==
    length(disease_types) * length(lag_dimensions) *
      length(temperature_components) * length(climate_scenarios) *
      9L * length(future_periods),
  all(state_names %in% names(decomposition_gcm)),
  !anyNA(decomposition_gcm[, ..state_names])
)

###### Marginal contributions averaged over six orders ----
decomposition_gcm[, Climate_contribution := (
  2 * (C1P0A0 - C0P0A0) +
    (C1P1A0 - C0P1A0) +
    (C1P0A1 - C0P0A1) +
    2 * (C1P1A1 - C0P1A1)
) / 6]

decomposition_gcm[, Population_contribution := (
  2 * (C0P1A0 - C0P0A0) +
    (C1P1A0 - C1P0A0) +
    (C0P1A1 - C0P0A1) +
    2 * (C1P1A1 - C1P0A1)
) / 6]

decomposition_gcm[, Age_contribution := (
  2 * (C0P0A1 - C0P0A0) +
    (C1P0A1 - C1P0A0) +
    (C0P1A1 - C0P1A0) +
    2 * (C1P1A1 - C1P1A0)
) / 6]

decomposition_gcm[, AN_change := C1P1A1 - C0P0A0]
decomposition_gcm[, contribution_sum_AN :=
  Climate_contribution + Population_contribution + Age_contribution]

###### Ensemble summaries ----
decomposition <- decomposition_gcm[, .(
  number_of_GCMs = uniqueN(gcm),
  AN_change = mean(AN_change),
  AN_change_lower_95_UI = quantile(AN_change, 0.025, names = FALSE),
  AN_change_upper_95_UI = quantile(AN_change, 0.975, names = FALSE),
  Climate_contribution = mean(Climate_contribution),
  Climate_contribution_lower_95_UI = quantile(Climate_contribution, 0.025, names = FALSE),
  Climate_contribution_upper_95_UI = quantile(Climate_contribution, 0.975, names = FALSE),
  Population_contribution = mean(Population_contribution),
  Population_contribution_lower_95_UI = quantile(Population_contribution, 0.025, names = FALSE),
  Population_contribution_upper_95_UI = quantile(Population_contribution, 0.975, names = FALSE),
  Age_contribution = mean(Age_contribution),
  Age_contribution_lower_95_UI = quantile(Age_contribution, 0.025, names = FALSE),
  Age_contribution_upper_95_UI = quantile(Age_contribution, 0.975, names = FALSE)
), by = .(disease_type, max_lag, lag_period, temperature_component, climate_scenario, period)]

decomposition[, climate_scenario_label := fcase(
  climate_scenario == "ssp126", "SSP1-2.6",
  climate_scenario == "ssp245", "SSP2-4.5",
  climate_scenario == "ssp370", "SSP3-7.0",
  climate_scenario == "ssp585", "SSP5-8.5"
)]

decomposition[, disease_label := fcase(
  disease_type == "Dementia", "Dementia",
  disease_type == "AD", "Alzheimer's disease",
  disease_type == "nonAD", "Non-Alzheimer dementia"
)]

decomposition[, contribution_sum_AN :=
  Climate_contribution + Population_contribution + Age_contribution]

###### Absolute and percentage contributions ----
driver_results <- rbind(
  decomposition[, .(
    disease_type,
    disease_label,
    max_lag,
    lag_period,
    temperature_component,
    climate_scenario,
    climate_scenario_label,
    period,
    driver = "Climate",
    driver_label = "Climate change",
    number_of_GCMs,
    AN_change,
    AN_change_lower_95_UI,
    AN_change_upper_95_UI,
    contribution_AN = Climate_contribution,
    contribution_AN_lower_95_UI = Climate_contribution_lower_95_UI,
    contribution_AN_upper_95_UI = Climate_contribution_upper_95_UI,
    contribution_sum_AN
  )],
  decomposition[, .(
    disease_type,
    disease_label,
    max_lag,
    lag_period,
    temperature_component,
    climate_scenario,
    climate_scenario_label,
    period,
    driver = "Population",
    driver_label = "Population size change",
    number_of_GCMs,
    AN_change,
    AN_change_lower_95_UI,
    AN_change_upper_95_UI,
    contribution_AN = Population_contribution,
    contribution_AN_lower_95_UI = Population_contribution_lower_95_UI,
    contribution_AN_upper_95_UI = Population_contribution_upper_95_UI,
    contribution_sum_AN
  )],
  decomposition[, .(
    disease_type,
    disease_label,
    max_lag,
    lag_period,
    temperature_component,
    climate_scenario,
    climate_scenario_label,
    period,
    driver = "Age",
    driver_label = "Population age structure change",
    number_of_GCMs,
    AN_change,
    AN_change_lower_95_UI,
    AN_change_upper_95_UI,
    contribution_AN = Age_contribution,
    contribution_AN_lower_95_UI = Age_contribution_lower_95_UI,
    contribution_AN_upper_95_UI = Age_contribution_upper_95_UI,
    contribution_sum_AN
  )]
)

driver_results[abs(AN_change) > .Machine$double.eps,
               contribution_rate := 100 * contribution_AN / AN_change]

driver_results[, disease_order := match(disease_type, disease_types)]
driver_results[, lag_order := match(max_lag, lag_dimensions)]
driver_results[, component_order := match(temperature_component, temperature_components)]
driver_results[, climate_order := match(climate_scenario, climate_scenarios)]
driver_results[, period_order := match(period, future_periods)]
driver_results[, driver_order := match(driver, c("Climate", "Population", "Age"))]

setorder(
  driver_results, disease_order, lag_order, component_order, climate_order, period_order,
  driver_order
)

driver_results[, c(
  "disease_order", "lag_order", "component_order", "climate_order", "period_order",
  "driver_order"
) := NULL]

###### Additivity checks ----
maximum_gcm_additivity_error <- decomposition_gcm[, max(abs(contribution_sum_AN - AN_change))]
maximum_summary_additivity_error <- decomposition[, max(abs(contribution_sum_AN - AN_change))]

component_additivity <- dcast(
  decomposition_gcm,
  disease_type + max_lag + climate_scenario + gcm + period ~
    temperature_component,
  value.var = c(
    "AN_change", "Climate_contribution", "Population_contribution", "Age_contribution"
  )
)

component_additivity[, AN_change_error :=
  AN_change_heat + AN_change_cold - AN_change_total]
component_additivity[, Climate_error :=
  Climate_contribution_heat + Climate_contribution_cold -
    Climate_contribution_total]
component_additivity[, Population_error :=
  Population_contribution_heat + Population_contribution_cold -
    Population_contribution_total]
component_additivity[, Age_error :=
  Age_contribution_heat + Age_contribution_cold -
    Age_contribution_total]

maximum_component_additivity_error <- component_additivity[, max(abs(c(
  AN_change_error, Climate_error, Population_error, Age_error
)))]

stopifnot(
  all(decomposition$number_of_GCMs == 9L),
  maximum_gcm_additivity_error < 1e-7,
  maximum_summary_additivity_error < 1e-7,
  maximum_component_additivity_error < 1e-7
)

###### Save driver contributions ----
fwrite(driver_results, file.path(output_dir, "Driver_Decomposition_Decadal.csv"), bom = TRUE)
