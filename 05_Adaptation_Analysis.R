###### 05  Heat adaptation ----
projection_file <- file.path(output_dir, "Future_Multi_Scenario_Projection.rds")

projection <- readRDS(projection_file)
period_gcm <- copy(projection$period_gcm)

###### Risk reductions from 2020 ----
target_lag <- 13L
source_state <- "C1P1A1"
adaptation_start_year <- 2020L
reduction_levels <- c(0, 10, 50, 90)
disease_types <- c("Dementia", "AD", "nonAD")
temperature_components <- c("total", "heat", "cold")
climate_scenarios <- c("ssp126", "ssp245", "ssp370", "ssp585")
decades <- paste0(seq(2010, 2090, by = 10), "s")

adaptation_labels <- c(
  `0` = "No adaptation",
  `10` = "10% heat-risk reduction",
  `50` = "50% heat-risk reduction",
  `90` = "90% heat-risk reduction"
)

###### Joint projection under the SSP2 population pathway ----
source_gcm <- period_gcm[
  max_lag == target_lag & state == source_state
]
source_gcm[, temperature_component := as.character(temperature_component)]
source_gcm[, period_start := as.integer(sub("s$", "", period))]

source_gcm <- source_gcm[, .(
  disease_type,
  max_lag,
  lag_period,
  temperature_component,
  climate_scenario,
  gcm,
  state,
  period,
  period_start,
  AN_no_adaptation = AN,
  AN_2010s
)]

stopifnot(
  nrow(source_gcm) ==
    length(disease_types) * length(temperature_components) *
      length(climate_scenarios) * 9L * length(decades),
  setequal(source_gcm$disease_type, disease_types),
  setequal(source_gcm$temperature_component, temperature_components),
  setequal(source_gcm$climate_scenario, climate_scenarios),
  setequal(source_gcm$period, decades),
  uniqueN(source_gcm$gcm) == 9L,
  !anyNA(source_gcm),
  !anyDuplicated(source_gcm[, .(
    disease_type, temperature_component, climate_scenario, gcm, period
  )])
)

###### Heat burden without additional adaptation ----
heat_reference <- source_gcm[
  temperature_component == "heat",
  .(disease_type, climate_scenario, gcm, period, heat_AN_no_adaptation = AN_no_adaptation)
]

source_gcm <- merge(
  source_gcm,
  heat_reference,
  by = c("disease_type", "climate_scenario", "gcm", "period"),
  all.x = TRUE,
  sort = FALSE
)

stopifnot(!anyNA(source_gcm$heat_AN_no_adaptation))

###### Attributable and avoided deaths within each climate model ----
adaptation_gcm <- rbindlist(lapply(reduction_levels, function(reduction) {
  result <- copy(source_gcm)

  result[, reduction_percent := reduction]
  result[, adaptation_scenario := if (reduction == 0) {
    "no_adaptation"
  } else {
    paste0("heat_risk_reduction_", reduction)
  }]
  result[, adaptation_label := unname(adaptation_labels[as.character(reduction)])]
  result[, phi_target := 1 - reduction / 100]
  result[, phi_applied := fifelse(period_start >= adaptation_start_year, phi_target, 1)]

  result[, Avoided_deaths := fifelse(
    temperature_component == "cold",
    0,
    heat_AN_no_adaptation * (1 - phi_applied)
  )]
  result[, AN := AN_no_adaptation - Avoided_deaths]
  result[, AN_change := AN - AN_2010s]
  result[, relative_to_2010s_percent := 100 * AN / AN_2010s]
  result[, avoided_fraction_percent :=
    100 * Avoided_deaths / AN_no_adaptation]

  result
}), use.names = TRUE)

adaptation_gcm[, disease_order := match(disease_type, disease_types)]
adaptation_gcm[, component_order := match(temperature_component, temperature_components)]
adaptation_gcm[, climate_order := match(climate_scenario, climate_scenarios)]
adaptation_gcm[, adaptation_order := match(reduction_percent, reduction_levels)]
adaptation_gcm[, period_order := match(period, decades)]

setorder(
  adaptation_gcm, disease_order, component_order, climate_order, adaptation_order, period_order,
  gcm
)

adaptation_gcm[, c(
  "disease_order", "component_order", "climate_order", "adaptation_order", "period_order"
) := NULL]

###### Ensemble estimates and uncertainty intervals ----
adaptation_period <- adaptation_gcm[, .(
  number_of_GCMs = uniqueN(gcm),
  AN = mean(AN),
  AN_lower_95_UI = quantile(AN, 0.025, names = FALSE, type = 7),
  AN_upper_95_UI = quantile(AN, 0.975, names = FALSE, type = 7),
  AN_no_adaptation = mean(AN_no_adaptation),
  AN_no_adaptation_lower_95_UI = quantile(AN_no_adaptation, 0.025, names = FALSE, type = 7),
  AN_no_adaptation_upper_95_UI = quantile(AN_no_adaptation, 0.975, names = FALSE, type = 7),
  AN_2010s = mean(AN_2010s),
  Avoided_deaths = mean(Avoided_deaths),
  Avoided_deaths_lower_95_UI = quantile(Avoided_deaths, 0.025, names = FALSE, type = 7),
  Avoided_deaths_upper_95_UI = quantile(Avoided_deaths, 0.975, names = FALSE, type = 7),
  AN_change = mean(AN_change),
  AN_change_lower_95_UI = quantile(AN_change, 0.025, names = FALSE, type = 7),
  AN_change_upper_95_UI = quantile(AN_change, 0.975, names = FALSE, type = 7),
  relative_to_2010s_percent = mean(relative_to_2010s_percent),
  relative_to_2010s_lower_95_UI = quantile(
    relative_to_2010s_percent,
    0.025,
    names = FALSE,
    type = 7
  ),
  relative_to_2010s_upper_95_UI = quantile(
    relative_to_2010s_percent,
    0.975,
    names = FALSE,
    type = 7
  ),
  avoided_fraction_percent = mean(avoided_fraction_percent)
), by = .(
  disease_type, max_lag, lag_period, temperature_component, climate_scenario, state, period,
  period_start, reduction_percent, adaptation_scenario, adaptation_label, phi_target,
  phi_applied
)]

adaptation_period[, climate_scenario_label := fcase(
  climate_scenario == "ssp126", "SSP1-2.6",
  climate_scenario == "ssp245", "SSP2-4.5",
  climate_scenario == "ssp370", "SSP3-7.0",
  climate_scenario == "ssp585", "SSP5-8.5"
)]

adaptation_period[, disease_label := fcase(
  disease_type == "Dementia", "Dementia",
  disease_type == "AD", "Alzheimer's disease",
  disease_type == "nonAD", "Non-Alzheimer dementia"
)]

adaptation_period[, disease_order := match(disease_type, disease_types)]
adaptation_period[, component_order := match(temperature_component, temperature_components)]
adaptation_period[, climate_order := match(climate_scenario, climate_scenarios)]
adaptation_period[, adaptation_order := match(reduction_percent, reduction_levels)]
adaptation_period[, period_order := match(period, decades)]

setorder(
  adaptation_period, disease_order, component_order, climate_order, adaptation_order,
  period_order
)

adaptation_period[, c(
  "disease_order", "component_order", "climate_order", "adaptation_order", "period_order"
) := NULL]

setcolorder(adaptation_period, c(
  "disease_type", "disease_label", "max_lag", "lag_period", "temperature_component",
  "climate_scenario", "climate_scenario_label", "state", "period", "period_start",
  "reduction_percent", "adaptation_scenario", "adaptation_label", "phi_target", "phi_applied",
  "number_of_GCMs", "AN", "AN_lower_95_UI", "AN_upper_95_UI", "AN_no_adaptation",
  "AN_no_adaptation_lower_95_UI", "AN_no_adaptation_upper_95_UI", "AN_2010s", "Avoided_deaths",
  "Avoided_deaths_lower_95_UI", "Avoided_deaths_upper_95_UI", "AN_change",
  "AN_change_lower_95_UI", "AN_change_upper_95_UI", "relative_to_2010s_percent",
  "relative_to_2010s_lower_95_UI", "relative_to_2010s_upper_95_UI", "avoided_fraction_percent"
))

###### Component and adaptation checks ----
component_check <- dcast(
  adaptation_gcm,
  disease_type + climate_scenario + gcm + period +
    reduction_percent ~ temperature_component,
  value.var = c("AN", "Avoided_deaths")
)

component_check[, AN_additivity_error := AN_heat + AN_cold - AN_total]
component_check[, avoided_deaths_error :=
  Avoided_deaths_heat - Avoided_deaths_total]

maximum_component_additivity_error <- component_check[, max(abs(AN_additivity_error))]
maximum_avoided_deaths_error <- component_check[, max(abs(avoided_deaths_error))]
maximum_no_adaptation_error <- adaptation_gcm[
  reduction_percent == 0,
  max(abs(AN - AN_no_adaptation))
]
maximum_cold_adaptation_error <- adaptation_gcm[
  temperature_component == "cold",
  max(abs(AN - AN_no_adaptation))
]
maximum_heat_scaling_error <- adaptation_gcm[
  temperature_component == "heat",
  max(abs(AN - phi_applied * AN_no_adaptation))
]
maximum_2010s_avoided_deaths <- adaptation_gcm[
  period == "2010s",
  max(abs(Avoided_deaths))
]
maximum_2010s_relative_error <- adaptation_gcm[
  period == "2010s",
  max(abs(relative_to_2010s_percent - 100))
]

monotonicity_check <- adaptation_gcm[
  temperature_component %in% c("total", "heat") &
    period_start >= adaptation_start_year
][order(
  disease_type, temperature_component, climate_scenario, gcm, period_start, reduction_percent
), .(maximum_increase_with_stronger_adaptation = max(diff(AN))), by = .(
  disease_type, temperature_component, climate_scenario, gcm, period
)]

maximum_monotonicity_error <- monotonicity_check[, max(maximum_increase_with_stronger_adaptation)]

stopifnot(
  nrow(adaptation_gcm) ==
    length(disease_types) * length(temperature_components) *
      length(climate_scenarios) * 9L * length(decades) *
      length(reduction_levels),
  nrow(adaptation_period) ==
    length(disease_types) * length(temperature_components) *
      length(climate_scenarios) * length(decades) *
      length(reduction_levels),
  all(adaptation_period$number_of_GCMs == 9L),
  !anyNA(adaptation_gcm),
  !anyNA(adaptation_period),
  maximum_component_additivity_error < 1e-7,
  maximum_avoided_deaths_error < 1e-7,
  maximum_no_adaptation_error < 1e-7,
  maximum_cold_adaptation_error < 1e-7,
  maximum_heat_scaling_error < 1e-7,
  maximum_2010s_avoided_deaths < 1e-7,
  maximum_2010s_relative_error < 1e-7,
  maximum_monotonicity_error < 1e-7
)

###### Save heat-adaptation estimates ----
fwrite(adaptation_period, file.path(output_dir, "Adaptation_Decadal_Lag0-13.csv"), bom = TRUE)
