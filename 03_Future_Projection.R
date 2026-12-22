###### 03  Climate and demographic projections ----
models <- readRDS(file.path(output_dir, "Exposure_Response_Lag_Models.rds"))

rates <- fread(
  file.path(data_dir, "baseline_mortality_SSP2_2014_2024.csv"),
  colClasses = list(character = "county_code")
)

population <- fread(
  file.path(data_dir, "population_2010_2100.csv"),
  colClasses = list(character = "county_code")
)
population <- population[population_path == "SSP2"]

###### Scenario definitions ----
disease_types <- c("Dementia", "AD", "nonAD")
lag_dimensions <- 13L
temperature_components <- c("total", "heat", "cold")
climate_scenarios <- c("ssp126", "ssp245", "ssp370", "ssp585")
state_names <- c("C0P0A0", "C0P0A1", "C0P1A0", "C0P1A1", "C1P0A0", "C1P0A1", "C1P1A0", "C1P1A1")
decades <- paste0(seq(2010, 2090, by = 10), "s")

stopifnot(
  nrow(rates) == n_counties,
  !anyDuplicated(rates$county_code),
  all(population$population_total > 0),
  all(population$population_75plus >= 0),
  all(population$population_75plus <= population$population_total),
  nrow(population) == n_counties * 91L,
  uniqueN(population$county_code) == n_counties,
  setequal(population$county_code, rates$county_code),
  all(population$year %in% 2010:2100),
  !population[, anyDuplicated(.SD), .SDcols = c("county_code", "year")]
)

rate_columns <- c(
  "DE_under75", "DE_75plus",
  "AD_under75", "AD_75plus",
  "nonAD_under75", "nonAD_75plus"
)
stopifnot(all(is.finite(as.matrix(rates[, ..rate_columns]))), all(rates[, ..rate_columns] >= 0))
stopifnot(all(abs(rates$DE_under75 - rates$AD_under75 - rates$nonAD_under75) < 1e-15))
stopifnot(all(abs(rates$DE_75plus - rates$AD_75plus - rates$nonAD_75plus) < 1e-15))

###### Reference population and age structure, 2010-2019 ----
baseline <- population[year %in% 2010:2019, .(
  population_P0 = mean(population_total),
  share_A0 = sum(population_75plus) / sum(population_total)
), by = county_code]

demography <- population[, .(
  county_code,
  county_name,
  year,
  population_P1 = population_total,
  share_A1 = population_75plus / population_total
)]
demography <- merge(demography, baseline, by = "county_code", all.x = TRUE, sort = FALSE)

###### Age-specific mortality rates, 2014-2024 ----
mortality <- rbind(
  rates[, .(
    county_code,
    disease_type = "Dementia",
    rate_under75 = DE_under75,
    rate_75plus = DE_75plus
  )],
  rates[, .(
    county_code,
    disease_type = "AD",
    rate_under75 = AD_under75,
    rate_75plus = AD_75plus
  )],
  rates[, .(
    county_code,
    disease_type = "nonAD",
    rate_under75 = nonAD_under75,
    rate_75plus = nonAD_75plus
  )]
)

demography <- merge(
  demography,
  mortality,
  by = "county_code",
  all.x = TRUE,
  allow.cartesian = TRUE,
  sort = FALSE
)

demography[, daily_rate_under75 := rate_under75 / 365]
demography[, daily_rate_75plus := rate_75plus / 365]

###### Daily deaths by population size (P) and age structure (A) ----
demography[, deaths_P0A0 :=
  population_P0 * (1 - share_A0) * daily_rate_under75 +
  population_P0 * share_A0 * daily_rate_75plus]

demography[, deaths_P0A1 :=
  population_P0 * (1 - share_A1) * daily_rate_under75 +
  population_P0 * share_A1 * daily_rate_75plus]

demography[, deaths_P1A0 :=
  population_P1 * (1 - share_A0) * daily_rate_under75 +
  population_P1 * share_A0 * daily_rate_75plus]

demography[, deaths_P1A1 :=
  population_P1 * (1 - share_A1) * daily_rate_under75 +
  population_P1 * share_A1 * daily_rate_75plus]

stopifnot(
  nrow(demography) == n_counties * 91L * length(disease_types),
  !anyNA(demography),
  !anyDuplicated(demography[, .(county_code, disease_type, year)])
)

###### Annual excess risk relative to the MMT ----
annual_excess <- function(temperature, year, model) {
  basis <- onebasis(
    temperature,
    fun = model$argvar$fun,
    knots = model$argvar$knots,
    Boundary.knots = model$argvar$Boundary.knots,
    intercept = model$argvar$intercept
  )

  reference <- onebasis(
    model$mmt,
    fun = model$argvar$fun,
    knots = model$argvar$knots,
    Boundary.knots = model$argvar$Boundary.knots,
    intercept = model$argvar$intercept
  )

  basis <- sweep(basis, 2L, reference[1L, ], "-")
  excess <- expm1(as.numeric(basis %*% model$reduced_coef))

  daily <- data.table(year = year, temperature = temperature, excess = excess)

  annual <- daily[, .(
    total = sum(excess),
    heat = sum(fifelse(temperature > model$mmt, excess, 0)),
    cold = sum(fifelse(temperature < model$mmt, excess, 0))
  ), by = year]

  stopifnot(all(abs(annual$total - annual$heat - annual$cold) < 1e-8))
  annual
}

###### County projections by climate model ----
scenario_period_results <- vector("list", length(climate_scenarios))
names(scenario_period_results) <- climate_scenarios

for (scenario_index in seq_along(climate_scenarios)) {
  climate <- climate_scenarios[scenario_index]
  climate_file <- file.path(
    data_dir,
    paste0("CMIP6_Hempel_calibrated_", climate, "_list_by_county.rds")
  )
  climate_data <- readRDS(climate_file)

  stopifnot(length(climate_data) == n_counties, setequal(names(climate_data), rates$county_code))

  risk_list <- vector(
    "list",
    length(rates$county_code) * 9L *
      length(disease_types) * length(lag_dimensions)
  )
  result_index <- 0L

  for (county_index in seq_along(rates$county_code)) {
    county <- rates$county_code[county_index]
    weather <- as.data.table(climate_data[[county]])
    weather[, year := as.integer(format(as.Date(date), "%Y"))]
    weather <- weather[year %in% 2010:2100]
    stopifnot(identical(as.integer(as.Date(weather$date)), as.integer(calendar)))

    gcm_columns <- grep("^tmean_", names(weather), value = TRUE)
    if (county_index == 1L) model_names <- gcm_columns
    stopifnot(
      length(gcm_columns) == 9L,
      !anyDuplicated(gcm_columns), setequal(gcm_columns, model_names),
      all(vapply(weather[, ..gcm_columns], function(x) {
        all(is.finite(x))
      }, logical(1)))
    )

    for (gcm_column in gcm_columns) {
      temperature <- weather[[gcm_column]]
      gcm_name <- sub("^tmean_", "", gcm_column)

      for (disease in disease_types) {
        for (max_lag in lag_dimensions) {
          model <- models[[disease]][[paste0("lag0_", max_lag)]]
          annual <- annual_excess(temperature, weather$year, model)

          annual <- melt(
            annual,
            id.vars = "year",
            measure.vars = temperature_components,
            variable.name = "temperature_component",
            value.name = "excess_C1"
          )

          baseline_climate <- annual[year %in% 2010:2019, .(
            excess_C0 = mean(excess_C1)
          ), by = temperature_component]

          annual <- merge(
            annual,
            baseline_climate,
            by = "temperature_component",
            all.x = TRUE,
            sort = FALSE
          )

          annual[, `:=`(
            county_code = county,
            disease_type = disease,
            max_lag = max_lag,
            climate_scenario = climate,
            gcm = gcm_name
          )]

          result_index <- result_index + 1L
          risk_list[[result_index]] <- annual
        }
      }
    }

    if (county_index %% 10L == 0L || county_index == length(rates$county_code)) {
      message(climate, ": ", county_index, "/", length(rates$county_code), " counties completed")
    }
  }

  risk <- rbindlist(risk_list, use.names = TRUE)
  rm(risk_list, climate_data)
  gc(verbose = FALSE)

  expected_risk_rows <- n_counties * 9L * length(disease_types) *
    length(lag_dimensions) * 91L * length(temperature_components)

  stopifnot(nrow(risk) == expected_risk_rows, !anyNA(risk))

  analysis <- merge(
    risk,
    demography,
    by = c("county_code", "disease_type", "year"),
    all.x = TRUE,
    sort = FALSE
  )
  rm(risk)
  gc(verbose = FALSE)

  stopifnot(!anyNA(analysis))

  ###### Decadal totals for the eight driver combinations ----
  annual_states <- analysis[, .(
    C0P0A0 = sum(excess_C0 * deaths_P0A0),
    C0P0A1 = sum(excess_C0 * deaths_P0A1),
    C0P1A0 = sum(excess_C0 * deaths_P1A0),
    C0P1A1 = sum(excess_C0 * deaths_P1A1),
    C1P0A0 = sum(excess_C1 * deaths_P0A0),
    C1P0A1 = sum(excess_C1 * deaths_P0A1),
    C1P1A0 = sum(excess_C1 * deaths_P1A0),
    C1P1A1 = sum(excess_C1 * deaths_P1A1)
  ), by = .(disease_type, max_lag, temperature_component, climate_scenario, gcm, year)]

  rm(analysis)
  gc(verbose = FALSE)

  annual_states <- annual_states[year %in% 2010:2099]
  annual_states[, period := paste0(year %/% 10L * 10L, "s")]

  period_states <- annual_states[, lapply(.SD, sum), by = .(
    disease_type, max_lag, temperature_component, climate_scenario, gcm, period
  ), .SDcols = state_names]

  scenario_period_results[[scenario_index]] <- melt(
    period_states,
    id.vars = c(
      "disease_type", "max_lag", "temperature_component", "climate_scenario", "gcm", "period"
    ),
    measure.vars = state_names,
    variable.name = "state",
    value.name = "AN"
  )

  rm(annual_states, period_states)
  gc(verbose = FALSE)
  message(climate, " completed")
}

period_gcm <- rbindlist(scenario_period_results, use.names = TRUE)
rm(scenario_period_results)

period_gcm[, lag_period := paste0("Lag 0-", max_lag)]
period_gcm[, state := as.character(state)]

###### Within-model comparison with the 2010s ----
baseline_gcm <- period_gcm[period == "2010s", .(
  disease_type,
  max_lag,
  temperature_component,
  climate_scenario,
  gcm,
  state,
  AN_2010s = AN
)]

period_gcm <- merge(
  period_gcm,
  baseline_gcm,
  by = c("disease_type", "max_lag", "temperature_component", "climate_scenario", "gcm", "state"),
  all.x = TRUE,
  sort = FALSE
)

period_gcm[, relative_to_2010s_percent := 100 * AN / AN_2010s]

gcm_count_check <- period_gcm[, .(number_of_GCMs = uniqueN(gcm)), by = .(
  disease_type, max_lag, temperature_component, climate_scenario, state, period
)]

stopifnot(
  nrow(period_gcm) ==
    length(disease_types) * length(lag_dimensions) *
      length(temperature_components) * length(climate_scenarios) *
      9L * length(state_names) * length(decades),
  setequal(period_gcm$period, decades),
  all(gcm_count_check$number_of_GCMs == 9L),
  !anyNA(period_gcm),
  all(abs(period_gcm[period == "2010s"]$relative_to_2010s_percent - 100) < 1e-10)
)

###### Ensemble summaries across nine climate models ----
period <- period_gcm[, .(
  AN = mean(AN),
  AN_lower_95_UI = quantile(AN, 0.025, names = FALSE),
  AN_upper_95_UI = quantile(AN, 0.975, names = FALSE),
  AN_2010s = mean(AN_2010s),
  relative_to_2010s_percent = mean(relative_to_2010s_percent),
  relative_to_2010s_lower_95_UI = quantile(relative_to_2010s_percent, 0.025, names = FALSE),
  relative_to_2010s_upper_95_UI = quantile(relative_to_2010s_percent, 0.975, names = FALSE)
), by = .(
  disease_type, max_lag, lag_period, temperature_component, climate_scenario, state, period
)]

period[, climate_scenario_label := fcase(
  climate_scenario == "ssp126", "SSP1-2.6",
  climate_scenario == "ssp245", "SSP2-4.5",
  climate_scenario == "ssp370", "SSP3-7.0",
  climate_scenario == "ssp585", "SSP5-8.5"
)]

period[, disease_order := match(disease_type, disease_types)]
period[, lag_order := match(max_lag, lag_dimensions)]
period[, component_order := match(temperature_component, temperature_components)]
period[, climate_order := match(climate_scenario, climate_scenarios)]
period[, state_order := match(state, state_names)]
period[, period_order := match(period, decades)]

setorder(
  period, disease_order, lag_order, component_order, climate_order, state_order, period_order
)

period[, c(
  "disease_order", "lag_order", "component_order", "climate_order", "state_order",
  "period_order"
) := NULL]

setcolorder(period, c(
  "disease_type", "max_lag", "lag_period", "temperature_component", "climate_scenario",
  "climate_scenario_label", "state", "period", "AN", "AN_lower_95_UI", "AN_upper_95_UI",
  "AN_2010s", "relative_to_2010s_percent", "relative_to_2010s_lower_95_UI",
  "relative_to_2010s_upper_95_UI"
))

stopifnot(
  nrow(period) ==
    length(disease_types) * length(lag_dimensions) *
      length(temperature_components) * length(climate_scenarios) *
      length(state_names) * length(decades),
  all(period$AN_lower_95_UI <= period$AN_upper_95_UI),
  all(period$relative_to_2010s_lower_95_UI <=
    period$relative_to_2010s_upper_95_UI)
)

###### Reference and component checks ----
fixed_baseline_check <- period_gcm[
  state == "C0P0A0",
  .(range_across_decades = max(AN) - min(AN)),
  by = .(disease_type, max_lag, temperature_component, climate_scenario, gcm)
]

component_check <- dcast(
  period_gcm,
  disease_type + max_lag + climate_scenario + gcm + state + period ~
    temperature_component,
  value.var = "AN"
)
component_check[, heat_plus_cold_minus_total := heat + cold - total]

stopifnot(
  max(abs(fixed_baseline_check$range_across_decades)) < 1e-7,
  max(abs(component_check$heat_plus_cold_minus_total)) < 1e-6
)

###### Save projections ----
fwrite(period, file.path(output_dir, "Future_Multi_Scenario_Decadal.csv"), bom = TRUE)

saveRDS(list(period_gcm = period_gcm, period = period),
        file.path(output_dir, "Future_Multi_Scenario_Projection.rds"))
