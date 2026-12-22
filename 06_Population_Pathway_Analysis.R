###### 06  Population pathways ----
models <- readRDS(file.path(output_dir, "Exposure_Response_Lag_Models.rds"))

rates <- fread(
  file.path(data_dir, "baseline_mortality_SSP2_2014_2024.csv"),
  colClasses = list(character = "county_code")
)

population <- fread(
  file.path(data_dir, "population_2010_2100.csv"),
  colClasses = list(character = "county_code")
)

###### Climate scenarios and population pathways ----
disease_types <- c("Dementia", "AD", "nonAD")
max_lag <- 13L
lag_period <- "Lag 0-13"
temperature_components <- c("total", "heat", "cold")
climate_scenarios <- c("ssp126", "ssp245", "ssp370", "ssp585")
population_paths <- paste0("SSP", 1:5)
decades <- paste0(seq(2010, 2090, by = 10), "s")

###### Input checks ----
stopifnot(
  nrow(rates) == n_counties,
  !anyDuplicated(rates$county_code),
  all(population$population_total > 0),
  all(population$population_75plus >= 0),
  all(population$population_75plus <= population$population_total),
  setequal(population$population_path, population_paths),
  all(population$year %in% 2010:2100),
  setequal(population$county_code, rates$county_code),
  !population[, anyDuplicated(.SD),
    .SDcols = c("population_path", "county_code", "year")]
)

population_coverage <- population[, .(
  rows = .N,
  number_of_counties = uniqueN(county_code),
  number_of_years = uniqueN(year),
  minimum_year = min(year),
  maximum_year = max(year)
), by = population_path]

stopifnot(
  all(population_coverage$rows == n_counties * 91L),
  all(population_coverage$number_of_counties == n_counties),
  all(population_coverage$number_of_years == 91L),
  all(population_coverage$minimum_year == 2010L),
  all(population_coverage$maximum_year == 2100L)
)

population_columns <- c("population_total", "population_under75", "population_75plus")
rate_columns <- c(
  "DE_under75", "DE_75plus",
  "AD_under75", "AD_75plus",
  "nonAD_under75", "nonAD_75plus"
)

stopifnot(
  !anyNA(population[, ..population_columns]),
  all(is.finite(as.matrix(rates[, ..rate_columns]))), all(rates[, ..rate_columns] >= 0),
  max(abs(
    population$population_total -
      population$population_under75 -
      population$population_75plus
  )) < 1e-6,
  all(abs(rates$DE_under75 - rates$AD_under75 - rates$nonAD_under75) < 1e-15),
  all(abs(rates$DE_75plus - rates$AD_75plus - rates$nonAD_75plus) < 1e-15)
)

###### Fixed age-specific mortality rates ----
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
  population[, .(
    population_path, county_code, county_name, year, population_total, population_under75,
    population_75plus
  )],
  mortality,
  by = "county_code",
  all.x = TRUE,
  allow.cartesian = TRUE,
  sort = FALSE
)

###### Daily deaths by pathway ----
demography[, share_75plus := population_75plus / population_total]
demography[, daily_deaths :=
  population_total * (1 - share_75plus) * rate_under75 / 365 +
    population_total * share_75plus * rate_75plus / 365]

stopifnot(
  nrow(demography) ==
    length(population_paths) * n_counties * 91L * length(disease_types),
  !anyNA(demography),
  !anyDuplicated(demography[, .(population_path, county_code, disease_type, year)]),
  all(is.finite(demography$daily_deaths)),
  all(demography$daily_deaths >= 0)
)

setkey(demography, county_code, disease_type, year)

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

###### County projections under SSP1 to SSP5 ----
scenario_results <- vector("list", length(climate_scenarios))
names(scenario_results) <- climate_scenarios

for (scenario_index in seq_along(climate_scenarios)) {
  climate <- climate_scenarios[scenario_index]
  climate_file <- file.path(
    data_dir,
    paste0("CMIP6_Hempel_calibrated_", climate, "_list_by_county.rds")
  )
  climate_data <- readRDS(climate_file)

  stopifnot(length(climate_data) == n_counties, setequal(names(climate_data), rates$county_code))

  county_results <- vector("list", length(rates$county_code) * 9L * length(disease_types))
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
        model <- models[[disease]][["lag0_13"]]
        annual <- annual_excess(temperature, weather$year, model)
        annual <- annual[year %in% 2010:2099]

        annual <- melt(
          annual,
          id.vars = "year",
          measure.vars = temperature_components,
          variable.name = "temperature_component",
          value.name = "excess_C1"
        )

        current_demography <- demography[
          .(county, disease),
          .(population_path, year, daily_deaths),
          nomatch = 0L
        ]

        burden <- merge(
          annual,
          current_demography,
          by = "year",
          all.x = TRUE,
          allow.cartesian = TRUE,
          sort = FALSE
        )
        stopifnot(!anyNA(burden))

        burden[, period := paste0(year %/% 10L * 10L, "s")]
        burden <- burden[, .(AN = sum(excess_C1 * daily_deaths)), by = .(
          population_path, temperature_component, period
        )]

        burden[, `:=`(
          county_code = county,
          disease_type = disease,
          max_lag = max_lag,
          lag_period = lag_period,
          climate_scenario = climate,
          gcm = gcm_name
        )]

        result_index <- result_index + 1L
        county_results[[result_index]] <- burden
      }
    }

    if (county_index %% 10L == 0L ||
        county_index == length(rates$county_code)) {
      message(climate, ": ", county_index, "/", length(rates$county_code), " counties completed")
    }
  }

  county_period <- rbindlist(county_results, use.names = TRUE)
  rm(county_results, climate_data)
  gc(verbose = FALSE)

  scenario_results[[scenario_index]] <- county_period[, .(AN = sum(AN)), by = .(
    disease_type, max_lag, lag_period, temperature_component, climate_scenario, gcm,
    population_path, period
  )]

  rm(county_period)
  gc(verbose = FALSE)
  message(climate, " completed")
}

period_gcm <- rbindlist(scenario_results, use.names = TRUE)
rm(scenario_results)

period_gcm[, period_start := as.integer(sub("s$", "", period))]

###### Pathway-specific reference in the 2010s ----
baseline_gcm <- period_gcm[period == "2010s", .(
  disease_type,
  max_lag,
  temperature_component,
  climate_scenario,
  gcm,
  population_path,
  AN_2010s = AN
)]

period_gcm <- merge(
  period_gcm,
  baseline_gcm,
  by = c(
    "disease_type", "max_lag", "temperature_component",
    "climate_scenario", "gcm", "population_path"
  ),
  all.x = TRUE,
  sort = FALSE
)

period_gcm[, change_from_2010s := AN - AN_2010s]
period_gcm[, relative_to_2010s_percent := 100 * AN / AN_2010s]
period_gcm[, change_from_2010s_percent :=
  relative_to_2010s_percent - 100]

###### Ensemble summaries across nine climate models ----
period <- period_gcm[, .(
  AN = mean(AN),
  AN_lower_95_UI = quantile(AN, 0.025, names = FALSE),
  AN_upper_95_UI = quantile(AN, 0.975, names = FALSE),
  AN_2010s = mean(AN_2010s),
  change_from_2010s = mean(change_from_2010s),
  change_from_2010s_lower_95_UI = quantile(change_from_2010s, 0.025, names = FALSE),
  change_from_2010s_upper_95_UI = quantile(change_from_2010s, 0.975, names = FALSE),
  relative_to_2010s_percent = mean(relative_to_2010s_percent),
  relative_to_2010s_lower_95_UI = quantile(relative_to_2010s_percent, 0.025, names = FALSE),
  relative_to_2010s_upper_95_UI = quantile(relative_to_2010s_percent, 0.975, names = FALSE),
  change_from_2010s_percent = mean(change_from_2010s_percent)
), by = .(
  disease_type, max_lag, lag_period, temperature_component, climate_scenario, population_path,
  period, period_start
)]

period[, climate_scenario_label := fcase(
  climate_scenario == "ssp126", "SSP1-2.6",
  climate_scenario == "ssp245", "SSP2-4.5",
  climate_scenario == "ssp370", "SSP3-7.0",
  climate_scenario == "ssp585", "SSP5-8.5"
)]

period[, disease_label := fcase(
  disease_type == "Dementia", "Dementia",
  disease_type == "AD", "Alzheimer's disease",
  disease_type == "nonAD", "Non-Alzheimer's dementia"
)]

###### Component checks and agreement with SSP2 in module 03 ----
gcm_count_check <- period_gcm[, .(number_of_GCMs = uniqueN(gcm)), by = .(
  disease_type, max_lag, temperature_component, climate_scenario, population_path, period
)]

component_check <- dcast(
  period_gcm,
  disease_type + max_lag + climate_scenario + gcm +
    population_path + period ~ temperature_component,
  value.var = "AN"
)
component_check[, heat_plus_cold_minus_total := heat + cold - total]

main_analysis <- readRDS(file.path(output_dir, "Future_Multi_Scenario_Projection.rds"))
main_ssp2 <- main_analysis$period_gcm[
  max_lag == 13L & state == "C1P1A1",
  .(disease_type, max_lag, temperature_component, climate_scenario, gcm, period, AN_main = AN)
]

ssp2_reconciliation <- merge(
  period_gcm[population_path == "SSP2", .(
    disease_type,
    max_lag,
    temperature_component,
    climate_scenario,
    gcm,
    period,
    AN_population_pathway = AN
  )],
  main_ssp2,
  by = c("disease_type", "max_lag", "temperature_component", "climate_scenario", "gcm", "period"),
  all = TRUE
)
ssp2_reconciliation[, difference := AN_population_pathway - AN_main]

expected_period_gcm_rows <-
  length(disease_types) * length(temperature_components) *
    length(climate_scenarios) * 9L * length(population_paths) *
    length(decades)
expected_period_rows <-
  length(disease_types) * length(temperature_components) *
    length(climate_scenarios) * length(population_paths) *
    length(decades)

stopifnot(
  nrow(period_gcm) == expected_period_gcm_rows,
  nrow(period) == expected_period_rows,
  setequal(period_gcm$period, decades),
  all(gcm_count_check$number_of_GCMs == 9L),
  !anyNA(period_gcm),
  !anyNA(period),
  all(is.finite(period_gcm$AN)),
  all(abs(period_gcm[period == "2010s"]$relative_to_2010s_percent - 100) < 1e-10),
  max(abs(component_check$heat_plus_cold_minus_total)) < 1e-5,
  nrow(ssp2_reconciliation) == nrow(main_ssp2),
  !anyNA(ssp2_reconciliation),
  max(abs(ssp2_reconciliation$difference)) < 1e-5,
  all(period$AN_lower_95_UI <= period$AN_upper_95_UI),
  all(period$relative_to_2010s_lower_95_UI <=
    period$relative_to_2010s_upper_95_UI)
)

period[, disease_order := match(disease_type, disease_types)]
period[, component_order := match(temperature_component, temperature_components)]
period[, climate_order := match(climate_scenario, climate_scenarios)]
period[, population_order := match(population_path, population_paths)]
period[, period_order := match(period, decades)]

setorder(period, disease_order, component_order, climate_order, population_order, period_order)

period[, c(
  "disease_order", "component_order", "climate_order", "population_order", "period_order"
) := NULL]

setcolorder(period, c(
  "disease_type", "disease_label", "max_lag", "lag_period", "temperature_component",
  "climate_scenario", "climate_scenario_label", "population_path", "period", "period_start",
  "AN", "AN_lower_95_UI", "AN_upper_95_UI", "AN_2010s", "change_from_2010s",
  "change_from_2010s_lower_95_UI", "change_from_2010s_upper_95_UI", "relative_to_2010s_percent",
  "relative_to_2010s_lower_95_UI", "relative_to_2010s_upper_95_UI", "change_from_2010s_percent"
))

###### Save pathway estimates ----
fwrite(period, file.path(output_dir, "Population_Pathways_Decadal_Lag0-13.csv"), bom = TRUE)
