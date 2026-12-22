###### 02  Attributable mortality, 2014-2024 ----
years <- 2014:2024
nsim <- 1000L
seed <- 20261014L

ad_codes <- c(
  "F00", "F00.0", "F00.1", "F00.2", "F00.9",
  "G30", "G30.0", "G30.1", "G30.8", "G30.9"
)

data <- as.data.table(readRDS(mortality_file))

###### Case days ----
cases <- data[event == 1]
cases[, deathdate := as.Date(deathdate)]
cases[, year := as.integer(format(deathdate, "%Y"))]
cases[, disease_type := fifelse(trimws(ICD) %in% ad_codes, "AD", "nonAD")]

stopifnot(
  uniqueN(cases$ID) == nrow(cases),
  all(cases$year %in% years),
  cases[disease_type == "AD", .N] +
    cases[disease_type == "nonAD", .N] == nrow(cases)
)

models <- readRDS(file.path(output_dir, "Exposure_Response_Lag_Models.rds"))

###### Total, cold and heat exposure relative to the MMT ----
centered_basis <- function(temperature, model, component) {
  if (component == "cold") {
    temperature[temperature > model$mmt] <- model$mmt
  }

  if (component == "heat") {
    temperature[temperature < model$mmt] <- model$mmt
  }

  basis <- crossbasis(temperature, lag = model$lag, argvar = model$argvar, arglag = model$arglag)

  reference <- crossbasis(
    matrix(model$mmt, 1L, ncol(temperature)),
    lag = model$lag,
    argvar = model$argvar,
    arglag = model$arglag
  )

  stopifnot(identical(paste0("cb_temp", colnames(basis)), names(model$crossbasis_coef)))

  sweep(as.matrix(basis), 2L, as.numeric(reference), "-")
}

###### Backward attributable deaths and fractions ----
calculate_burden <- function(case_data, model, coefficients, disease, max_lag, component) {
  temp_cols <- paste0("temp_lag", 0:max_lag)
  temperature <- as.matrix(case_data[, ..temp_cols])
  basis <- centered_basis(temperature, model, component)

  attributable_deaths <- numeric(nsim + 1L)

  for (start in seq.int(1L, nsim + 1L, by = 50L)) {
    index <- start:min(start + 49L, nsim + 1L)
    linear_predictor <- basis %*% t(coefficients[index, , drop = FALSE])
    contributions <- -expm1(-linear_predictor)
    attributable_deaths[index] <- colSums(contributions)
  }

  interval <- quantile(attributable_deaths[-1L], c(0.025, 0.975), names = FALSE)

  observed_deaths <- nrow(case_data)

  result <- data.table(
    disease_type = disease,
    max_lag = max_lag,
    lag_period = paste0("Lag 0-", max_lag),
    temperature_component = component,
    period = "2014-2024",
    observed_deaths = observed_deaths,
    AN = attributable_deaths[1L],
    AN_lower_95 = interval[1L],
    AN_upper_95 = interval[2L],
    AF = attributable_deaths[1L] / observed_deaths * 100,
    AF_lower_95 = interval[1L] / observed_deaths * 100,
    AF_upper_95 = interval[2L] / observed_deaths * 100
  )

  list(result = result, simulations = attributable_deaths[-1L])
}

###### Monte Carlo intervals by outcome ----
disease_types <- c("Dementia", "AD", "nonAD")
lag_dimensions <- 13L
temperature_components <- c("total", "heat", "cold")

results <- list()
simulations <- list()
result_index <- 0L

set.seed(seed)

for (disease in disease_types) {
  case_data <- if (disease == "Dementia") {
    cases
  } else {
    cases[disease_type == disease]
  }

  for (max_lag in lag_dimensions) {
    model <- models[[disease]][[paste0("lag0_", max_lag)]]
    coefficients <- rbind(
      model$crossbasis_coef,
      mvrnorm(nsim, model$crossbasis_coef, model$crossbasis_vcov)
    )

    for (component in temperature_components) {
      result_index <- result_index + 1L
      analysis <- calculate_burden(case_data, model, coefficients, disease, max_lag, component)

      results[[result_index]] <- analysis$result
      simulations[[paste(disease, max_lag, component, sep = "_")]] <-
        analysis$simulations

      message(disease, ", lag 0-", max_lag, ", ", component, " completed")
    }
  }
}

burden_results <- rbindlist(results)

burden_results[, disease_type := factor(disease_type, levels = disease_types)]
burden_results[, temperature_component := factor(
  temperature_component,
  levels = temperature_components
)]
setorder(burden_results, disease_type, max_lag, temperature_component)
burden_results[, disease_type := as.character(disease_type)]
burden_results[, temperature_component := as.character(temperature_component)]

###### Case counts and interval checks ----
expected_deaths <- data.table(
  disease_type = disease_types,
  expected_observed_deaths = c(
    nrow(cases),
    cases[disease_type == "AD", .N],
    cases[disease_type == "nonAD", .N]
  )
)

death_count_check <- unique(burden_results[, .(disease_type, observed_deaths)])
death_count_check <- merge(death_count_check, expected_deaths, by = "disease_type", sort = FALSE)

stopifnot(
  nrow(burden_results) ==
    length(disease_types) * length(lag_dimensions) *
      length(temperature_components),
  nrow(death_count_check) == length(disease_types),
  all(
    death_count_check$observed_deaths ==
      death_count_check$expected_observed_deaths
  ),
  all(is.finite(burden_results$AN)),
  all(is.finite(burden_results$AN_lower_95)),
  all(is.finite(burden_results$AN_upper_95)),
  all(burden_results$AN_lower_95 <= burden_results$AN_upper_95)
)

component_check <- dcast(
  burden_results,
  disease_type + max_lag ~ temperature_component,
  value.var = "AN"
)
component_check[, heat_plus_cold_minus_total := heat + cold - total]

###### Save historical estimates ----
fwrite(burden_results, file.path(output_dir, "Baseline_Attributable_Burden.csv"), bom = TRUE)
