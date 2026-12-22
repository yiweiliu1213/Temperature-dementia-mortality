###### 01  Temperature and dementia mortality ----
lag_dimensions <- 13L
lag_internal_knot_counts <- c(`13` = 1L)
rh_cols <- paste0("RH_lag", 0:13)

data <- as.data.table(readRDS(mortality_file))

###### Matched case and referent days ----
required_columns <- c(
  "ID", "event", "ICD", "deathdate", "holiday",
  paste0("temp_lag", 0:max(lag_dimensions)),
  rh_cols
)
missing_columns <- setdiff(required_columns, names(data))
if (length(missing_columns) > 0L) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}

stopifnot(!anyNA(data$ID), !anyNA(data$ICD), all(data$event %in% 0:1))
data[, stratum := format(as.Date(deathdate), "%Y-%m-%w")]
matched <- data[, .(days = .N, events = sum(event), dates = uniqueN(deathdate),
                    strata = uniqueN(stratum), diagnoses = uniqueN(ICD)), by = ID]
stopifnot(!anyNA(data$stratum), all(matched$days >= 2L), all(matched$events == 1L),
          all(matched$dates == matched$days), all(matched$strata == 1L),
          all(matched$diagnoses == 1L))
data[, stratum := NULL]

###### Dementia subtypes and humidity ----
ad_codes <- c(
  "F00", "F00.0", "F00.1", "F00.2", "F00.9",
  "G30", "G30.0", "G30.1", "G30.8", "G30.9"
)

data[, disease_type := fifelse(trimws(ICD) %chin% ad_codes, "AD", "nonAD")]
data[, RH_mean := rowMeans(.SD, na.rm = TRUE), .SDcols = rh_cols]

###### Distributed lag non-linear model ----
fit_lag_model <- function(model_data, disease, max_lag) {
  temp_cols <- paste0("temp_lag", 0:max_lag)
  temperature <- as.matrix(model_data[, ..temp_cols])

  percentiles <- quantile(temperature, c(0.0027, 0.025, 0.975, 0.9973), na.rm = TRUE)
  prediction_grid <- seq(round(percentiles[1]), round(percentiles[4]), by = 1)

  exposure_knots <- quantile(temperature, c(0.25, 0.50, 0.75), na.rm = TRUE)
  lag_internal_knot_count <- unname(lag_internal_knot_counts[as.character(max_lag)])
  if (length(lag_internal_knot_count) != 1L || is.na(lag_internal_knot_count)) {
    stop("No lag-knot specification for maximum lag ", max_lag)
  }
  lag_knots <- logknots(max_lag, nk = lag_internal_knot_count)

  argvar <- list(
    fun = "ns",
    knots = exposure_knots,
    Boundary.knots = range(temperature, na.rm = TRUE)
  )
  arglag <- list(fun = "ns", knots = lag_knots)

  cb_temp <- crossbasis(temperature, lag = c(0, max_lag), argvar = argvar, arglag = arglag)

  ###### Conditional logistic regression ----
  model <- clogit(
    event ~ cb_temp + ns(RH_mean, df = 3) +
      factor(holiday) + strata(ID),
    data = model_data,
    na.action = na.exclude
  )

  ###### Minimum-mortality temperature and response curves ----
  initial_prediction <- crosspred(
    cb_temp,
    model,
    cen = round(percentiles[2]),
    at = prediction_grid
  )
  mmt <- initial_prediction$predvar[which.min(initial_prediction$allRRfit)]

  exposure_prediction <- crosspred(cb_temp, model, cen = mmt, at = prediction_grid, cumul = TRUE)

  extreme_temperatures <- c(
    "Extreme heat (P97.5)" = unname(percentiles[3]),
    "Extreme cold (P2.5)" = unname(percentiles[2])
  )
  lag_prediction <- crosspred(cb_temp, model, cen = mmt, at = extreme_temperatures, bylag = 0.1)
  lag_values <- as.numeric(sub("^lag", "", colnames(lag_prediction$matRRfit)))

  exposure_curve <- data.table(
    disease_type = disease,
    max_lag = max_lag,
    temperature = exposure_prediction$predvar,
    odds_ratio = exposure_prediction$allRRfit,
    lower_95 = exposure_prediction$allRRlow,
    upper_95 = exposure_prediction$allRRhigh
  )

  lag_curve <- rbindlist(lapply(seq_along(extreme_temperatures), function(i) {
    prediction_row <- which.min(abs(lag_prediction$predvar - unname(extreme_temperatures[i])))

    data.table(
      disease_type = disease,
      max_lag = max_lag,
      temperature_type = names(extreme_temperatures)[i],
      temperature = unname(extreme_temperatures[i]),
      lag = lag_values,
      odds_ratio = lag_prediction$matRRfit[prediction_row, ],
      lower_95 = lag_prediction$matRRlow[prediction_row, ],
      upper_95 = lag_prediction$matRRhigh[prediction_row, ]
    )
  }))

  reduced <- crossreduce(cb_temp, model, cen = mmt)
  cb_names <- grep("^cb_temp", names(coef(model)), value = TRUE)

  model_summary <- data.table(
    disease_type = disease,
    max_lag = max_lag,
    lag_window = paste0("Lag 0-", max_lag),
    cases = model$nevent,
    model_rows = model$n,
    AIC = AIC(model),
    MMT = mmt,
    P2.5 = unname(percentiles[2]),
    P97.5 = unname(percentiles[3]),
    exposure_knot_P25 = unname(exposure_knots[1]),
    exposure_knot_P50 = unname(exposure_knots[2]),
    exposure_knot_P75 = unname(exposure_knots[3]),
    lag_internal_knot_count = lag_internal_knot_count,
    lag_basis_df = length(lag_knots) + 2L,
    lag_internal_knots = paste(round(lag_knots, 6), collapse = ", "),
    RH_adjustment = "Mean RH over Lag 0-13 (natural spline, df=3)",
    holiday_adjustment = "Categorical",
    PM2.5_adjustment = "None",
    O3_adjustment = "None"
  )

  list(
    disease_type = disease,
    lag = c(0, max_lag),
    mmt = mmt,
    p2.5 = unname(percentiles[2]),
    p97.5 = unname(percentiles[3]),
    argvar = attr(cb_temp, "argvar"),
    arglag = attr(cb_temp, "arglag"),
    crossbasis_coef = coef(model)[cb_names],
    crossbasis_vcov = vcov(model)[cb_names, cb_names, drop = FALSE],
    reduced_coef = coef(reduced),
    reduced_vcov = vcov(reduced),
    exposure_curve = exposure_curve,
    lag_curve = lag_curve,
    summary = model_summary
  )
}

###### Outcome-specific models ----
disease_types <- c("Dementia", "AD", "nonAD")
models <- setNames(vector("list", length(disease_types)), disease_types)

for (disease in disease_types) {
  model_data <- if (disease == "Dementia") {
    data
  } else {
    data[disease_type == disease]
  }

  disease_models <- setNames(
    vector("list", length(lag_dimensions)),
    paste0("lag0_", lag_dimensions)
  )

  for (i in seq_along(lag_dimensions)) {
    max_lag <- lag_dimensions[i]
    message("Fitting ", disease, " model")
    disease_models[[i]] <- fit_lag_model(model_data, disease, max_lag)
    gc()
  }

  models[[disease]] <- disease_models
}

model_summary <- rbindlist(lapply(models, function(disease_models) {
  rbindlist(lapply(disease_models, function(x) x$summary))
}))
exposure_curves <- rbindlist(lapply(models, function(disease_models) {
  rbindlist(lapply(disease_models, function(x) x$exposure_curve))
}))
lag_curves <- rbindlist(lapply(models, function(disease_models) {
  rbindlist(lapply(disease_models, function(x) x$lag_curve))
}))

###### Cumulative odds ratios at the exact temperature percentiles ----
extract_exact_extreme_estimates <- function(disease) {
  model <- models[[disease]][["lag0_13"]]

  stopifnot(
    identical(as.numeric(model$lag), c(0, 13)),
    is.finite(model$mmt),
    is.finite(model$p2.5),
    is.finite(model$p97.5)
  )

  basis_temperatures <- c(model$p2.5, model$mmt, model$p97.5)
  reduced_basis <- do.call(onebasis, c(list(x = basis_temperatures), model$argvar))

  prediction <- crosspred(
    reduced_basis,
    coef = model$reduced_coef,
    vcov = model$reduced_vcov,
    model.link = "log",
    cen = model$mmt,
    at = c(model$p2.5, model$p97.5)
  )

  cold_index <- which.min(abs(prediction$predvar - model$p2.5))
  heat_index <- which.min(abs(prediction$predvar - model$p97.5))

  estimates <- c(
    prediction$allRRfit[cold_index],
    prediction$allRRlow[cold_index],
    prediction$allRRhigh[cold_index],
    prediction$allRRfit[heat_index],
    prediction$allRRlow[heat_index],
    prediction$allRRhigh[heat_index]
  )

  stopifnot(
    all(is.finite(estimates)),
    estimates[2] < estimates[1],
    estimates[1] < estimates[3],
    estimates[5] < estimates[4],
    estimates[4] < estimates[6]
  )

  data.table(
    disease_type = disease,
    MMT = model$mmt,
    temperature = c(model$p2.5, model$p97.5),
    percentile = c(2.5, 97.5),
    OR = prediction$allRRfit[c(cold_index, heat_index)],
    lower_95 = prediction$allRRlow[c(cold_index, heat_index)],
    upper_95 = prediction$allRRhigh[c(cold_index, heat_index)]
  )
}
extremes <- rbindlist(lapply(disease_types, extract_exact_extreme_estimates))

###### Save models and estimates ----
saveRDS(models, file.path(output_dir, "Exposure_Response_Lag_Models.rds"))
fwrite(model_summary, file.path(output_dir, "Exposure_Response_Lag_Model_Summary.csv"))
fwrite(exposure_curves, file.path(output_dir, "Exposure_Response_Curves.csv"))
fwrite(lag_curves, file.path(output_dir, "Lag_Response_Curves.csv"))
fwrite(extremes, file.path(output_dir, "Extreme_Temperature_ORs.csv"))
