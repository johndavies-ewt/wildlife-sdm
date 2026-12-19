# Species models ---------------------------------------------------------------
#
# Response: was the species recorded on a SABAP2 full-protocol card (1/0)?
# Model:    LightGBM gradient-boosted trees, one per species, with effort
#           (log hours) as a covariate so predictions can be made for a
#           standard 2-hour visit.
# Output:   probability (0-1) that a birder records the species in a 2-hour
#           visit to that place in that month.
#
# Fitting happens at the pentad level (the unit a card covers); prediction
# happens on H3 cells, whose covariates are summarised the same way.

model_features <- function(cfg) {
  c(cfg$chelsa$annual_vars, "elev", "tri",
    paste0("lc_", names(worldcover_classes)), "dist_water_km",
    paste0(cfg$chelsa$monthly_vars, "_m"),
    "month_sin", "month_cos", "log_hours", "lat", "lon")
}

add_time_effort <- function(dt, hours) {
  dt[, `:=`(month_sin = sin(2 * pi * month / 12),
            month_cos = cos(2 * pi * month / 12),
            log_hours = log(hours))]
  dt[]
}

#' Join cards to pentad covariates (static + monthly).
build_model_data <- function(cards, pentad_static, pentad_monthly, cfg) {
  d <- merge(cards, pentad_static, by = "Pentad")
  d <- merge(d, pentad_monthly, by = c("Pentad", "month"))
  add_time_effort(d, d$TotalHours)
}

spatial_folds <- function(lat, lon, block_deg, k, seed = 42) {
  block <- paste(floor(lat / block_deg), floor(lon / block_deg))
  ub <- unique(block)
  set.seed(seed)
  fold_of_block <- sample(rep_len(seq_len(k), length(ub)))
  fold_of_block[match(block, ub)]
}

fit_lgb <- function(x, y, cfg) {
  ds <- lightgbm::lgb.Dataset(as.matrix(x), label = y)
  lightgbm::lgb.train(params = cfg$lgb_params, data = ds,
                      nrounds = cfg$lgb_rounds, verbose = -1)
}

#' Fit one species: spatially blocked CV for skill, then a final model.
fit_species <- function(cards, pentad_static, pentad_monthly, cfg) {
  spp <- cards$spp[1]
  d <- build_model_data(cards, pentad_static, pentad_monthly, cfg)
  feats <- model_features(cfg)
  n_det <- sum(d$detected)
  if (n_det < cfg$min_detections) {
    return(list(spp = spp, model = NULL,
                metrics = data.table::data.table(spp = spp, n_cards = nrow(d),
                  n_detections = n_det, auc = NA_real_, brier = NA_real_,
                  brier_null = NA_real_, brier_recal = NA_real_, calib_slope_raw = NA_real_,
                  note = "too few detections")))
  }
  y <- as.integer(d$detected)
  fold <- spatial_folds(d$lat, d$lon, cfg$cv_block_deg, cfg$cv_folds)
  oof <- rep(NA_real_, nrow(d))
  for (k in sort(unique(fold))) {
    tr <- fold != k
    m  <- fit_lgb(d[tr, feats, with = FALSE], y[tr], cfg)
    oof[!tr] <- predict(m, as.matrix(d[!tr, feats, with = FALSE]))
  }
  auc <- as.numeric(pROC::auc(pROC::roc(y, oof, quiet = TRUE)))
  brier <- mean((oof - y)^2)
  brier_null <- mean((mean(y) - y)^2)
  eps <- 1e-6
  lo <- qlogis(pmin(pmax(oof, eps), 1 - eps))
  # Platt recalibration from out-of-fold predictions: boosted trees tend to
  # be over-confident (calibration slope < 1), so predictions are mapped
  # through a logistic fit of the observed outcome on logit(oof).
  cal <- unname(coef(glm(y ~ lo, family = binomial())))
  calib_slope <- cal[2]
  oof_cal <- plogis(cal[1] + cal[2] * lo)
  final <- fit_lgb(d[, feats, with = FALSE], y, cfg)
  list(
    spp = spp,
    model = model_to_string(final),
    calibration = cal,
    metrics = data.table::data.table(spp = spp, n_cards = nrow(d), n_detections = n_det,
      auc = auc, brier = brier, brier_null = brier_null,
      brier_recal = mean((oof_cal - y)^2),  # optimistic: recalibration fitted on these oof
      calib_slope_raw = calib_slope, note = ""),
    oof = data.table::data.table(spp = spp, Pentad = d$Pentad, month = d$month,
                                 detected = y, p_oof = oof)
  )
}

model_to_string <- function(booster) {
  f <- tempfile(fileext = ".txt")
  lightgbm::lgb.save(booster, f)
  paste(readLines(f), collapse = "\n")
}

load_model <- function(model_string) {
  lightgbm::lgb.load(model_str = model_string)
}

#' Predict every H3 cell x month at standard effort.
predict_species <- function(fit, h3_static, h3_monthly, cfg) {
  if (is.null(fit$model)) return(NULL)
  m <- load_model(fit$model)
  d <- merge(h3_monthly, h3_static, by = "h3")
  d <- add_time_effort(d, rep(cfg$standard_effort_hours, nrow(d)))
  feats <- model_features(cfg)
  eps <- 1e-6
  raw <- predict(m, as.matrix(d[, feats, with = FALSE]))
  lo  <- qlogis(pmin(pmax(raw, eps), 1 - eps))
  d[, p_detect := plogis(fit$calibration[1] + fit$calibration[2] * lo)]
  d[, .(spp = fit$spp, h3, month, p_detect)]
}
