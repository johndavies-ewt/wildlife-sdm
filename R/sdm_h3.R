# Species models on the H3 environment stack ------------------------------------
#
# 1. Atlas data. The list of all full-protocol cards (the "card universe": where
#    and when birders went, with effort) is downloaded once per country and
#    year. Each species then needs only its own records (inclnull = 0), which
#    are joined to the universe to give detection / non-detection per card.
# 2. Modelling area. Each species is modelled only inside its known range: the
#    admin-1 units (provinces, regions) where it has been recorded at least
#    `min_records_admin1` times, or the units an expert lists in the knowledge
#    base (range_regions), plus a buffer (range_buffer_km, default 150 km) so
#    the model sees where the species is absent.
# 3. Covariates. Pentad covariates are the mean of the H3 cells whose centres
#    fall in the pentad; each species uses the core covariate set plus the
#    group-specific sets named in the knowledge base (config/covariate_sets.csv).
# 4. Prediction. Every H3 cell in the modelling area, 12 months, standard
#    2-hour effort, recalibrated on out-of-fold predictions. Cells outside the
#    buffered range are not predicted (treated as absent).

# --- atlas downloads ---------------------------------------------------------------

abap_url <- function(spp, region_type, region, years, inclnull) {
  base <- "https://api.birdmap.africa/sabap2/v2/cards/species/85ee37929696cba93e1cdda4dbb3f93a"
  sprintf("%s/%s/%s/%s?format=csv&inclnull=%d&year=%s", base, spp, region_type,
          utils::URLencode(region, reserved = TRUE), inclnull, paste(years, collapse = ","))
}

abap_get <- function(url) {
  resp <- httr2::request(url) |>
    httr2::req_retry(max_tries = 5, backoff = function(i) 5 * i) |>
    httr2::req_timeout(900) |>
    httr2::req_perform()
  if (!httr2::resp_has_body(resp)) return(data.table::data.table())
  data.table::fread(text = httr2::resp_body_string(resp), colClasses = "character")
}

#' All full-protocol cards in one country and year (any species with
#' inclnull = 1 returns every card).
abap_card_universe <- function(country, year, cfg) {
  d <- abap_get(abap_url(cfg$universe_ref_spp, "country", country, year, 1L))
  if (!nrow(d)) return(data.table::data.table())
  d <- d[, .(CardNo, Pentad, StartDate = as.Date(StartDate), TotalHours = as.numeric(TotalHours),
             TotalSpp = as.integer(TotalSpp))]
  d <- d[!is.na(StartDate) & !is.na(TotalHours) & TotalHours >= cfg$min_hours]
  d[, country := country]
  unique(d, by = "CardNo")
}

#' One species' records (cards on which it was recorded) across all countries.
abap_detections <- function(spp, cfg) {
  years <- seq(cfg$years[[1]], cfg$years[[2]])
  data.table::rbindlist(lapply(cfg$countries, function(cn) {
    d <- abap_get(abap_url(spp, "country", cn, years, 0L))
    if (!nrow(d)) return(NULL)
    d[, .(CardNo, Pentad)]
  }))[, spp := as.integer(spp)][]
}

finish_universe <- function(parts) {
  u <- unique(data.table::rbindlist(parts), by = "CardNo")
  u[, `:=`(month = as.integer(format(StartDate, "%m")), year = as.integer(format(StartDate, "%Y")))]
  ctr <- pentad_centre(u$Pentad)
  u[, `:=`(lat = ctr$lat, lon = ctr$lon)]
  u[]
}

# --- modelling area ----------------------------------------------------------------

read_admin1 <- function(path, bbox) {
  a1 <- sf::st_read(path, quiet = TRUE)[, c("iso_3166_2", "name", "adm0_a3")]
  sf::sf_use_s2(FALSE)
  a1 <- sf::st_make_valid(a1)
  bb <- sf::st_bbox(c(xmin = bbox[1], ymin = bbox[2], xmax = bbox[3], ymax = bbox[4]), crs = sf::st_crs(4326))
  suppressWarnings(sf::st_crop(a1, bb))
}

#' Buffered range polygon for one species.
species_range <- function(spp, detections, trait, admin1, cfg) {
  expert <- if (nrow(trait)) split_list(trait$range_regions) else character()
  buffer_km <- if (nrow(trait) && !is.na(suppressWarnings(as.numeric(trait$range_buffer_km))))
    as.numeric(trait$range_buffer_km) else cfg$range$default_buffer_km
  if (length(expert)) {
    units <- admin1[admin1$iso_3166_2 %in% expert, ]
    source <- "expert"
  } else {
    ctr <- pentad_centre(detections$Pentad)
    pts <- sf::st_as_sf(data.frame(lon = ctr$lon, lat = ctr$lat), coords = c("lon", "lat"), crs = 4326)
    hit <- sf::st_intersects(admin1, pts)
    n <- lengths(hit)
    units <- admin1[n >= cfg$range$min_records_admin1, ]
    source <- "atlas"
  }
  if (!nrow(units)) return(NULL)
  aea <- "ESRI:102022"   # Africa Albers equal-area, metres
  poly <- sf::st_union(sf::st_transform(units, aea))
  poly <- sf::st_buffer(poly, buffer_km * 1000)
  poly <- sf::st_transform(poly, 4326)
  list(spp = spp, polygon = poly, units = units$iso_3166_2, source = source, buffer_km = buffer_km)
}

#' H3 cells of the stack whose centres fall inside a range polygon.
cells_in_range <- function(range, stack_cells) {
  if (is.null(range)) return(character())
  pts <- sf::st_as_sf(stack_cells[, .(h3, lon, lat)], coords = c("lon", "lat"), crs = 4326)
  inside <- lengths(sf::st_intersects(pts, range$polygon)) > 0
  stack_cells$h3[inside]
}

# --- covariates ----------------------------------------------------------------------

#' Variables for one species from its covariate sets.
species_vars <- function(trait, covariate_sets) {
  sets <- if (nrow(trait)) split_list(trait$covariate_set) else character()
  sets <- unique(c("core", sets))
  v <- unlist(lapply(covariate_sets[set %in% sets, variables], split_list))
  unique(v)
}

#' Mean of the stack's variables over each pentad (cells whose centre is in it).
pentad_covariates <- function(stack_dir, vars) {
  cat <- data.table::fread(file.path(stack_dir, "catalogue.csv"))
  vars <- intersect(vars, cat$variable)
  x <- env_load(vars, stack_dir = stack_dir)
  x$static[, Pentad := pentad_from_lonlat(lon, lat)]
  st_vars <- setdiff(names(x$static), c("h3", "lon", "lat", "iso3", "Pentad"))
  static <- x$static[, lapply(.SD, mean, na.rm = TRUE), by = Pentad, .SDcols = st_vars]
  out <- list(static = static, monthly = NULL, cell_static = x$static, cell_monthly = x$monthly)
  if (!is.null(x$monthly)) {
    mv <- setdiff(names(x$monthly), c("h3", "month"))
    m <- merge(x$monthly, x$static[, .(h3, Pentad)], by = "h3")
    out$monthly <- m[, lapply(.SD, mean, na.rm = TRUE), by = .(Pentad, month), .SDcols = mv]
  }
  out
}

# --- fitting and prediction -----------------------------------------------------------

model_feature_names <- function(vars, catalogue, use_latlon) {
  mon <- catalogue[variable %in% vars & monthly == TRUE, variable]
  c(setdiff(vars, mon), mon, "month_sin", "month_cos", "log_hours", if (use_latlon) c("lat", "lon"))
}

#' Fit one species inside its modelling area.
fit_species_h3 <- function(spp, universe, detections, range_cells, pentad_cov, vars, cfg) {
  stack_cat <- data.table::fread(file.path(cfg$stack_dir, "catalogue.csv"))
  feats <- model_feature_names(intersect(vars, stack_cat$variable), stack_cat, cfg$use_latlon)
  empty <- function(note, n_cards = 0L, n_det = 0L) list(spp = spp, model = NULL, feats = feats,
    metrics = data.table::data.table(spp = spp, n_cards = n_cards, n_detections = n_det, n_cells = length(range_cells),
      auc = NA_real_, brier = NA_real_, brier_null = NA_real_, calib_slope_raw = NA_real_, note = note))
  if (!length(range_cells)) return(empty("no range"))
  range_pentads <- unique(pentad_cov$cell_static[h3 %in% range_cells, Pentad])
  d <- universe[Pentad %in% range_pentads]
  d[, detected := CardNo %in% detections$CardNo]
  d <- merge(d, pentad_cov$static, by = "Pentad")
  if (!is.null(pentad_cov$monthly)) d <- merge(d, pentad_cov$monthly, by = c("Pentad", "month"))
  d <- add_time_effort(d, d$TotalHours)
  n_det <- sum(d$detected)
  if (n_det < cfg$min_detections) return(empty("too few detections", nrow(d), n_det))
  y <- as.integer(d$detected)
  fold <- spatial_folds(d$lat, d$lon, cfg$cv_block_deg, cfg$cv_folds)
  oof <- rep(NA_real_, nrow(d))
  for (k in sort(unique(fold))) {
    tr <- fold != k
    m <- fit_lgb(d[tr, feats, with = FALSE], y[tr], cfg)
    oof[!tr] <- predict(m, as.matrix(d[!tr, feats, with = FALSE]))
  }
  auc <- as.numeric(pROC::auc(pROC::roc(y, oof, quiet = TRUE)))
  eps <- 1e-6
  lo <- qlogis(pmin(pmax(oof, eps), 1 - eps))
  cal <- unname(coef(glm(y ~ lo, family = binomial())))
  final <- fit_lgb(d[, feats, with = FALSE], y, cfg)
  list(spp = spp, model = model_to_string(final), calibration = cal, feats = feats,
       metrics = data.table::data.table(spp = spp, n_cards = nrow(d), n_detections = n_det,
         n_cells = length(range_cells), auc = auc, brier = mean((oof - y)^2),
         brier_null = mean((mean(y) - y)^2), calib_slope_raw = cal[2], note = ""),
       oof = data.table::data.table(spp = spp, Pentad = d$Pentad, month = d$month, detected = y, p_oof = oof))
}

#' Predict every H3 cell in the modelling area x 12 months at standard effort.
predict_species_h3 <- function(fit, range_cells, pentad_cov, cfg) {
  if (is.null(fit$model)) return(NULL)
  m <- load_model(fit$model)
  st <- pentad_cov$cell_static[h3 %in% range_cells]
  d <- if (!is.null(pentad_cov$cell_monthly)) merge(pentad_cov$cell_monthly[h3 %in% range_cells], st, by = "h3")
       else st[, .(month = 1:12), by = names(st)]
  d <- add_time_effort(d, rep(cfg$standard_effort_hours, nrow(d)))
  eps <- 1e-6
  raw <- predict(m, as.matrix(d[, fit$feats, with = FALSE]))
  lo <- qlogis(pmin(pmax(raw, eps), 1 - eps))
  d[, p := plogis(fit$calibration[1] + fit$calibration[2] * lo)]
  d[, .(spp = fit$spp, h3, month, p)]
}

#' Roll predictions up to coarser H3 resolutions (mean and max of children).
rollup_h3 <- function(pred, res_from, res_to, cfg, auc) {
  tier <- function(a) if (isTRUE(auc >= cfg$tier_auc)) 1L else 2L
  out <- list()
  out[[as.character(res_from)]] <- pred[, .(spp, h3, month, p_mean = p, p_max = p)]
  for (r in res_to) {
    par <- data.table::data.table(h3 = unique(pred$h3))
    par[, parent := h3jsr::get_parent(h3, res = r)]
    x <- merge(pred, par, by = "h3")
    out[[as.character(r)]] <- x[, .(p_mean = mean(p), p_max = max(p)), by = .(spp, h3 = parent, month)]
  }
  res <- data.table::rbindlist(lapply(names(out), function(k) out[[k]][, h3_res := as.integer(k)]))
  res[, tier := tier(auc)]
  res[p_max >= cfg$min_p_store]
}

#' The knowledge-base row for one species (empty table if none).
trait_row <- function(traits, s) traits[as.integer(traits$spp) == as.integer(s)]

#' Combine the per-species files: res 5 and 6 as one file each (database
#' tables), res 7 split by res-5 parent (h3_r7/<h3_r5>.parquet, for Storage and
#' offline packs). Streams through arrow, so it never loads everything at once.
# H3 hex string (15 hex chars, < 2^60) -> native uint64 Arrow array.
h3_to_u64 <- function(h) {
  hi <- strtoi(substr(h, 1, 7), 16L)                       # top 28 bits (15-char ids)
  lo <- as.numeric(paste0("0x", substr(h, 8, 15)))         # low 32 bits
  v <- bit64::as.integer64(hi) * bit64::as.integer64(2^32) + bit64::as.integer64(lo)
  arrow::Array$create(v)$cast(arrow::uint64())
}

write_sdm_outputs <- function(pred_files, ranges, species, metrics, cfg) {
  pred_files <- pred_files[file.size(pred_files) > 0]
  ds <- arrow::open_dataset(pred_files)
  cols <- c("spp", "h3", "month", "p_mean", "p_max", "tier")
  out <- character()
  for (r in sort(unlist(cfg$rollup_res))) {
    f <- file.path(cfg$out_dir, sprintf("occurrence_h3_r%d.parquet", r))
    x <- dplyr::collect(dplyr::select(dplyr::filter(ds, h3_res == r), dplyr::all_of(cols)))
    arrow::write_parquet(x, f); out <- c(out, f)
  }
  # r7 split by res-3 parent (cfg$split_res, default 3); rows sorted by h3_r5 then h3,
  # with modest row groups, so one res-5 tile can be read out of a file.
  split_res <- if (is.null(cfg$split_res)) 3L else as.integer(cfg$split_res)
  dir7 <- file.path(cfg$out_dir, "h3_r7"); unlink(dir7, recursive = TRUE); dir.create(dir7, recursive = TRUE)
  d7 <- dplyr::filter(ds, h3_res == 7L)
  r5 <- unique(dplyr::collect(dplyr::distinct(d7, h3_r5))$h3_r5)
  par <- data.table::data.table(h3_r5 = r5,
    h3_par = unlist(h3jsr::get_parent(r5, res = split_res, simple = TRUE)))
  for (p in sort(unique(par$h3_par))) {
    kids <- par[h3_par == p, h3_r5]
    x <- data.table::as.data.table(dplyr::collect(dplyr::select(dplyr::filter(d7, h3_r5 %in% kids),
                                                                dplyr::all_of(c(cols, "h3_r5")))))
    data.table::setorder(x, h3_r5, h3, spp, month)
    f <- file.path(dir7, paste0(p, ".parquet"))
    x[, `:=`(p_mean = as.integer(round(p_mean * 100)), p_max = as.integer(round(p_max * 100)))]
    u8 <- function(v) arrow::Array$create(v)$cast(arrow::uint8())
    tb <- arrow::Table$create(h3 = h3_to_u64(x$h3), spp = arrow::Array$create(x$spp)$cast(arrow::int16()),
                              month = u8(x$month), p_mean = u8(x$p_mean), p_max = u8(x$p_max),
                              tier = u8(x$tier), h3_r5 = h3_to_u64(x$h3_r5))
    arrow::write_parquet(tb, f, chunk_size = 50000L, compression = "zstd")
  }
  out <- c(out, list.files(dir7, full.names = TRUE))
  rng <- data.table::rbindlist(lapply(ranges, function(r) if (is.null(r)) NULL else
    data.table::data.table(spp = r$spp, range_source = r$source,
                           range_units = paste(r$units, collapse = ","), buffer_km = r$buffer_km)))
  f <- file.path(cfg$out_dir, "sdm_metrics.csv")
  data.table::fwrite(merge(merge(species, metrics, by = "spp"), rng, by = "spp", all.x = TRUE), f)
  c(out, f)
}
