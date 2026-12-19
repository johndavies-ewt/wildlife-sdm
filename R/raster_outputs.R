# 1 km raster predictions and H3 summaries --------------------------------------
#
# Master output: one Cloud-Optimised GeoTIFF per species, 12 bands (Jan-Dec),
# values 0-100 = percent probability of recording the species in a 2-hour
# visit, 255 = no data. Models are fitted on pentads (the atlas unit) and
# predicted on every ~1 km pixel from that pixel's covariates.
#
# Derived output: H3 tables at resolutions 8 (~0.7 km2, about one pixel),
# 7, 6 and 5, with the mean and the maximum probability per cell and month.

#' Per-pixel lookup: coordinates, elevation, country and whether the pixel
#' falls inside the surveyed region (union of pentads with cards).
pixel_info <- function(template, static_stack, pentad_polys, admin0_file) {
  tpl <- terra::unwrap(template)
  s   <- terra::unwrap(static_stack)
  region <- terra::rasterize(terra::vect(sf::st_union(pentad_polys)), tpl, touches = TRUE)
  adm <- sf::st_read(admin0_file, quiet = TRUE)
  adm$iso2 <- if ("ISO_A2_EH" %in% names(adm)) adm$ISO_A2_EH else adm$ISO_A2
  iso <- terra::rasterize(terra::vect(sf::st_make_valid(adm)), tpl, field = "iso2")
  xy  <- terra::xyFromCell(tpl, seq_len(terra::ncell(tpl)))
  dt  <- data.table::data.table(cell = seq_len(terra::ncell(tpl)), lon = xy[, 1], lat = xy[, 2],
                                in_region = !is.na(terra::values(region)[, 1]),
                                elev = terra::values(s$elev)[, 1])
  iv <- terra::values(iso)[, 1]
  lv <- levels(iso)[[1]]
  dt[, iso2 := if (is.factor(iv) || !is.null(lv)) as.character(lv[match(iv, lv[, 1]), 2]) else as.character(iv)]
  dt[in_region == TRUE]
}

#' Predict one species for every in-region pixel and month; write a COG.
predict_raster <- function(fit, static_stack, monthly_stack, pixels, template, traits, cfg) {
  if (is.null(fit$model)) return(NA_character_)
  m   <- load_model(fit$model)
  s   <- terra::unwrap(static_stack)
  mon <- terra::unwrap(monthly_stack)
  tpl <- terra::unwrap(template)
  sv  <- data.table::as.data.table(terra::values(s)[pixels$cell, , drop = FALSE])
  mv  <- terra::values(mon)[pixels$cell, , drop = FALSE]
  feats <- model_features(cfg)
  eps <- 1e-6
  bands <- vector("list", 12)
  cells <- pixels[, .(h3 = as.character(cell), elev, iso2)]  # apply_masks keys on `h3`
  for (mo in 1:12) {
    d <- data.table::copy(sv)
    for (v in cfg$chelsa$monthly_vars) d[[paste0(v, "_m")]] <- mv[, sprintf("%s_%02d", v, mo)]
    d[, `:=`(month = mo, lat = pixels$lat, lon = pixels$lon)]
    add_time_effort(d, rep(cfg$standard_effort_hours, nrow(d)))
    ok  <- stats::complete.cases(d[, feats, with = FALSE])
    p   <- rep(NA_real_, nrow(d))
    raw <- predict(m, as.matrix(d[ok, feats, with = FALSE]))
    p[ok] <- plogis(fit$calibration[1] + fit$calibration[2] * qlogis(pmin(pmax(raw, eps), 1 - eps)))
    pr <- data.table::data.table(spp = fit$spp, h3 = cells$h3, month = mo, p_detect = p)
    pr <- apply_masks(pr[!is.na(p_detect)], traits, cells, cfg)
    v  <- rep(NA_real_, terra::ncell(tpl))
    v[as.integer(pr$h3)] <- pr$p_detect
    bands[[mo]] <- v
  }
  r <- terra::rast(tpl, nlyrs = 12)
  terra::values(r) <- do.call(cbind, lapply(bands, function(v) round(v * 100)))
  names(r) <- month.abb
  dir.create(file.path(cfg$out_dir, "rasters"), showWarnings = FALSE, recursive = TRUE)
  f <- file.path(cfg$out_dir, "rasters", sprintf("spp_%s_1km.tif", fit$spp))
  terra::writeRaster(r, f, overwrite = TRUE, filetype = "COG", datatype = "INT1U", NAflag = 255,
                     gdal = c("COMPRESS=ZSTD", "PREDICTOR=2", "OVERVIEW_RESAMPLING=AVERAGE"))
  f
}

#' H3 resolution-8 cells covering the region, with their centre coordinates
#' and the pentad each centre falls in (for data-density tiers).
h3_cells_r8 <- function(pentad_polys) {
  region <- sf::st_sf(geometry = sf::st_union(pentad_polys))
  cells  <- unlist(h3jsr::polygon_to_cells(region, res = 8))
  ctr    <- sf::st_coordinates(h3jsr::cell_to_point(cells))
  dt <- data.table::data.table(h3_8 = cells, lon = ctr[, 1], lat = ctr[, 2])
  for (r in 7:5) dt[[paste0("h3_", r)]] <- h3jsr::get_parent(dt$h3_8, res = r)
  dt[, Pentad := pentad_from_lonlat(lon, lat)]
  dt[]
}

#' Pentad code ("2330_2915") containing a point.
pentad_from_lonlat <- function(lon, lat) {
  f <- function(x) { a <- abs(x); d <- floor(a); m <- floor(round((a - d) * 60, 6) / 5) * 5; list(d, m) }
  la <- f(lat); lo <- f(lon)
  sep <- ifelse(lat < 0 & lon >= 0, "_", ifelse(lat >= 0 & lon >= 0, "c", ifelse(lat < 0, "a", "b")))
  sprintf("%02d%02d%s%02d%02d", la[[1]], la[[2]], sep, lo[[1]], lo[[2]])
}

#' Sample one species' raster at H3-8 centres and summarise to coarser cells.
h3_summaries <- function(raster_file, spp, h3_cells, auc, cards_per_pentad, cfg) {
  if (is.na(raster_file)) return(NULL)
  r <- terra::rast(raster_file)
  v <- terra::extract(r, as.matrix(h3_cells[, .(lon, lat)]))
  v <- as.matrix(v) / 100
  long <- data.table::data.table(h3_8 = rep(h3_cells$h3_8, 12), month = rep(1:12, each = nrow(h3_cells)),
                                 p = as.vector(v))
  long <- merge(long, h3_cells[, .(h3_8, h3_7, h3_6, h3_5, Pentad)], by = "h3_8")
  long <- merge(long, cards_per_pentad, by = "Pentad", all.x = TRUE)
  long[is.na(n_cards_pentad), n_cards_pentad := 0L]
  good_model <- isTRUE(auc >= cfg$tier_auc)
  out <- lapply(8:5, function(res) {
    key <- paste0("h3_", res)
    # Atlas cards behind each cell: sum over the distinct pentads it touches (computed once per cell, not per month).
    cards <- unique(long[, c(key, "Pentad", "n_cards_pentad"), with = FALSE])[
      , .(n_cards = sum(n_cards_pentad)), by = key]
    a <- long[!is.na(p), .(p_mean = mean(p), p_max = max(p)), by = c(key, "month")]
    a <- merge(a, cards, by = key)
    data.table::setnames(a, key, "h3")
    a[, tier := data.table::fifelse(good_model & n_cards >= cfg$tier_min_cards, 1L,
                data.table::fifelse(good_model | n_cards >= cfg$tier_min_cards, 2L, 3L))]
    a[, `:=`(spp = spp, h3_res = res, n_cards = NULL)]
    a[p_max >= cfg$min_p_store]
  })
  data.table::rbindlist(out)
}

#' Write the H3 tables. Resolutions 5 and 6 go to one Parquet file each (loaded into Postgres).
#' Resolutions in `split_res` (7 and 8) are split by their res-5 parent into
#' `h3_r{res}/{h3_r5}.parquet`, the same cut the app's offline packs use.
write_h3_tables <- function(h3_all, h3_cells, cfg, split_res = c(7L, 8L)) {
  dir.create(cfg$out_dir, showWarnings = FALSE, recursive = TRUE)
  cols <- c("spp", "h3", "month", "p_mean", "p_max", "tier")
  files <- character()
  for (res in sort(unique(h3_all$h3_res))) {
    d <- h3_all[h3_res == res, ..cols]
    if (res %in% split_res) {
      parent <- unique(h3_cells[, c(paste0("h3_", res), "h3_5"), with = FALSE])
      data.table::setnames(parent, c("h3", "h3_r5"))
      d <- merge(d, parent, by = "h3")
      dir <- file.path(cfg$out_dir, sprintf("h3_r%d", res))
      unlink(dir, recursive = TRUE); dir.create(dir, recursive = TRUE)
      parts <- split(d, by = "h3_r5", keep.by = FALSE)
      for (k in names(parts)) {
        f <- file.path(dir, paste0(k, ".parquet"))
        arrow::write_parquet(parts[[k]], f)
        files <- c(files, f)
      }
    } else {
      f <- file.path(cfg$out_dir, sprintf("occurrence_h3_r%d.parquet", res))
      arrow::write_parquet(d, f)
      files <- c(files, f)
    }
  }
  files
}

#' 12-panel monthly map from a species raster.
plot_raster_months <- function(raster_file, spp_row, cfg) {
  r <- terra::rast(raster_file)
  d <- data.table::as.data.table(terra::as.data.frame(r, xy = TRUE, na.rm = TRUE))
  d <- data.table::melt(d, id.vars = c("x", "y"), variable.name = "month", value.name = "pct")
  d[, month := factor(month, levels = month.abb)]
  p <- ggplot2::ggplot(d, ggplot2::aes(x, y, fill = pct / 100)) +
    ggplot2::geom_raster() + ggplot2::coord_equal() +
    ggplot2::scale_fill_viridis_c("P(recorded,\n2-h visit)", limits = c(0, 1)) +
    ggplot2::facet_wrap(~month, ncol = 4) +
    ggplot2::labs(title = sprintf("%s (%s)", spp_row$common_name, spp_row$scientific_name),
                  subtitle = "Probability of recording the species in a 2-hour visit, 1 km grid, by month") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.title = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank())
  dir.create(file.path(cfg$out_dir, "maps"), showWarnings = FALSE, recursive = TRUE)
  f <- file.path(cfg$out_dir, "maps", sprintf("spp_%s_1km.png", spp_row$spp))
  ggplot2::ggsave(f, p, width = 9, height = 8, dpi = 120, bg = "white")
  f
}
