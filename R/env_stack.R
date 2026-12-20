# Environment stack -----------------------------------------------------------
#
# Every environmental variable is built once per stack version onto one H3 grid
# and saved as its own set of Parquet files:
#
#   env/<version>/cells.parquet                      h3, h3_part, lon, lat, iso3
#   env/<version>/catalogue.csv                      one row per variable
#   env/<version>/<variable>/<h3_part>.parquet       h3, value [, month]
#
# Values are stored as integers with a fixed scale and offset per variable
# (physical value = value * scale + offset), never as ranks, so stack versions
# stay comparable. 255 (uint8) or 65535 (uint16) means no data.
#
# Rasters are processed at ~1 km (and ~250 m for terrain and land cover), then
# summarised to H3 by assigning each 1 km pixel to the cell that holds its
# centre. That works for H3 res 7 (about six pixels per cell). Finer
# resolutions (8, 9) need finer working rasters; set work_res_deg accordingly.
#
# Read a stack with env_load().

env_na <- c(uint8 = 255L, uint16 = 65535L)

read_env_config <- function(path = "config/env.yml") {
  cfg <- yaml::read_yaml(path)$default
  # snap working resolutions to exact fractions of a degree so grids nest
  snap_res <- function(x) { d <- round(1 / x); if (abs(x - 1 / d) < 1e-6) 1 / d else x }
  cfg$work_res_deg <- snap_res(cfg$work_res_deg)
  cfg$fine_res_deg <- snap_res(cfg$fine_res_deg)
  # Machine-specific folders come from environment variables (set them in .Renviron),
  # so the same config works on any computer, e.g. with the stack on Google Drive:
  #   WSDM_ENV_DIR  where the finished stack is written (default: out_dir in env.yml)
  #   WSDM_GEE_DIR  the Drive folder the Earth Engine script exports to
  #                 (default: <gee_dir>/<gee_account>)
  if (nzchar(Sys.getenv("WSDM_ENV_DIR"))) cfg$out_dir <- Sys.getenv("WSDM_ENV_DIR")
  cfg$gee_dir <- if (nzchar(Sys.getenv("WSDM_GEE_DIR"))) Sys.getenv("WSDM_GEE_DIR") else
    file.path(cfg$gee_dir, cfg$gee_account)   # keep non-commercial and commercial exports apart
  cfg$layers <- data.table::fread(cfg$layers_file)
  # Earth Engine layers are built only once their GeoTIFFs are in gee_dir
  gee <- unique(cfg$layers$builder[startsWith(cfg$layers$builder, "gee_")])
  missing <- gee[vapply(gee, function(b) length(gee_files(cfg, sub("^gee_", "", b))) == 0, logical(1))]
  if (length(missing)) {
    message("Skipping Earth Engine layers not yet exported: ", paste(missing, collapse = ", "),
            " (run scripts/gee/export_env_layers.js and put the files in ", cfg$gee_dir, ")")
    cfg$layers <- cfg$layers[!builder %in% missing]
  }
  cfg
}

#' Union of the region's countries (Natural Earth admin 0).
env_region <- function(cfg, admin0_file) {
  a0 <- sf::st_read(admin0_file, quiet = TRUE)
  a0 <- a0[a0$ADM0_A3 %in% cfg$region_adm0_a3, c("ADM0_A3")]
  if (nrow(a0) != length(cfg$region_adm0_a3))
    stop("Region countries not all found in admin 0: ", paste(setdiff(cfg$region_adm0_a3, a0$ADM0_A3), collapse = ", "))
  sf::sf_use_s2(FALSE)
  a0 <- sf::st_make_valid(a0)
  # drop outlying islands (e.g. South Africa's Prince Edward Islands) outside the clip box
  if (!is.null(cfg$clip_bbox)) {
    bb <- sf::st_bbox(c(xmin = cfg$clip_bbox[1], ymin = cfg$clip_bbox[2],
                        xmax = cfg$clip_bbox[3], ymax = cfg$clip_bbox[4]), crs = sf::st_crs(4326))
    a0 <- suppressWarnings(sf::st_crop(a0, bb))
  }
  a0
}

#' ~1 km template covering the region, snapped to the CHELSA 30" grid.
env_template <- function(region, res_deg) {
  if (abs(res_deg - 1 / 120) < 1e-6) res_deg <- 1 / 120   # exact 30 arc-seconds, the CHELSA grid
  b <- sf::st_bbox(region)
  snap <- function(x, f) f(x / res_deg) * res_deg
  e <- terra::ext(snap(b$xmin, floor), snap(b$xmax, ceiling), snap(b$ymin, floor), snap(b$ymax, ceiling))
  terra::rast(e, resolution = res_deg, crs = "EPSG:4326")
}

#' Pixel index: every template pixel inside the region, with its H3 cell.
#' Built once and reused for every variable.
env_pixel_index <- function(template, region, h3_res, partition_res) {
  iso <- terra::rasterize(terra::vect(region), template, field = "ADM0_A3")
  cells <- which(!is.na(terra::values(iso)[, 1]))
  xy <- terra::xyFromCell(template, cells)
  pts <- sf::st_as_sf(data.frame(x = xy[, 1], y = xy[, 2]), coords = c("x", "y"), crs = 4326)
  h3 <- h3jsr::point_to_cell(pts, res = h3_res)
  lev <- levels(iso)[[1]]
  data.table::data.table(pixel = cells, h3 = h3,
                         iso3 = lev[[2]][match(terra::values(iso)[cells, 1], lev[[1]])])
}

#' One row per H3 cell: centre, partition parent and majority country.
env_cells <- function(pixel_index, partition_res) {
  cells <- pixel_index[, .(n_pixels = .N, iso3 = names(which.max(table(iso3)))), by = h3]
  ctr <- sf::st_coordinates(h3jsr::cell_to_point(cells$h3))
  cells[, `:=`(lon = ctr[, 1], lat = ctr[, 2],
               h3_part = h3jsr::get_parent(h3, res = partition_res))]
  data.table::setcolorder(cells, c("h3", "h3_part", "lon", "lat", "iso3", "n_pixels"))
  cells[]
}

# --- layer builders: each returns a SpatRaster on the template ----------------
# Layer names must match `variable` in config/env_layers.csv (monthly layers as
# <variable>_01 .. <variable>_12).

build_chelsa <- function(cfg, template, vars) {
  s <- terra::rast(lapply(vars, function(v) {
    read_remote_on_template(chelsa_url(cfg$chelsa$base_url, v), template)
  }))
  names(s) <- vars
  s
}

build_chelsa_monthly <- function(cfg, template, vars) {
  out <- list()
  for (v in vars) for (m in 1:12) {
    out[[sprintf("%s_%02d", v, m)]] <- read_remote_on_template(chelsa_url(cfg$chelsa$base_url, v, m), template)
  }
  s <- terra::rast(out)
  names(s) <- names(out)
  s
}

#' Warp remote tiles (read from COG overviews where possible) to a grid.
warp_tiles <- function(urls, e, res, resampling, type = "Float32") {
  out <- tempfile(fileext = ".tif")
  sf::gdal_utils("warp", source = vsicurl(urls), destination = out,
                 options = c("-te", e$xmin, e$ymin, e$xmax, e$ymax, "-tr", res, res,
                             "-r", resampling, "-ovr", "AUTO", "-ot", type,
                             "-co", "COMPRESS=DEFLATE", "-co", "TILED=YES",
                             "-wo", "NUM_THREADS=ALL_CPUS", "-multi"))
  terra::rast(out)
}

existing_urls <- function(urls) {
  ok <- vapply(urls, function(u) {
    isTRUE(tryCatch({ terra::rast(vsicurl(u)); TRUE }, error = function(err) FALSE))
  }, logical(1))
  urls[ok]
}

build_dem <- function(cfg, template, fine_res) {
  e <- terra::ext(template)
  g <- expand.grid(lat = floor(e$ymin):(ceiling(e$ymax) - 1), lon = floor(e$xmin):(ceiling(e$xmax) - 1))
  urls <- existing_urls(dem_tile_url(cfg$dem$base_url, g$lat, g$lon))  # sea tiles do not exist
  dem <- warp_tiles(urls, e, fine_res, "average")
  fact <- round(terra::res(template)[1] / fine_res)
  elev <- terra::resample(terra::aggregate(dem, fact, mean, na.rm = TRUE), template)
  elev_sd <- terra::resample(terra::aggregate(dem, fact, sd, na.rm = TRUE), template)
  tri <- terra::terrain(dem, v = "TRI")
  tri <- terra::resample(terra::aggregate(tri, fact, mean, na.rm = TRUE), template)
  s <- c(elev, elev_sd, tri)
  names(s) <- c("elev", "elev_sd", "tri")
  s
}

build_worldcover <- function(cfg, template, fine_res) {
  e <- terra::ext(template)
  lat0 <- seq(floor(e$ymin / 3) * 3, ceiling(e$ymax / 3) * 3 - 3, by = 3)
  lon0 <- seq(floor(e$xmin / 3) * 3, ceiling(e$xmax / 3) * 3 - 3, by = 3)
  g <- expand.grid(lat = lat0, lon = lon0)
  urls <- sprintf("%s/ESA_WorldCover_10m_2021_v200_%s%02d%s%03d_Map.tif", cfg$worldcover$base_url,
                  ifelse(g$lat < 0, "S", "N"), abs(g$lat), ifelse(g$lon < 0, "W", "E"), abs(g$lon))
  lc <- warp_tiles(existing_urls(urls), e, fine_res, "near", type = "Byte")
  fact <- round(terra::res(template)[1] / fine_res)
  fr <- lapply(names(worldcover_classes), function(k) {
    terra::resample(terra::aggregate(lc == worldcover_classes[[k]], fact, mean, na.rm = TRUE), template)
  })
  s <- terra::rast(fr)
  names(s) <- paste0("lc_", names(worldcover_classes))
  wet <- (s$lc_water + s$lc_wetland) > 0.02
  wet <- terra::classify(wet, cbind(0, NA))
  dist <- terra::distance(wet) / 1000
  names(dist) <- "dist_water_km"
  c(s, dist)
}

#' Earth Engine export (scripts/gee/export_env_layers.js) on the template grid.
#' Exports store values x 10 (water, canopy) or x 10000 (NDVI).
#' Files of one Earth Engine export: <name>.tif, <name>_<account>.tif, or the tiles
#' <name>_<account>-0000000000-0000000000.tif that Earth Engine writes for large exports.
gee_files <- function(cfg, name) {
  f <- list.files(cfg$gee_dir, full.names = TRUE,
                  pattern = sprintf("^%s(_%s)?(-[0-9]+-[0-9]+)?\\.tif$", name, cfg$gee_account))
  sort(f)
}

build_gee <- function(cfg, template, builder, vars) {
  name <- sub("^gee_", "", builder)
  r <- terra::vrt(gee_files(cfg, name))   # one file, or the tiles Earth Engine splits a big export into
  r <- r / if (name == "ndvi") 10000 else 10
  if (!terra::compareGeom(r, template, stopOnError = FALSE)) r <- terra::resample(r, template, method = "bilinear")
  names(r) <- if (name == "ndvi") sprintf("ndvi_%02d", 1:12) else vars
  r
}

#' Build all layers that one builder makes and save them as one GeoTIFF
#' (kept on disk, not in memory). Returns the file path.
build_layers <- function(builder, cfg, layer_vars, template) {
  vars <- layer_vars$variable[layer_vars$builder == builder]
  r <- switch(builder,
    chelsa = build_chelsa(cfg, template, vars),
    chelsa_monthly = build_chelsa_monthly(cfg, template, vars),
    dem = build_dem(cfg, template, cfg$fine_res_deg),
    worldcover = build_worldcover(cfg, template, cfg$fine_res_deg),
    if (startsWith(builder, "gee_")) build_gee(cfg, template, builder, vars) else stop("Unknown builder: ", builder))
  dir <- file.path("data/cache/env_build", cfg$version)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(dir, paste0(builder, ".tif"))
  terra::writeRaster(r, f, overwrite = TRUE, datatype = "FLT4S",
                     gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3", "TILED=YES"))
  f
}

# --- summarise to H3 and write -----------------------------------------------

encode_values <- function(x, type, scale, offset) {
  v <- round((x - offset) / scale)
  na <- env_na[[type]]
  if (any(v < 0 | v >= na, na.rm = TRUE))
    warning(sprintf("%d values outside the %s range were clamped", sum(v < 0 | v >= na, na.rm = TRUE), type))
  v <- pmin(pmax(v, 0), na - 1)
  v[is.na(v)] <- na
  as.integer(v)
}

#' Mean of each layer over each H3 cell, encoded and written one variable at a
#' time. Returns the files written.
write_env_layers <- function(layer_file, pixel_index, cells, cfg) {
  r <- terra::rast(layer_file)
  parts <- cells[, .(h3, h3_part)]
  files <- character()
  for (nm in names(r)) {
    var <- sub("_[0-9]{2}$", "", nm)
    meta <- cfg$layers[variable == var]
    if (nrow(meta) != 1) stop("Layer ", nm, " is not in the catalogue")
    month <- if (isTRUE(meta$monthly)) as.integer(sub(".*_", "", nm)) else NA_integer_
    d <- data.table::data.table(h3 = pixel_index$h3, x = r[[nm]][pixel_index$pixel][[1]])  # pixels inside the region
    d <- d[, .(x = mean(x, na.rm = TRUE)), by = h3]
    d[is.nan(x), x := NA_real_]
    d[, value := encode_values(x, meta$type, meta$scale, meta$offset)][, x := NULL]
    if (!is.na(month)) d[, month := month]
    d <- merge(d, parts, by = "h3")
    dir <- file.path(cfg$out_dir, cfg$version, var)
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    for (p in unique(d$h3_part)) {
      f <- file.path(dir, if (is.na(month)) sprintf("%s.parquet", p) else sprintf("%s_m%02d.parquet", p, month))
      arrow::write_parquet(d[h3_part == p, !"h3_part"], f)
      files <- c(files, f)
    }
  }
  files
}

write_env_cells <- function(cells, cfg) {
  dir <- file.path(cfg$out_dir, cfg$version)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(dir, "cells.parquet")
  arrow::write_parquet(cells, f)
  f
}

write_env_catalogue <- function(cfg, layer_files) {
  dir <- file.path(cfg$out_dir, cfg$version)
  cat <- data.table::copy(cfg$layers)
  cat[startsWith(builder, "gee_"), gee_account := cfg$gee_account]
  cat[, `:=`(stack_version = cfg$version, h3_res = cfg$h3_res, partition_res = cfg$partition_res,
             na_value = env_na[type], built = format(Sys.Date()))]
  f <- file.path(dir, "catalogue.csv")
  data.table::fwrite(cat, f)
  f
}

# --- reading -------------------------------------------------------------------

#' Load variables from an environment stack.
#'
#' @param vars Variable names from the catalogue (e.g. c("bio1", "elev", "tas")).
#' @param cells Optional character vector of H3 cells; NULL loads the whole stack.
#' @param stack_dir Path to one stack version, e.g. "env/env_2026_12_r7".
#' @return A list with `static` (one row per cell, one column per variable) and,
#'   if any monthly variable was asked for, `monthly` (one row per cell and month).
#'   Values are in physical units.
env_load <- function(vars, cells = NULL, stack_dir) {
  cat <- data.table::fread(file.path(stack_dir, "catalogue.csv"))
  miss <- setdiff(vars, cat$variable)
  if (length(miss)) stop("Not in the catalogue: ", paste(miss, collapse = ", "))
  cell_tab <- data.table::as.data.table(arrow::read_parquet(file.path(stack_dir, "cells.parquet")))
  if (!is.null(cells)) cell_tab <- cell_tab[h3 %in% cells]
  parts <- unique(cell_tab$h3_part)
  read_var <- function(v) {
    m <- cat[variable == v]
    fs <- list.files(file.path(stack_dir, v), pattern = "\\.parquet$", full.names = TRUE)
    fs <- fs[sub("(_m[0-9]{2})?\\.parquet$", "", basename(fs)) %in% parts]
    d <- data.table::rbindlist(lapply(fs, function(f) data.table::as.data.table(arrow::read_parquet(f))))
    if (!is.null(cells)) d <- d[h3 %in% cells]
    d[, value := data.table::fifelse(value == m$na_value, NA_real_, value * m$scale + m$offset)]
    data.table::setnames(d, "value", v)
    d
  }
  static_vars <- vars[!cat[match(vars, variable), monthly]]
  monthly_vars <- vars[cat[match(vars, variable), monthly]]
  out <- list(static = cell_tab[, .(h3, lon, lat, iso3)])
  for (v in static_vars) out$static <- merge(out$static, read_var(v), by = "h3", all.x = TRUE)
  if (length(monthly_vars)) {
    mon <- data.table::CJ(h3 = cell_tab$h3, month = 1:12)
    for (v in monthly_vars) mon <- merge(mon, read_var(v), by = c("h3", "month"), all.x = TRUE)
    out$monthly <- mon
  }
  out
}
