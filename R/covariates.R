# Environmental covariates ----------------------------------------------------
#
# Every layer is brought onto one ~1 km template raster covering the study
# region, then summarised (mean) over each pentad (for model fitting) and each
# H3 cell (for prediction). Remote files are read in place through GDAL's
# /vsicurl/, so only the part covering the region is downloaded.
#
# Sources (all open licences):
#   CHELSA V2.1 climatologies 1981-2010  (Karger et al. 2017, Sci Data)
#   Copernicus GLO-90 DEM                (ESA / Copernicus, AWS open data)
#   ESA WorldCover 2021 v200             (Zanaga et al. 2022, AWS open data)
#
# To add a layer: write a function that returns a SpatRaster on `template`
# and add it to `build_static_stack()` or `build_monthly_stack()`.

vsicurl <- function(url) paste0("/vsicurl/", url)

#' Template raster: the pentads' bounding box plus a small buffer.
make_template <- function(pentads, res_deg) {
  b <- pentad_bounds(unique(pentads))
  e <- terra::ext(min(b$xmin) - 0.1, max(b$xmax) + 0.1,
                  min(b$ymin) - 0.1, max(b$ymax) + 0.1)
  terra::rast(e, resolution = res_deg, crs = "EPSG:4326")
}

# --- climate -----------------------------------------------------------------

chelsa_url <- function(base, var, month = NULL) {
  if (is.null(month)) {
    sprintf("%s/bio/CHELSA_%s_1981-2010_V.2.1.tif", base, var)
  } else {
    sprintf("%s/%s/CHELSA_%s_%02d_1981-2010_V.2.1.tif", base, var, var, month)
  }
}

read_remote_on_template <- function(url, template, method = "bilinear") {
  r <- terra::rast(vsicurl(url))
  r <- terra::crop(r, terra::ext(template), snap = "out")
  terra::resample(r, template, method = method)
}

chelsa_annual <- function(cfg, template) {
  layers <- lapply(cfg$chelsa$annual_vars, function(v) {
    read_remote_on_template(chelsa_url(cfg$chelsa$base_url, v), template)
  })
  s <- terra::rast(layers)
  names(s) <- cfg$chelsa$annual_vars
  s
}

chelsa_monthly <- function(cfg, template) {
  out <- list()
  for (v in cfg$chelsa$monthly_vars) for (m in 1:12) {
    out[[sprintf("%s_%02d", v, m)]] <-
      read_remote_on_template(chelsa_url(cfg$chelsa$base_url, v, m), template)
  }
  s <- terra::rast(out)
  names(s) <- names(out)
  s
}

# --- terrain -----------------------------------------------------------------

dem_tile_url <- function(base, lat_s, lon_w) {
  ns <- ifelse(lat_s < 0, "S", "N"); ew <- ifelse(lon_w < 0, "W", "E")
  id <- sprintf("Copernicus_DSM_COG_30_%s%02d_00_%s%03d_00_DEM", ns, abs(lat_s), ew, abs(lon_w))
  sprintf("%s/%s/%s.tif", base, id, id)
}

dem_layers <- function(cfg, template) {
  e <- terra::ext(template)
  grid <- expand.grid(lat = floor(e$ymin):(ceiling(e$ymax) - 1),
                      lon = floor(e$xmin):(ceiling(e$xmax) - 1))
  tiles <- lapply(seq_len(nrow(grid)), function(i) {
    u <- dem_tile_url(cfg$dem$base_url, grid$lat[i], grid$lon[i])
    tryCatch(terra::rast(vsicurl(u)), error = function(err) NULL)  # sea tiles do not exist
  })
  tiles <- Filter(Negate(is.null), tiles)
  dem90 <- terra::merge(terra::sprc(tiles))
  elev  <- terra::resample(dem90, template, method = "average")
  tri   <- terra::terrain(dem90, v = "TRI")
  tri   <- terra::resample(tri, template, method = "average")
  s <- c(elev, tri)
  names(s) <- c("elev", "tri")
  s
}

# --- land cover --------------------------------------------------------------

worldcover_classes <- c(tree = 10, shrub = 20, grass = 30, crop = 40, built = 50,
                        bare = 60, water = 80, wetland = 90, mangrove = 95)

worldcover_layers <- function(cfg, template) {
  e <- terra::ext(template)
  lat0 <- seq(floor(e$ymin / 3) * 3, ceiling(e$ymax / 3) * 3 - 3, by = 3)
  lon0 <- seq(floor(e$xmin / 3) * 3, ceiling(e$xmax / 3) * 3 - 3, by = 3)
  g <- expand.grid(lat = lat0, lon = lon0)
  urls <- sprintf("%s/ESA_WorldCover_10m_2021_v200_%s%02d%s%03d_Map.tif",
                  cfg$worldcover$base_url,
                  ifelse(g$lat < 0, "S", "N"), abs(g$lat),
                  ifelse(g$lon < 0, "W", "E"), abs(g$lon))
  # read COG overviews at a coarse resolution instead of the 10 m data
  out <- tempfile(fileext = ".tif")
  sf::gdal_utils("warp", source = vsicurl(urls), destination = out,
                 options = c("-te", e$xmin, e$ymin, e$xmax, e$ymax,
                             "-tr", cfg$worldcover$read_res_deg, cfg$worldcover$read_res_deg,
                             "-r", "near", "-ovr", "AUTO", "-ot", "Byte",
                             "-co", "COMPRESS=DEFLATE"))
  lc <- terra::rast(out)
  fr <- lapply(names(worldcover_classes), function(k) {
    terra::resample(lc == worldcover_classes[[k]], template, method = "average")
  })
  s <- terra::rast(fr)
  names(s) <- paste0("lc_", names(worldcover_classes))
  # distance (km) to open water or herbaceous wetland
  wet <- (s$lc_water + s$lc_wetland) > 0.02
  wet <- terra::classify(wet, cbind(0, NA))
  dist <- terra::distance(wet) / 1000
  names(dist) <- "dist_water_km"
  c(s, dist)
}

# --- assemble and summarise --------------------------------------------------

build_static_stack <- function(cfg, template) {
  s <- c(chelsa_annual(cfg, template), dem_layers(cfg, template),
         worldcover_layers(cfg, template))
  terra::wrap(s)  # wrapped so targets can store it
}

build_monthly_stack <- function(cfg, template) {
  terra::wrap(chelsa_monthly(cfg, template))
}

#' Mean of each layer over each polygon; returns a data.table keyed by `id_col`.
summarise_polygons <- function(stack, polys, id_col) {
  s <- terra::unwrap(stack)
  v <- terra::extract(s, terra::vect(polys), fun = mean, na.rm = TRUE, ID = FALSE)
  dt <- data.table::as.data.table(v)
  dt[, (id_col) := polys[[id_col]]]
  data.table::setcolorder(dt, id_col)
  dt[]
}

#' Monthly layers (e.g. tas_01..tas_12) to long format: one row per id x month.
monthly_long <- function(wide, id_col, vars) {
  long <- data.table::rbindlist(lapply(1:12, function(m) {
    cols <- sprintf("%s_%02d", vars, m)
    d <- wide[, c(id_col, cols), with = FALSE]
    data.table::setnames(d, cols, paste0(vars, "_m"))
    d[, month := m]
    d
  }))
  long[]
}
