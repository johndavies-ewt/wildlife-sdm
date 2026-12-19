# Pentads and H3 cells ------------------------------------------------------
#
# SABAP2 pentads are 5 x 5 arc-minute squares named "LLMMxLLMM": latitude
# degrees and minutes, a hemisphere letter, then longitude degrees and minutes.
# "_" = south/east, "c" = north/east, "a" = south/west, "b" = north/west.
# "2330_2915" = 23 deg 30' S, 29 deg 15' E, the pentad's NW corner.

pentad_corner <- function(pentad) {
  sep  <- substr(pentad, 5, 5)
  lat  <- as.numeric(substr(pentad, 1, 2)) + as.numeric(substr(pentad, 3, 4)) / 60
  lon  <- as.numeric(substr(pentad, 6, 7)) + as.numeric(substr(pentad, 8, 9)) / 60
  lat  <- ifelse(sep %in% c("_", "a"), -lat, lat)
  lon  <- ifelse(sep %in% c("a", "b"), -lon, lon)
  list(lat = lat, lon = lon)
}

pentad_centre <- function(pentad) {
  b <- pentad_bounds(pentad)
  list(lat = (b$ymin + b$ymax) / 2, lon = (b$xmin + b$xmax) / 2)
}

#' Pentad bounding boxes. The named corner is the one nearest the equator
#' and the Greenwich meridian, so squares extend away from both.
pentad_bounds <- function(pentad) {
  c0 <- pentad_corner(pentad)
  s  <- 5 / 60
  ylo <- ifelse(c0$lat <= 0, c0$lat - s, c0$lat)
  xlo <- ifelse(c0$lon >= 0, c0$lon, c0$lon - s)
  list(xmin = xlo, xmax = xlo + s, ymin = ylo, ymax = ylo + s)
}

#' Pentad polygons (sf) for a vector of pentad codes.
pentad_polygons <- function(pentads) {
  pentads <- unique(pentads)
  b <- pentad_bounds(pentads)
  polys <- lapply(seq_along(pentads), function(i) {
    sf::st_polygon(list(matrix(c(b$xmin[i], b$ymin[i], b$xmax[i], b$ymin[i],
                                 b$xmax[i], b$ymax[i], b$xmin[i], b$ymax[i],
                                 b$xmin[i], b$ymin[i]), ncol = 2, byrow = TRUE)))
  })
  sf::st_sf(Pentad = pentads, geometry = sf::st_sfc(polys, crs = 4326))
}

#' H3 cells (at `res`) whose centres fall inside the union of the pentads.
h3_grid <- function(pentads, res) {
  region <- sf::st_union(pentad_polygons(pentads))
  cells  <- unlist(h3jsr::polygon_to_cells(sf::st_sf(geometry = region), res = res))
  hex    <- h3jsr::cell_to_polygon(cells, simple = FALSE)
  hex$h3 <- cells
  ctr    <- sf::st_coordinates(h3jsr::cell_to_point(cells))
  hex$lon <- ctr[, 1]
  hex$lat <- ctr[, 2]
  # the pentad that contains each cell centre, for data-density tiers
  pp <- pentad_polygons(pentads)
  idx <- sf::st_within(sf::st_as_sf(data.frame(lon = hex$lon, lat = hex$lat),
                                    coords = c("lon", "lat"), crs = 4326), pp)
  hex$Pentad <- pp$Pentad[vapply(idx, function(i) if (length(i)) i[1] else NA_integer_, 1L)]
  hex[, c("h3", "lon", "lat", "Pentad", "geometry")]
}
