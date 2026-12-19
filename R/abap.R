# Download African Bird Atlas Project (SABAP2) cards ----------------------
#
# One call per species and region returns every card in the region
# (inclnull = 1), with the species' sequence number where it was recorded
# and "-" where it was not. That gives detection / non-detection data with
# effort for each card. The endpoint is the one the ABAP R package uses
# (github.com/AfricaBirdData/ABAP, getAbapData()).
#
# Data licence: CC-BY 4.0 (GBIF dataset 906e6978-e292-4a8b-9c39-adf6bb0f3323).
# Cite: Brooks et al. (2022) Ostrich, doi:10.2989/00306525.2022.2125097.

abap_cards_url <- function(spp, region_type, region, years = NULL) {
  base <- "https://api.birdmap.africa/sabap2/v2/cards/species/85ee37929696cba93e1cdda4dbb3f93a"
  url <- sprintf("%s/%s/%s/%s?format=csv&inclnull=1",
                 base, spp, region_type, utils::URLencode(region, reserved = TRUE))
  if (!is.null(years)) url <- paste0(url, "&year=", paste(years, collapse = ","))
  url
}

#' Download all cards for one species in one region.
#' Returns a data.table with one row per card and a logical `detected`.
abap_download_species <- function(spp, region_type, region, years) {
  url <- abap_cards_url(spp, region_type, region, years)
  resp <- httr2::request(url) |>
    httr2::req_retry(max_tries = 5, backoff = function(i) 5 * i) |>
    httr2::req_timeout(600) |>
    httr2::req_perform()
  txt <- httr2::resp_body_string(resp)
  dt <- data.table::fread(text = txt, colClasses = "character")
  if (nrow(dt) == 0) stop("No cards returned for species ", spp, " in ", region)
  dt[, `:=`(
    spp      = as.integer(spp),
    region   = region,
    detected = Spp != "-"
  )]
  dt[, .(CardNo, Pentad, StartDate, EndDate, ObserverNo,
         TotalHours = as.numeric(TotalHours), TotalSpp = as.integer(TotalSpp),
         AllHabitats = as.integer(AllHabitats), spp, region, detected)]
}

#' Download one species across all configured regions and years, then clean.
abap_species_cards <- function(spp, cfg) {
  years <- seq(cfg$years[[1]], cfg$years[[2]])
  out <- data.table::rbindlist(lapply(cfg$region$names, function(r) {
    abap_download_species(spp, cfg$region$type, r, years)
  }))
  clean_cards(out, cfg)
}

#' Keep full-protocol cards with known effort; add month and pentad centre.
clean_cards <- function(dt, cfg) {
  dt <- data.table::copy(dt)
  dt[, StartDate := as.Date(StartDate)]
  dt <- dt[!is.na(StartDate) & !is.na(TotalHours)]
  if (isTRUE(cfg$full_protocol_only)) dt <- dt[TotalHours >= cfg$min_hours]
  dt <- unique(dt, by = c("CardNo", "spp"))
  dt[, month := as.integer(format(StartDate, "%m"))]
  dt[, year := as.integer(format(StartDate, "%Y"))]
  dt <- dt[year >= cfg$years[[1]] & year <= cfg$years[[2]]]
  ctr <- pentad_centre(dt$Pentad)
  dt[, `:=`(lat = ctr$lat, lon = ctr$lon)]
  dt[]
}
