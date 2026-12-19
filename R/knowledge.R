# Species knowledge base: expert rules that guide the maps ----------------------
#
# The rules are curated in the Google Sheet "Species knowledge base" (Drive
# folder "Wildlife SDM"). scripts/snapshot_knowledge.R copies the sheet into
# knowledge/species_traits.csv (plus a dated copy), and the pipeline only
# reads that committed file, so every run is reproducible.
#
# mask_mode per species:
#   none  - model output is used as is
#   soft  - outside the elevation band (+/- elev_buffer_m) or checklist
#           countries, probability is multiplied by soft_factor
#   hard  - outside the elevation band, checklist countries or required
#           habitat, probability is set to 0

read_traits <- function(path) {
  tr <- data.table::fread(path, colClasses = "character", na.strings = c("", "NA"))
  tr[, spp := as.integer(spp)]
  num <- c("elev_min_m", "elev_max_m", "sensitivity")
  tr[, (num) := lapply(.SD, as.numeric), .SDcols = num]
  tr[is.na(mask_mode), mask_mode := "none"]
  tr[, habitat_required := toupper(habitat_required) %in% c("TRUE", "YES", "1")]
  tr[]
}

split_list <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character())
  trimws(strsplit(x, ",")[[1]])
}

#' Country (ISO2) for each H3 cell centre, from Natural Earth admin-0.
h3_countries <- function(grid, admin0_path) {
  adm <- sf::st_read(admin0_path, quiet = TRUE)
  iso <- if ("ISO_A2_EH" %in% names(adm)) adm$ISO_A2_EH else adm$ISO_A2
  pts <- sf::st_as_sf(sf::st_drop_geometry(grid)[, c("h3", "lon", "lat")],
                      coords = c("lon", "lat"), crs = 4326)
  hit <- sf::st_within(pts, sf::st_make_valid(adm))
  data.table::data.table(h3 = grid$h3,
    iso2 = vapply(hit, function(i) if (length(i)) iso[i[1]] else NA_character_, ""))
}

#' Apply the expert rules to one species' predictions.
#' `cells` holds h3, elev, iso2 and any habitat fractions named hab_<code>.
apply_masks <- function(pred, traits, cells, cfg) {
  pred <- data.table::copy(pred)
  pred[, p_model := p_detect]
  pred[, mask_reason := NA_character_]
  out <- lapply(split(pred, by = "spp"), function(d) {
    t <- traits[spp == d$spp[1]]
    if (nrow(t) == 0 || t$mask_mode == "none") return(d)
    d <- merge(d, cells, by = "h3", all.x = TRUE)
    hard <- t$mask_mode == "hard"
    buf  <- if (hard) 0 else cfg$masks$elev_buffer_m
    outside <- rep(FALSE, nrow(d)); why <- rep(NA_character_, nrow(d))
    if (!is.na(t$elev_min_m)) {
      o <- !is.na(d$elev) & d$elev < t$elev_min_m - buf
      why[o & !outside] <- "below elevation range"; outside <- outside | o
    }
    if (!is.na(t$elev_max_m)) {
      o <- !is.na(d$elev) & d$elev > t$elev_max_m + buf
      why[o & !outside] <- "above elevation range"; outside <- outside | o
    }
    ctry <- split_list(t$countries_present)
    if (length(ctry)) {
      o <- !is.na(d$iso2) & !(d$iso2 %in% ctry)
      why[o & !outside] <- "country not on checklist"; outside <- outside | o
    }
    if (hard && isTRUE(t$habitat_required)) {
      codes <- c(split_list(t$habitat_primary), split_list(t$habitat_secondary))
      cols  <- intersect(paste0("hab_", codes), names(d))
      if (length(cols)) {
        hab <- rowSums(d[, cols, with = FALSE], na.rm = TRUE)
        o <- hab < cfg$masks$min_habitat_fraction
        why[o & !outside] <- "required habitat absent"; outside <- outside | o
      } else {
        warning("Species ", t$spp, ": habitat layers for ", paste(codes, collapse = ", "),
                " are not built yet; habitat mask skipped")
      }
    }
    d[outside, p_detect := if (hard) 0 else p_detect * cfg$masks$soft_factor]
    d[outside, mask_reason := why[outside]]
    d[, names(pred), with = FALSE]
  })
  data.table::rbindlist(out)
}
