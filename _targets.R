# Pipeline: species distribution models on H3 cells.
# Run with targets::tar_make(); inspect with targets::tar_visnetwork().
library(targets)

tar_option_set(
  packages = c("data.table", "sf", "terra", "h3jsr", "lightgbm", "arrow", "ggplot2"),
  format = "rds",
  memory = "transient",
  garbage_collection = TRUE
)

tar_source("R")

list(
  tar_target(config_file, "config/config.yml", format = "file"),
  tar_target(cfg, yaml::read_yaml(config_file)$default),
  # config slices, so a change to model settings does not re-download data
  tar_target(cfg_cards, cfg[c("region", "years", "full_protocol_only", "min_hours")]),
  tar_target(cfg_cov, cfg[c("covariate_res_deg", "chelsa", "dem", "worldcover")]),
  tar_target(species_file, cfg$species_file, format = "file"),
  tar_target(species, data.table::fread(species_file)),
  tar_target(spp, species$spp),

  # one branch per species: every card in the region, detected yes/no
  tar_target(cards, abap_species_cards(spp, cfg_cards), pattern = map(spp), iteration = "list"),

  # the card list is the same for every species; take it from all branches
  tar_target(all_cards, unique(data.table::rbindlist(lapply(cards, function(x)
    x[, .(CardNo, Pentad, month, TotalHours)])), by = "CardNo")),
  tar_target(cards_per_pentad, all_cards[, .(n_cards_pentad = .N), by = Pentad]),
  tar_target(pentads, sort(unique(all_cards$Pentad))),

  # grids
  tar_target(pentad_polys, pentad_polygons(pentads)),
  tar_target(grid, h3_grid(pentads, cfg$h3_res)),

  # covariates on a ~1 km template, then per pentad and per H3 cell
  tar_target(template, terra::wrap(make_template(pentads, cfg_cov$covariate_res_deg))),
  tar_target(static_stack, build_static_stack(cfg_cov, terra::unwrap(template))),
  tar_target(monthly_stack, build_monthly_stack(cfg_cov, terra::unwrap(template))),
  tar_target(pentad_static, summarise_polygons(static_stack, pentad_polys, "Pentad")),
  tar_target(pentad_monthly, monthly_long(summarise_polygons(monthly_stack, pentad_polys, "Pentad"),
                                          "Pentad", cfg_cov$chelsa$monthly_vars)),
  tar_target(h3_static, merge(summarise_polygons(static_stack, grid, "h3"),
    data.table::as.data.table(sf::st_drop_geometry(grid))[, .(h3, lat, lon)], by = "h3")),
  tar_target(h3_monthly, monthly_long(summarise_polygons(monthly_stack, grid, "h3"),
                                      "h3", cfg_cov$chelsa$monthly_vars)),

  # models, one per species
  tar_target(fits, fit_species(cards, pentad_static, pentad_monthly, cfg),
             pattern = map(cards), iteration = "list"),
  tar_target(metrics, data.table::rbindlist(lapply(fits, `[[`, "metrics"))),
  tar_target(preds, predict_species(fits, h3_static, h3_monthly, cfg),
             pattern = map(fits), iteration = "list"),
  tar_target(pred_all, data.table::rbindlist(preds)),

  # expert rules from the species knowledge base (committed sheet snapshot)
  tar_target(traits_file, cfg$knowledge$traits_file, format = "file"),
  tar_target(traits, read_traits(traits_file)),
  tar_target(admin0_file, {
    f <- file.path("data", "cache", "ne_10m_admin_0_countries.geojson")
    dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
    if (!file.exists(f)) utils::download.file(cfg$admin0_url, f, mode = "wb", quiet = TRUE)
    f
  }, format = "file"),
  tar_target(cells, merge(h3_static[, .(h3, elev)], h3_countries(grid, admin0_file), by = "h3")),
  tar_target(pred_masked, apply_masks(pred_all, traits, cells, cfg)),

  # outputs
  tar_target(pred_tiered, add_tiers(pred_masked, metrics, grid, cards_per_pentad, cfg)),
  tar_target(status, occurrence_status(pred_masked)),
  tar_target(output_files, write_outputs(pred_tiered, status, metrics, species, cfg),
             format = "file"),
  tar_target(modelled, species[spp %in% unique(pred_masked$spp)]),
  tar_target(map_files, vapply(seq_len(nrow(modelled)), function(i)
    plot_species_months(pred_masked, grid, modelled[i], cfg), ""), format = "file")
)
