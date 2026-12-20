# Pipeline: species models on the H3 environment stack, inside each species' range.
# Run from R with:  Sys.setenv(TAR_PROJECT = "sdm"); targets::tar_make()
# Needs a built stack (Sys.setenv(TAR_PROJECT = "env"); targets::tar_make()).
library(targets)

tar_option_set(
  packages = c("data.table", "sf", "h3jsr", "lightgbm", "arrow", "ggplot2"),
  format = "rds", memory = "transient", garbage_collection = TRUE
)
tar_source("R")

list(
  tar_target(sdm_config_file, "config/sdm.yml", format = "file"),
  tar_target(scfg, yaml::read_yaml(sdm_config_file)$default),
  tar_target(cfg_atlas, scfg[c("countries", "years", "min_hours", "universe_ref_spp")]),
  tar_target(species_file, scfg$species_file, format = "file"),
  tar_target(species, data.table::fread(species_file)),
  tar_target(spp, species$spp),
  tar_target(traits_file, scfg$traits_file, format = "file"),
  tar_target(traits, data.table::fread(traits_file, colClasses = "character", na.strings = c("", "NA"))),
  tar_target(covariate_sets_file, scfg$covariate_sets_file, format = "file"),
  tar_target(covariate_sets, data.table::fread(covariate_sets_file)),
  tar_target(stack_catalogue, file.path(scfg$stack_dir, "catalogue.csv"), format = "file"),

  # atlas: card universe once per country x year, then each species' records
  tar_target(country_year, data.table::CJ(country = cfg_atlas$countries,
                                          year = seq(cfg_atlas$years[[1]], cfg_atlas$years[[2]]))),
  tar_target(universe_parts, abap_card_universe(country_year$country, country_year$year, cfg_atlas),
             pattern = map(country_year), iteration = "list"),
  tar_target(universe, finish_universe(universe_parts)),
  tar_target(detections, abap_detections(spp, cfg_atlas), pattern = map(spp), iteration = "list"),

  # modelling areas
  tar_target(admin1_file, {
    f <- "data/cache/ne_10m_admin_1_states_provinces.geojson"
    if (!file.exists(f)) { dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
                           download.file(scfg$admin1_url, f, mode = "wb", quiet = TRUE) }
    f
  }, format = "file"),
  tar_target(admin1, read_admin1(admin1_file, scfg$clip_bbox)),
  tar_target(stack_cells, data.table::as.data.table(arrow::read_parquet(file.path(scfg$stack_dir, "cells.parquet")))),
  tar_target(ranges, species_range(spp, detections, trait_row(traits, spp),
                                   admin1, scfg), pattern = map(spp, detections), iteration = "list"),
  tar_target(range_cells, cells_in_range(ranges, stack_cells), pattern = map(ranges), iteration = "list"),

  # covariates: every variable any species needs, summarised per pentad once
  tar_target(spp_vars, species_vars(trait_row(traits, spp), covariate_sets),
             pattern = map(spp), iteration = "list"),
  tar_target(pentad_cov, { stack_catalogue; pentad_covariates(scfg$stack_dir, unique(unlist(spp_vars))) }),

  # models and predictions
  tar_target(fits, fit_species_h3(spp, universe, detections, range_cells, pentad_cov, spp_vars, scfg),
             pattern = map(spp, detections, range_cells, spp_vars), iteration = "list"),
  tar_target(metrics, data.table::rbindlist(lapply(fits, `[[`, "metrics"))),
  tar_target(preds, {
    p <- predict_species_h3(fits, range_cells, pentad_cov, scfg)
    if (is.null(p)) NULL else rollup_h3(p, 7L, unlist(scfg$rollup_res), scfg, fits$metrics$auc)
  }, pattern = map(fits, range_cells), iteration = "list"),

  # outputs
  tar_target(out_files, {
    dir.create(scfg$out_dir, recursive = TRUE, showWarnings = FALSE)
    all <- data.table::rbindlist(preds)
    fs <- vapply(sort(unique(all$h3_res)), function(r) {
      f <- file.path(scfg$out_dir, sprintf("occurrence_h3_r%d.parquet", r))
      arrow::write_parquet(all[h3_res == r, .(spp, h3, month, p_mean, p_max, tier)], f); f
    }, "")
    f <- file.path(scfg$out_dir, "sdm_metrics.csv")
    rng <- data.table::rbindlist(lapply(ranges, function(r) if (is.null(r)) NULL else
      data.table::data.table(spp = r$spp, range_source = r$source, range_units = paste(r$units, collapse = ","),
                             buffer_km = r$buffer_km)))
    data.table::fwrite(merge(merge(species, metrics, by = "spp"), rng, by = "spp", all.x = TRUE), f)
    c(fs, f)
  }, format = "file")
)
