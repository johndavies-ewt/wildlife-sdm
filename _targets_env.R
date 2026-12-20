# Pipeline: environment stack on an H3 grid (one file per variable).
# Run from R with:  Sys.setenv(TAR_PROJECT = "env"); targets::tar_make()
# Settings: config/env.yml (resolution, region, version) and
#           config/env_layers.csv (variables, units, scaling, sources).
library(targets)

tar_option_set(
  packages = c("data.table", "sf", "terra", "h3jsr", "arrow"),
  format = "rds",
  memory = "transient",
  garbage_collection = TRUE
)

# faster remote reads of cloud-optimised GeoTIFFs
Sys.setenv(GDAL_DISABLE_READDIR_ON_OPEN = "EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS = ".tif",
           GDAL_HTTP_MULTIPLEX = "YES", GDAL_HTTP_MAX_RETRY = "5", GDAL_HTTP_RETRY_DELAY = "2")

tar_source("R")
terra::terraOptions(memfrac = 0.3, progress = 0)   # let terra spill large rasters to disk

list(
  tar_target(env_config_file, "config/env.yml", format = "file"),
  tar_target(env_layers_file, "config/env_layers.csv", format = "file"),
  tar_target(ecfg, { env_layers_file; read_env_config(env_config_file) }, cue = tar_cue(mode = "always")),
  tar_target(admin0_file, {
    f <- "data/cache/ne_10m_admin_0_countries.geojson"
    if (!file.exists(f)) { dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
                           download.file(ecfg$admin0_url, f, mode = "wb", quiet = TRUE) }
    f
  }, format = "file"),
  tar_target(region, env_region(ecfg, admin0_file)),
  tar_target(template, terra::wrap(env_template(region, ecfg$work_res_deg))),
  tar_target(pixel_index, env_pixel_index(terra::unwrap(template), region, ecfg$h3_res, ecfg$partition_res)),
  tar_target(cells, env_cells(pixel_index, ecfg$partition_res)),
  tar_target(cells_file, write_env_cells(cells, ecfg), format = "file"),

  # one branch per builder (CHELSA annual, CHELSA monthly, DEM, WorldCover)
  # config slices, so editing unrelated settings does not rebuild the layers
  tar_target(build_cfg, ecfg[c("version", "chelsa", "dem", "worldcover", "fine_res_deg", "gee_dir")]),
  tar_target(layer_vars, ecfg$layers[, .(variable, builder)]),
  tar_target(builders, unique(layer_vars$builder)),
  tar_target(layers, build_layers(builders, build_cfg, layer_vars, terra::unwrap(template)),
             pattern = map(builders), format = "file"),
  tar_target(layer_files, write_env_layers(layers, pixel_index, cells, ecfg),
             pattern = map(layers), format = "file"),
  tar_target(catalogue_file, write_env_catalogue(ecfg, layer_files), format = "file")
)
