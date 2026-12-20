# Build the environment stack on your own laptop (Windows, RStudio)

This guide builds the base environment layers for the planning phase: H3 resolution 7 (about 5 km² per cell), covering South Africa, Lesotho, Eswatini, Namibia, Botswana, Zimbabwe and Mozambique. It runs on your laptop and writes the finished stack to Google Drive. Species records are not part of it, so one stack serves every species and taxon you test.

## What you get

- One folder per variable at `<stack>/env_2026_12_r7/<variable>/`, holding Parquet files of `h3, value` (monthly variables add `month`).
- `cells.parquet`: every H3 cell with its centre and country.
- `catalogue.csv`: units, the scale and offset to decode each value, the source and the licence.

Load any set of variables in R with `env_load(c("bio1", "ndvi", "canopy_height_m"), stack_dir = ...)`.

The finished stack is about 250 MB. The raw downloads and intermediate rasters (several GB) stay on the laptop in `data/cache/`, not on Drive.

## 1. Install the software (once)

1. Install **R 4.4 or newer** (cran.r-project.org), **RStudio Desktop** and **Rtools** (the version that matches your R).
2. Install **GitHub Desktop**, sign in, and clone `johndavies-ewt/wildlife-sdm` to a local folder such as `C:\Users\<you>\Documents\wildlife-sdm`. Don't clone it inside Google Drive: thousands of small cache files would sync for no reason.
3. Install **Google Drive for desktop** and sign in. Your Drive then appears as a drive letter, usually `G:\My Drive`.
4. Open `wildlife-sdm` in RStudio (File > Open Project, or open the folder), then run:

```r
install.packages(c("targets", "data.table", "sf", "terra", "h3jsr", "arrow", "yaml",
                   "lightgbm", "httr2", "ggplot2", "bit64", "dplyr", "pROC"))
```

## 2. Tell the pipeline where Drive is (once)

Create two folders in Google Drive:

- `My Drive\wildlife-sdm\env`: the finished stack goes here.
- `My Drive\wildlife-sdm-gee-noncommercial`: the Earth Engine script creates this one itself on its first export, so you only need to check it exists.

In RStudio, create a text file called `.Renviron` in the project folder (File > New File > Text File, then save it as `.Renviron`). Add these lines, changing the drive letter if yours differs, and use forward slashes:

```
WSDM_ENV_DIR=G:/My Drive/wildlife-sdm/env
WSDM_GEE_DIR=G:/My Drive/wildlife-sdm-gee-noncommercial
```

Restart R (Session > Restart R). `.Renviron` is git-ignored, so each computer keeps its own paths.

## 3. Export the Earth Engine layers (about 15 minutes of clicks, then a wait)

1. Open code.earthengine.google.com while signed in to your non-commercial (NGO) Earth Engine project.
2. Paste in `scripts/gee/export_env_layers.js`, check that `ACCOUNT = 'noncommercial'`, and click Run.
3. In the Tasks tab, click Run on each of the three exports: `ndvi`, `water` and `canopy`.
4. They write to Drive in `wildlife-sdm-gee-noncommercial`. NDVI takes longest, often an hour or more.
5. Earth Engine may split a large export into tiles named like `ndvi_noncommercial-0000000000-0000000000.tif`. The pipeline handles that, so leave the names as they are.

You can start step 4 before the exports finish. The Earth Engine layers are skipped with a message and added on the next run.

## 4. Build the stack

In the RStudio console:

```r
Sys.setenv(TAR_PROJECT = "env")
targets::tar_make()
```

The first run downloads CHELSA climate, the Copernicus DEM and ESA WorldCover tiles over the internet, so use a good connection. In testing on a 16 GB machine it took about 80 minutes. Most of that was WorldCover (47 min) and the DEM (14 min). Allow about 10 GB of free disk for the cache (a cautious estimate).

If the run stops (a dropped connection, the laptop sleeps), run `targets::tar_make()` again. Steps that already finished are skipped.

Once the Earth Engine files are in Drive, run `targets::tar_make()` again. Only the new layers are built.

## 5. Check the result

```r
targets::tar_source("R")
stack <- file.path(Sys.getenv("WSDM_ENV_DIR"), "env_2026_12_r7")
data.table::fread(file.path(stack, "catalogue.csv"))[, .(variable, units, monthly, source)]
x <- env_load(c("bio1", "elev", "lc_tree"), stack_dir = stack)
summary(x$static)
```

Expected values: 674,694 cells, bio1 from about 4 to 27 °C, elevation from about 0 to 3,340 m.

Send me the printed catalogue and summary, or any error message, and I'll check them.

## 5b. Run the species models (optional, on the laptop)

```r
Sys.setenv(TAR_PROJECT = "sdm")
targets::tar_make()
```

The first run downloads atlas cards for 7 countries, which takes about 70 minutes before any model is fitted.

## Troubleshooting

- **"cannot open the connection" or a GDAL HTTP error** while downloading: a network hiccup. Run `tar_make()` again.
- **Out of memory**: close other programs. If it still fails, set `terra::terraOptions(memfrac = 0.2)` in `_targets_env.R`.
- **Google Drive shows "syncing" for a long time**: that's normal on the first build (a few thousand small Parquet files). The pipeline doesn't wait for the sync.
- **To see which steps are out of date**: `targets::tar_outdated()`. To see the graph: `targets::tar_visnetwork()`.
