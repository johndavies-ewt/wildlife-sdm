# wildlife-sdm

Species distribution models on H3 tiles for wildlife travel planning in southern Africa.

For each species, H3 cell (resolution 6, about 36 km²) and month, the pipeline estimates the **probability, from 0 to 1, that a birder records the species in a standard 2-hour visit**. That is a calibrated likelihood of occurrence as a traveller experiences it, and it is the number the itinerary planner and the companion app query.

The first taxon group is birds, using the African Bird Atlas Project (SABAP2). Other groups will reuse the same grid, covariates and output tables.

## Quick start

```r
# R >= 4.3
install.packages("renv")
renv::restore()          # installs the locked package versions
targets::tar_make()      # runs only the steps whose code, config or inputs changed
targets::tar_visnetwork()  # shows the pipeline graph
```

The pilot (25 species, Limpopo and Mpumalanga) runs in about 15 minutes on a small machine. Outputs land in `outputs/`; results of the first run are in [`docs/pilot/`](docs/pilot/README.md).

## What the pipeline does

1. **Atlas cards** (`R/abap.R`). For each species it downloads every SABAP2 card in the region from the African Bird Atlas API. Each card has effort (hours) and says whether the species was recorded. Only full-protocol cards (2 hours or more) are kept.
2. **Grids** (`R/grid.R`). It builds pentad polygons (5′ × 5′, the unit a card covers) and the H3 cells whose centres fall inside the surveyed pentads.
3. **Covariates** (`R/covariates.R`). It reads each layer onto a ~1 km template, then averages it over each pentad and each H3 cell.
   - Climate: CHELSA V2.1 1981–2010, with monthly mean temperature and precipitation plus bio1, bio4, bio12 and bio15.
   - Terrain: Copernicus GLO-90 elevation and terrain ruggedness.
   - Vegetation and land cover: ESA WorldCover 2021 fractions of tree, shrub, grass, cropland, built-up, bare, water, wetland and mangrove.
   - Water: distance to open water or wetland.
4. **Models** (`R/model.R`). One LightGBM model per species. The response is detected (1/0) per card. Predictors are the covariates, month (as sine and cosine), log effort hours, and latitude and longitude. Skill is measured by 5-fold cross-validation with 1° spatial blocks, reporting AUC, Brier score and calibration slope. The model is fitted on pentads and predicted on H3 cells at 2 hours' effort. Each species' predictions are recalibrated with a logistic fit on its out-of-fold predictions, so the 0–1 values are calibrated.
5. **Outputs** (`R/outputs.R`):
   - `occurrence_month.parquet`: `spp, h3, month, p_detect, tier`. Rows with `p_detect` below 0.01 are dropped. Tier 1 is expected, 2 is possible and 3 is low data.
   - `occurrence_status.parquet`: `spp, h3, status, best_months, peak_p`. Status is one of resident, summer visitor, winter visitor or seasonal.
   - `sdm_metrics.csv`: model skill per species.
   - `maps/spp_<code>.png`: 12-month maps.

These match the `dist` schema of the shared data architecture (Supabase + PostGIS). H3 indexes are written as hex strings; convert them on load with `h3_string_to_index()` (h3-pg) or `('x' || lpad(h3, 16, '0'))::bit(64)::bigint`.

## Expert rules and data catalogue

- **Species knowledge base.** A Google Sheet ("Species knowledge base" in the Drive folder "Wildlife SDM") holds the expert rules for each species: residency, months, checklist countries, habitat codes, elevation limits, mask mode and sensitivity. `Rscript scripts/snapshot_knowledge.R` copies it into `knowledge/species_traits.csv`, plus a dated copy. Commit that before a run. `R/knowledge.R` then applies the rules:
  - **hard** sets the probability to 0 outside the elevation band, the checklist countries or the required habitat.
  - **soft** multiplies it by 0.1 outside the elevation band ± 200 m or the checklist countries.
  - The unmasked value stays in `p_model`, and `mask_reason` says why a cell was changed.
- **Data catalogue.** `data/catalogue.csv` lists every dataset: source, resolution, licence, commercial-use status and access. Add a row before adding a layer.

## Configuration

Everything that changes between runs lives in `config/config.yml` (region, years, H3 resolution, covariate sources, model settings) and `config/species_*.csv` (which species). To extend the region, add provinces or countries to `region.names`. To add a covariate, write one function in `R/covariates.R` and add it to the stack.

## Reproducibility and maintenance

- `renv.lock` pins package versions.
- `targets` caches every step and re-runs only what is out of date.
- `tests/` holds unit tests for the geometry, reshaping and status rules. GitHub Actions runs them on every push.
- Model runs are versioned through `sdm_run` / `release` in the database, so a group can be republished or rolled back.

## Data licences and citation

- SABAP2 / African Bird Atlas Project: CC-BY 4.0. Cite Brooks et al. (2022) *Ostrich*, doi:10.2989/00306525.2022.2125097, and the GBIF dataset 906e6978-e292-4a8b-9c39-adf6bb0f3323.
- CHELSA: Karger et al. (2017) *Scientific Data* 4:170122.
- Copernicus DEM GLO-90: © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under COPERNICUS by the European Union and ESA.
- ESA WorldCover 2021: CC-BY 4.0, Zanaga et al. (2022).

## Known limits of the pilot

- No NDVI layer yet. MODIS monthly NDVI needs a NASA Earthdata login, so vegetation currently comes from WorldCover fractions only.
- There is no expert-range clipping yet; BirdLife range maps need a data request.
- Sensitive species (for example, cranes and vultures) still need the coarsening and hiding rules from the design before any public release.
