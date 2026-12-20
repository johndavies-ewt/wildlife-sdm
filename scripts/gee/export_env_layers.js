// Earth Engine export of environment layers for the wildlife-sdm env stack.
//
// Paste into the Earth Engine Code Editor (code.earthengine.google.com) and
// press Run, then start each task in the Tasks tab. Every image is exported on
// the same ~1 km grid as CHELSA (30 arc-seconds, EPSG:4326), aligned to the
// env stack template, into the Google Drive folder "wildlife-sdm-gee".
// Put the downloaded GeoTIFFs in data/gee/<ACCOUNT>/ in the repo (dropping the
// _<ACCOUNT> suffix from the file names) and rebuild the stack:
//   Sys.setenv(TAR_PROJECT = "env"); targets::tar_make()
//
// Licences: MODIS (NASA, no restrictions), JRC Global Surface Water
// (Copernicus, free incl. commercial with attribution), ETH canopy height
// (Lang et al. 2023, CC-BY 4.0). Earth Engine itself: commercial projects use
// the pay-as-you-go plan; this script needs well under an hour of compute.

// ---- grid: must match config/env.yml (region bbox snapped to 1/120 degree) ----
var XMIN = 1406 / 120, XMAX = 4902 / 120, YMIN = -4179 / 120, YMAX = -1256 / 120;   // env stack template (config/env.yml), 30" grid
var RES = 1 / 120;
var CRS = 'EPSG:4326';
var TRANSFORM = [RES, 0, XMIN, 0, -RES, YMAX];
var REGION = ee.Geometry.Rectangle([XMIN, YMIN, XMAX, YMAX], null, false);
// Which Earth Engine account runs this: 'noncommercial' (NGO conservation work)
// or 'commercial' (paid outputs, e.g. the travel website). Exports from one must
// not be used for the other; each goes to its own Drive folder.
var ACCOUNT = 'noncommercial';
var FOLDER = 'wildlife-sdm-gee-' + ACCOUNT;

function toGrid(img) {
  // average the fine pixels inside each 1 km cell (not nearest neighbour)
  return img.reduceResolution({reducer: ee.Reducer.mean(), maxPixels: 65535, bestEffort: true})
            .reproject({crs: CRS, crsTransform: TRANSFORM});
}

function exportImage(img, name) {
  Export.image.toDrive({
    image: img, description: name, fileNamePrefix: name + '_' + ACCOUNT, folder: FOLDER,
    crs: CRS, crsTransform: TRANSFORM, region: REGION, maxPixels: 1e10,
    fileFormat: 'GeoTIFF', formatOptions: {cloudOptimized: true}
  });
}

// ---- 1. NDVI: 12 monthly means, 2014-2023 (MODIS MOD13A3, 1 km monthly) ----
var mod = ee.ImageCollection('MODIS/061/MOD13A3').filterDate('2014-01-01', '2024-01-01').select('NDVI');
var months = ee.List.sequence(1, 12);
var ndvi = ee.ImageCollection(months.map(function (m) {
  return mod.filter(ee.Filter.calendarRange(m, m, 'month')).mean().rename(ee.String('ndvi_').cat(ee.Number(m).format('%02d')));
})).toBands();
// band names come out as "0_ndvi_01"...; keep NDVI x 10000 as Int16 (range -2000..10000)
ndvi = ndvi.rename(months.map(function (m) { return ee.String('ndvi_').cat(ee.Number(m).format('%02d')); }));
exportImage(toGrid(ndvi).toInt16(), 'ndvi');

// ---- 2. Surface water (JRC Global Surface Water v1.4, 30 m, 1984-2021) ----
var gsw = ee.Image('JRC/GSW1_4/GlobalSurfaceWater');
var occurrence = gsw.select('occurrence').unmask(0);                 // % of time water was present
var seasonal = gsw.select('seasonality').gte(1).and(gsw.select('seasonality').lte(11)).unmask(0);  // water some months only
var permanent = gsw.select('seasonality').eq(12).unmask(0);
var water = ee.Image.cat([
  occurrence.rename('water_occurrence'),
  seasonal.multiply(100).rename('water_seasonal_pct'),
  permanent.multiply(100).rename('water_permanent_pct')
]);
exportImage(toGrid(water).multiply(10).toUint16(), 'water');        // values x 10

// ---- 3. Canopy height (ETH global canopy height 2020, 10 m; Lang et al. 2023) ----
var ch = ee.Image('users/nlang/ETH_GlobalCanopyHeight_2020_10m_v1').unmask(0);
var canopy = ee.Image.cat([
  ch.rename('canopy_height_m'),
  ch.gte(5).multiply(100).rename('canopy_gt5m_pct'),                // share of the cell with trees taller than 5 m
  ch.gte(15).multiply(100).rename('canopy_gt15m_pct')               // tall forest
]);
exportImage(toGrid(canopy).multiply(10).toUint16(), 'canopy');      // values x 10
