// Land surface temperature (Landsat 8/9), air temperature (ERA5-Land) and land cover
// (Dynamic World) for Greater Tokyo: daily tables, hex grid summaries and seasonal maps.
// Run in the Earth Engine Code Editor, then start the export tasks. See the README for the outputs.

// ---------- CONFIG (keep years identical to tokyo_airquality.js) ----------
var AOI_MODE = 'GREATER_TOKYO';  // 'TOKYO' or 'GREATER_TOKYO'
var START_YEAR = 2019;           // 2020-21 = COVID years
var END_YEAR = 2025;
var HEX_RADIUS = 3000;           // meters, center to corner (hex ~5.2 km wide)
var USE_OFFL = true;
var MAX_CLOUD = 60;              // drop Landsat scenes above this % cloud cover
var STATS_SCALE = 200;           // meters between pixel samples for AOI / hex stats
var EXPORT_SCALE = 100;          // meters for the LST and land cover GeoTIFFs
var ERA5_SCALE = 11132;          // meters, ERA5-Land native ~0.1 deg
var GRID_CRS = 'EPSG:6677';      // JGD2011 / Japan Plane Rectangular CS IX (meters)
var DRIVE_FOLDER = 'TokyoHeatAQ_GEE';
var TAG = START_YEAR + '_' + END_YEAR + '_' + AOI_MODE;

// ---------- AOI ----------
var gaul = ee.FeatureCollection('FAO/GAUL/2015/level1')
  .filter(ee.Filter.eq('ADM0_NAME', 'Japan'));
// Select prefectures by a point inside each one, so we do not depend on name spelling.
var PREF_POINTS = (AOI_MODE === 'TOKYO')
  ? [[139.69, 35.69]]
  : [[139.69, 35.69], [139.64, 35.45], [140.12, 35.60], [139.65, 35.86]];
var aoiFC = gaul.filterBounds(ee.Geometry.MultiPoint(PREF_POINTS));
// GAUL's Tokyo polygon includes far-off islands; clip to the mainland box.
var MAINLAND = (AOI_MODE === 'TOKYO')
  ? ee.Geometry.Rectangle([138.9, 35.45, 139.95, 35.95])
  : ee.Geometry.Rectangle([138.7, 34.85, 140.9, 36.3]);
var aoi = aoiFC.geometry().intersection(MAINLAND, 100);
print('AOI prefectures found (expect 4 for GREATER_TOKYO, 1 for TOKYO):',
      aoiFC.aggregate_array('ADM1_NAME'));
Map.centerObject(aoi, 9);

// ---------- TIME HELPERS (same in both scripts) ----------
var YEARS = [];
for (var yy = START_YEAR; yy <= END_YEAR; yy++) { YEARS.push(yy); }
var T0 = ee.Date.fromYMD(START_YEAR - 1, 12, 1);   // first winter (DJF) starts here
var T1 = ee.Date.fromYMD(END_YEAR + 1, 1, 1);
var SEASONS = ['DJF', 'MAM', 'JJA', 'SON'];
var SEASON_OF_MONTH = ee.List(['DJF', 'DJF', 'MAM', 'MAM', 'MAM', 'JJA',
                               'JJA', 'JJA', 'SON', 'SON', 'SON', 'DJF']);
var SEASON_OFFSET = {DJF: -1, MAM: 2, JJA: 5, SON: 8};   // months from 1 Jan of the season year

function seasonCol(col, y, s) {
  var start = ee.Date.fromYMD(y, 1, 1).advance(SEASON_OFFSET[s], 'month');
  return col.filterDate(start, start.advance(3, 'month'));
}
// Date columns. December counts toward the next year's winter.
function timeProps(d) {
  var yr = ee.Number(d.get('year'));
  var mo = ee.Number(d.get('month'));
  return {year: yr, month: mo, season: SEASON_OF_MONTH.get(mo.subtract(1)),
          season_year: yr.add(mo.eq(12))};
}
// reduce() on an empty collection has no bands, so return a masked image instead.
function emptyImage(names) {
  return ee.Image.constant(names.map(function() { return 0; })).rename(names).selfMask().toFloat();
}
function reduceOrEmpty(col, reducer, names) {
  return ee.Image(ee.Algorithms.If(col.size().gt(0),
    col.reduce(reducer).rename(names).toFloat(), emptyImage(names)));
}
// One statistic of one band across the AOI.
function aoiStat(img, reducer, band, scale) {
  return img.clip(aoi).reduceRegion({
    reducer: reducer, geometry: aoi, scale: scale, maxPixels: 1e13, tileScale: 8
  }).get(band);
}

// ---------- LAND COVER (summer only) ----------
// Most common Dynamic World label across that summer's images.
// Classes: 0 water, 1 trees, 2 grass, 3 flooded veg, 4 crops, 5 shrub, 6 built, 7 bare, 8 snow.
var dwAll = ee.ImageCollection('GOOGLE/DYNAMICWORLD/V1').filterBounds(aoi).select('label');
function lcYear(y) {
  return dwAll.filterDate(y + '-06-01', y + '-09-01').mode().clip(aoi).rename('lc');
}
var lcAll = ee.ImageCollection.fromImages(YEARS.map(lcYear)).mode().rename('lc');
var land = lcAll.neq(0);   // one water mask for every date, so LST covers the same area

// ---------- LAND SURFACE TEMPERATURE (Landsat 8 + 9, ~10:30 am) ----------
function prepLandsat(img) {
  var qa = img.select('QA_PIXEL');
  var clear = qa.bitwiseAnd(1 << 1).eq(0)     // dilated cloud
    .and(qa.bitwiseAnd(1 << 2).eq(0))         // cirrus
    .and(qa.bitwiseAnd(1 << 3).eq(0))         // cloud
    .and(qa.bitwiseAnd(1 << 4).eq(0));        // cloud shadow
  return img.select('ST_B10').multiply(0.00341802).add(149.0).subtract(273.15)
    .rename('lst').updateMask(clear).updateMask(land);
}
var landsatAll = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(aoi)
  .filterDate(T0, T1)
  .filter(ee.Filter.lt('CLOUD_COVER', MAX_CLOUD));

// Per-pixel median of the season's clear images.
function lstSeason(y, s) {
  return reduceOrEmpty(seasonCol(landsatAll, y, s).map(prepLandsat),
                       ee.Reducer.median(), ['lst']).clip(aoi);
}

// ---------- AIR TEMPERATURE (ERA5-Land, C) ----------
function toCelsius(img) {
  return ee.Image(img.subtract(273.15).copyProperties(img, ['system:time_start']));
}
var era5Hourly = ee.ImageCollection('ECMWF/ERA5_LAND/HOURLY')
  .filterDate(T0, T1).select(['temperature_2m'], ['t2m']).map(toCelsius);
// Days are UTC, so each starts at 09:00 Japan time.
var era5DailyMax = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR')
  .filterDate(T0, T1).select(['temperature_2m_max'], ['t2m_max']).map(toCelsius);

// Hourly values are instantaneous; averaging two gives the temperature at the half hour.
function hourlyAt(d, utcHour) {
  return era5Hourly.filterDate(d.advance(utcHour, 'hour'), d.advance(utcHour + 2, 'hour')).mean();
}
// 01-02 UTC = 10:00-11:00 Japan time, around the Landsat pass.
function t2mSeason(y, s) {
  return reduceOrEmpty(seasonCol(era5Hourly, y, s).filter(ee.Filter.calendarRange(1, 2, 'hour')),
                       ee.Reducer.median(), ['t2m']).clip(aoi);
}

// ---------- NO2 (same source and units as tokyo_airquality.js) ----------
var no2Id = USE_OFFL ? 'COPERNICUS/S5P/OFFL/L3_NO2' : 'COPERNICUS/S5P/NRTI/L3_NO2';
var no2Col = ee.ImageCollection(no2Id).select('tropospheric_NO2_column_number_density')
  .filterBounds(aoi).filterDate(T0, T1);
function no2Season(y, s) {
  return reduceOrEmpty(seasonCol(no2Col, y, s), ee.Reducer.median(), ['no2'])
    .multiply(1e6).clip(aoi);   // umol/m2
}

// Period 'all': median of the yearly seasonal images.
function acrossYears(fn, s) {
  return ee.ImageCollection.fromImages(YEARS.map(function(y) { return fn(y, s); })).median();
}

// ---------- DAILY LST TABLE (one row per date with a Landsat pass) ----------
function dailyLst(t0, t1) {
  var col = landsatAll.filterDate(t0, t1);
  var days = col.aggregate_array('system:time_start')
    .map(function(t) { return ee.Date(t).format('YYYY-MM-dd'); }).distinct();
  return ee.FeatureCollection(days.map(function(ds) {
    var d = ee.Date.parse('YYYY-MM-dd', ds);
    var scenes = col.filterDate(d, d.advance(1, 'day'));
    var lst = scenes.map(prepLandsat).mosaic();
    var clear = lst.mask().gt(0).unmask(0).updateMask(land);
    return ee.Feature(null, timeProps(d)).set({
      date: ds,
      lst_1030_median: aoiStat(lst, ee.Reducer.median(), 'lst', STATS_SCALE),
      lst_valid_frac: aoiStat(clear, ee.Reducer.mean(), 'lst', STATS_SCALE),
      landsat_scenes: scenes.size()
    });
  }));
}

// ---------- DAILY AIR TEMPERATURE TABLE (one row per day) ----------
function dailyAirTemp(t0, t1) {
  return ee.FeatureCollection(era5DailyMax.filterDate(t0, t1).map(function(img) {
    var d = img.date();
    return ee.Feature(null, timeProps(d)).set({
      date: d.format('YYYY-MM-dd'),
      t2m_1030_median: aoiStat(hourlyAt(d, 1), ee.Reducer.median(), 't2m', ERA5_SCALE),
      t2m_1330_median: aoiStat(hourlyAt(d, 4), ee.Reducer.median(), 't2m', ERA5_SCALE),
      t2m_peak_hottest: aoiStat(img, ee.Reducer.max(), 't2m_max', ERA5_SCALE)
    });
  }));
}

// ---------- HEX GRID (flat-top, built in a metric CRS so hexes are equal-area) ----------
// Grid extent in EPSG:6677 meters, from the MAINLAND box above.
var EXT = (AOI_MODE === 'TOKYO')
  ? {xmin: -84726, xmax: 10591, ymin: -61019, ymax: -5145}
  : {xmin: -103640, xmax: 97544, ymin: -127578, ymax: 33881};
var R = HEX_RADIUS;
var dx = 1.5 * R;
var dy = Math.sqrt(3) * R;
var nCols = Math.ceil((EXT.xmax - EXT.xmin) / dx) + 1;
var nRows = Math.ceil((EXT.ymax - EXT.ymin) / dy) + 1;

var hexList = ee.List.sequence(0, nCols - 1).map(function(i) {
  i = ee.Number(i);
  return ee.List.sequence(0, nRows - 1).map(function(j) {
    j = ee.Number(j);
    var cx = i.multiply(dx).add(EXT.xmin);
    var cy = j.multiply(dy).add(EXT.ymin).add(i.mod(2).multiply(dy / 2));
    var ring = ee.List.sequence(0, 6).map(function(k) {
      var a = ee.Number(k).multiply(Math.PI / 3);
      return [cx.add(a.cos().multiply(R)), cy.add(a.sin().multiply(R))];
    });
    return ee.Feature(ee.Geometry.Polygon([ring], GRID_CRS, false),
                      {hex_id: i.multiply(nRows).add(j).int()});   // same id every period
  });
}).flatten();
var hexes = ee.FeatureCollection(hexList).filterBounds(aoi);
print('Hex count (large = slow; raise HEX_RADIUS):', hexes.size());

// ---------- HEX STATS: one row per hex per season per year, plus period 'all' ----------
function hexStats(period, season, lst, t2m, no2) {
  var stack = lst.rename('lst_1030').addBands(t2m.rename('t2m_1030')).addBands(no2.rename('no2_1330'));
  return stack.reduceRegions({
    collection: hexes, reducer: ee.Reducer.mean(),
    scale: STATS_SCALE, tileScale: 8
  }).filter(ee.Filter.notNull(['lst_1030', 'no2_1330']))
    .map(function(f) { return f.set({period: period, season: season}); });
}
var hexTables = [];
YEARS.forEach(function(y) {
  SEASONS.forEach(function(s) {
    hexTables.push(hexStats(String(y), s, lstSeason(y, s), t2mSeason(y, s), no2Season(y, s)));
  });
});
SEASONS.forEach(function(s) {
  hexTables.push(hexStats('all', s, acrossYears(lstSeason, s),
    acrossYears(t2mSeason, s), acrossYears(no2Season, s)));
});
var hexSeasonal = ee.FeatureCollection(hexTables).flatten();

// ---------- SEASONAL GEOTIFF BANDS ----------
// Bands: <P>_<year>_<season> for every year, then <P>_all_<season>.
function seasonalBands(fn, prefix) {
  var bands = [];
  YEARS.forEach(function(y) {
    SEASONS.forEach(function(s) { bands.push(fn(y, s).rename(prefix + '_' + y + '_' + s)); });
  });
  SEASONS.forEach(function(s) {
    bands.push(acrossYears(fn, s).rename(prefix + '_all_' + s));
  });
  return ee.Image.cat(bands).clip(aoi).toFloat();
}

// ---------- PREVIEW (small samples only; full tables are built in the export tasks) ----------
print('Daily air temp, first 3 days:', dailyAirTemp(T0, T0.advance(3, 'day')));
print('Daily LST, July ' + END_YEAR + ':', dailyLst(ee.Date.fromYMD(END_YEAR, 7, 1), ee.Date.fromYMD(END_YEAR, 8, 1)));

var LST_VIS = {min: 0, max: 45, palette: ['#2c7bb6', '#abd9e9', '#ffffbf', '#fdae61', '#d7191c']};
var LC_PALETTE = ['419BDF', '397D49', '88B053', '7A87C6', 'E49635',
                  'DFC35A', 'C4281B', 'A59B8F', 'B39FE1'];
Map.addLayer(acrossYears(lstSeason, 'DJF'), LST_VIS, 'LST winter (DJF) all years (C)', false);
Map.addLayer(acrossYears(lstSeason, 'JJA'), LST_VIS, 'LST summer (JJA) all years (C)', true);
Map.addLayer(acrossYears(t2mSeason, 'JJA'), LST_VIS, 'Air temp ~10:30 am, summer (JJA) all years (C)', false);
Map.addLayer(lcAll, {min: 0, max: 8, palette: LC_PALETTE}, 'Land cover summer, all years', false);
Map.addLayer(hexes.style({color: '555555', fillColor: '00000000', width: 0.5}), {}, 'Hex grid', false);

// ---------- EXPORTS (Tasks tab -> RUN each) ----------
// 1. Tables
Export.table.toDrive({
  collection: dailyLst(T0, T1),
  description: 'Tokyo_LST_daily_' + TAG, folder: DRIVE_FOLDER, fileFormat: 'CSV',
  selectors: ['date', 'year', 'month', 'season', 'season_year',
              'lst_1030_median', 'lst_valid_frac', 'landsat_scenes']
});
Export.table.toDrive({
  collection: dailyAirTemp(T0, T1),
  description: 'Tokyo_airtemp_daily_' + TAG, folder: DRIVE_FOLDER, fileFormat: 'CSV',
  selectors: ['date', 'year', 'month', 'season', 'season_year',
              't2m_1030_median', 't2m_1330_median', 't2m_peak_hottest']
});
Export.table.toDrive({
  collection: hexSeasonal,
  description: 'Tokyo_hex_seasonal_' + TAG, folder: DRIVE_FOLDER, fileFormat: 'CSV',
  selectors: ['hex_id', 'period', 'season', 'lst_1030', 't2m_1030', 'no2_1330']
});

// 2. Hex polygons once, in lon/lat (GeoJSON standard); join to the hex CSV on hex_id.
Export.table.toDrive({
  collection: hexes.map(function(f) { return f.setGeometry(f.geometry().transform('EPSG:4326', 1)); }),
  description: 'Tokyo_hex_grid_' + AOI_MODE, folder: DRIVE_FOLDER, fileFormat: 'GeoJSON',
  selectors: ['hex_id', '.geo']
});

// 3. GeoTIFFs
Export.image.toDrive({
  image: seasonalBands(lstSeason, 'LST'),
  description: 'Tokyo_LST_seasonal_' + TAG, folder: DRIVE_FOLDER,
  region: aoi.bounds(100), scale: EXPORT_SCALE, crs: 'EPSG:4326', maxPixels: 1e10
});
Export.image.toDrive({
  image: seasonalBands(t2mSeason, 'T2M'),
  description: 'Tokyo_airtemp_seasonal_' + TAG, folder: DRIVE_FOLDER,
  region: aoi.bounds(100), scale: ERA5_SCALE, crs: 'EPSG:4326', maxPixels: 1e10
});
// Masked pixels would export as 0 (the water code), so fill them with 255, outside the AOI too.
var lcBands = YEARS.map(function(y) { return lcYear(y).rename('LC_' + y); })
  .concat([lcAll.rename('LC_all')]);
Export.image.toDrive({
  image: ee.Image.cat(lcBands).unmask(255, false).toByte(),
  description: 'Tokyo_landcover_summer_' + TAG, folder: DRIVE_FOLDER,
  region: aoi.bounds(100), scale: EXPORT_SCALE, crs: 'EPSG:4326', maxPixels: 1e10
});
