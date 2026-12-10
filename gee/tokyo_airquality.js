// Sentinel-5P NO2 and CO over Greater Tokyo: a daily table and seasonal maps.
// Run in the Earth Engine Code Editor, then start the export tasks. See the README for the outputs.

// ---------- CONFIG (keep identical to tokyo_heat.js) ----------
var AOI_MODE = 'GREATER_TOKYO';   // 'TOKYO' (Tokyo Prefecture) or 'GREATER_TOKYO'
var START_YEAR = 2019;
var END_YEAR = 2025;
var USE_OFFL = true;              // true = reprocessed (OFFL); false = near-real-time (NRTI)
var S5P_SCALE = 1113;             // meters, nominal pixel size of the GEE L3 products
var DRIVE_FOLDER = 'TokyoHeatAQ_GEE';
var TAG = START_YEAR + '_' + END_YEAR + '_' + AOI_MODE;

// ---------- AREA OF INTEREST ----------
var gaul = ee.FeatureCollection('FAO/GAUL/2015/level1')
  .filter(ee.Filter.eq('ADM0_NAME', 'Japan'));
// Select prefectures by a point inside each one, so we do not depend on name spelling.
// Tokyo, Yokohama (Kanagawa), Chiba, Saitama.
var PREF_POINTS = (AOI_MODE === 'TOKYO')
  ? [[139.69, 35.69]]
  : [[139.69, 35.69], [139.64, 35.45], [140.12, 35.60], [139.65, 35.86]];
var aoiFC = gaul.filterBounds(ee.Geometry.MultiPoint(PREF_POINTS));
// GAUL's Tokyo polygon includes the Izu/Ogasawara islands; clip to the mainland box.
var MAINLAND = (AOI_MODE === 'TOKYO')
  ? ee.Geometry.Rectangle([138.9, 35.45, 139.95, 35.95])
  : ee.Geometry.Rectangle([138.7, 34.85, 140.9, 36.3]);
var aoi = aoiFC.geometry().intersection(MAINLAND, 100);
print('AOI prefectures found (expect 4 for GREATER_TOKYO, 1 for TOKYO):',
      aoiFC.aggregate_array('ADM1_NAME'));
Map.centerObject(aoi, 9);
Map.addLayer(aoiFC.style({color: '000000', fillColor: '00000000'}), {}, 'AOI');

// ---------- TIME HELPERS (same in both scripts) ----------
var YEARS = [];
for (var yy = START_YEAR; yy <= END_YEAR; yy++) { YEARS.push(yy); }
var T0 = ee.Date.fromYMD(START_YEAR - 1, 12, 1);   // first winter (DJF) starts here
var T1 = ee.Date.fromYMD(END_YEAR + 1, 1, 1);
var SEASONS = ['DJF', 'MAM', 'JJA', 'SON'];
var SEASON_OF_MONTH = ee.List(['DJF', 'DJF', 'MAM', 'MAM', 'MAM', 'JJA',
                               'JJA', 'JJA', 'SON', 'SON', 'SON', 'DJF']);
var SEASON_OFFSET = {DJF: -1, MAM: 2, JJA: 5, SON: 8};   // months from 1 Jan of the season year

function seasonStart(y, s) {
  return ee.Date.fromYMD(y, 1, 1).advance(SEASON_OFFSET[s], 'month');
}
// Date columns. December counts toward the next year's winter.
function timeProps(d) {
  var yr = ee.Number(d.get('year'));
  var mo = ee.Number(d.get('month'));
  return {year: yr, month: mo, season: SEASON_OF_MONTH.get(mo.subtract(1)),
          season_year: yr.add(mo.eq(12))};
}
// reduce() on an empty collection has no bands, so return a masked image instead.
function reduceOrEmpty(col, reducer, names) {
  var empty = ee.Image.constant(names.map(function() { return 0; })).rename(names).selfMask();
  return ee.Image(ee.Algorithms.If(col.size().gt(0), col.reduce(reducer).rename(names), empty))
    .toFloat();
}
function aoiReduce(img, reducer) {
  return img.reduceRegion({
    reducer: reducer, geometry: aoi, scale: S5P_SCALE, crs: 'EPSG:4326',
    maxPixels: 1e13, tileScale: 4
  });
}

// ---------- POLLUTANTS ----------
var prefix = USE_OFFL ? 'COPERNICUS/S5P/OFFL/L3_' : 'COPERNICUS/S5P/NRTI/L3_';
var POLLUTANTS = [
  {name: 'NO2', id: prefix + 'NO2', band: 'tropospheric_NO2_column_number_density',
   k: 1e6, unit: 'umol/m2', vis: {min: 20, max: 150}},
  {name: 'CO',  id: prefix + 'CO',  band: 'CO_column_number_density',
   k: 1e3, unit: 'mmol/m2', vis: {min: 25, max: 40}}
];
// All orbit images over the AOI, in display units, as band 'v'.
function collectionOf(p) {
  return ee.ImageCollection(p.id).select(p.band).filterBounds(aoi).filterDate(T0, T1)
    .map(function(img) {
      return ee.Image(img.multiply(p.k).rename('v')
        .copyProperties(img, ['system:time_start']));
    });
}

// ---------- DAILY TABLE (one row per day, both pollutants) ----------
// Where two orbits overlap on the same day, each pixel takes their median.
function dayStats(p, d) {
  var dayCol = collectionOf(p).filterDate(d, d.advance(1, 'day'));
  var img = reduceOrEmpty(dayCol, ee.Reducer.median(), ['v']).clip(aoi);
  var hasData = img.mask().gt(0).unmask(0).clip(aoi);
  var key = p.name.toLowerCase();
  var out = {};
  out[key + '_1330_median'] = aoiReduce(img, ee.Reducer.median()).get('v');
  out[key + '_valid_frac'] = aoiReduce(hasData, ee.Reducer.mean()).get('v');
  return out;
}
function dailySeries(t0, nDays) {
  return ee.FeatureCollection(ee.List.sequence(0, ee.Number(nDays).subtract(1)).map(function(i) {
    var d = t0.advance(ee.Number(i), 'day');
    var f = ee.Feature(null, timeProps(d)).set('date', d.format('YYYY-MM-dd'));
    POLLUTANTS.forEach(function(p) { f = f.set(dayStats(p, d)); });
    return f;
  })).filter(ee.Filter.or(ee.Filter.notNull(['no2_1330_median']),
                          ee.Filter.notNull(['co_1330_median'])));
}

// ---------- SEASONAL MAPS (per-pixel medians) ----------
function seasonMedian(col, y, s) {
  var start = seasonStart(y, s);
  return reduceOrEmpty(col.filterDate(start, start.advance(3, 'month')),
                       ee.Reducer.median(), ['v']);
}
// Bands: <P>_<year>_<season>, then <P>_all_<season> (all years), then <P>_all (every day).
function seasonalMaps(p) {
  var col = collectionOf(p);
  var bands = [];
  YEARS.forEach(function(y) {
    SEASONS.forEach(function(s) {
      bands.push(seasonMedian(col, y, s).rename(p.name + '_' + y + '_' + s));
    });
  });
  SEASONS.forEach(function(s) {
    var perYear = YEARS.map(function(y) { return seasonMedian(col, y, s); });
    bands.push(ee.ImageCollection.fromImages(perYear).median().rename(p.name + '_all_' + s));
  });
  bands.push(col.filterDate(ee.Date.fromYMD(START_YEAR, 1, 1), T1).median()
    .rename(p.name + '_all'));
  return ee.Image.cat(bands).clip(aoi).toFloat();
}

// ---------- PREVIEW (small samples only; full tables are built in the export tasks) ----------
var nDaysAll = T1.difference(T0, 'day').round();
print('Daily table, first 5 days:', dailySeries(T0, 5));
var PALETTE = ['white', 'yellow', 'orange', 'red', 'purple'];
POLLUTANTS.forEach(function(p) {
  var col = collectionOf(p);
  ['DJF', 'JJA'].forEach(function(s) {
    var perYear = YEARS.map(function(y) { return seasonMedian(col, y, s); });
    Map.addLayer(ee.ImageCollection.fromImages(perYear).median().clip(aoi),
      {min: p.vis.min, max: p.vis.max, palette: PALETTE},
      p.name + ' ' + s + ' all years (' + p.unit + ')', p.name === 'NO2' && s === 'DJF');
  });
});

// ---------- EXPORTS (Tasks tab -> RUN each) ----------
Export.table.toDrive({
  collection: dailySeries(T0, nDaysAll),
  description: 'Tokyo_AQ_daily_' + TAG, folder: DRIVE_FOLDER, fileFormat: 'CSV',
  selectors: ['date', 'year', 'month', 'season', 'season_year',
              'no2_1330_median', 'no2_valid_frac', 'co_1330_median', 'co_valid_frac']
});
POLLUTANTS.forEach(function(p) {
  Export.image.toDrive({
    image: seasonalMaps(p),
    description: 'Tokyo_AQ_' + p.name + '_seasonal_' + TAG, folder: DRIVE_FOLDER,
    region: aoi.bounds(100), scale: S5P_SCALE, crs: 'EPSG:4326', maxPixels: 1e10
  });
});
