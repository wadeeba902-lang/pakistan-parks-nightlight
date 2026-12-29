// ============================================================
// Night-light encroachment around Pakistan's national parks
// Builds a Park x Zone x Year table of mean VIIRS radiance and exports it as CSV.
// Paste into code.earthengine.google.com, press Run, then click RUN next to each
// export in the Tasks tab (top right).
// ============================================================

// 1. SETTINGS ------------------------------------------------
var START_YEAR = 2012;   // this VIIRS series starts in April 2012
var END_YEAR   = 2024;   // raise to 2025 ONLY if the Month check shows months_used = 9 for 2025
                         // (an empty year gives an empty map layer and empty CSV rows)
var FIRST_MONTH = 4;     // 2012 only has April-December, so every year uses the SAME months
var LAST_MONTH  = 12;    // (April-December) to keep the years comparable.
var RING_1 = 5000;       // metres: inner ring (0-5 km outside the boundary)
var RING_2 = 10000;      // metres: outer ring (5-10 km outside the boundary)

// WHICH PARKS? Put a piece of each park's name in this list, spelled and capitalised as in the
// "Their names" list printed in the Console, e.g. ['Ayubia', 'Machiara'].
// Leave it empty [] to use every national park in Pakistan.
var PARK_NAMES = [];

// Parks to leave out (Margalla is already done, so it is skipped). Use [] to skip nothing.
var SKIP_NAMES = ['Margalla'];

// true : one separate CSV per park (one export task each in the Tasks tab, run them one by one).
// false: a single CSV containing all the chosen parks.
var ONE_FILE_PER_PARK = true;

// FALLBACK: if the WDPA search finds nothing, set USE_MANUAL = true, draw the park outline
// with the polygon tool on the map, and name that import  parkPolygon  (Import as: Geometry).
var USE_MANUAL = false;

// 2. PARKS (World Database on Protected Areas) ---------------
var pakAll = ee.FeatureCollection('WCMC/WDPA/current/polygons')
  .filter(ee.Filter.eq('ISO3', 'PAK'));
print('DIAGNOSTIC: all protected areas tagged PAK:', pakAll.size());
print('DIAGNOSTIC: designation types found:', pakAll.aggregate_array('DESIG_ENG').distinct());

var allParks = pakAll.filter(ee.Filter.stringContains('DESIG_ENG', 'National Park'));
print('National parks found in Pakistan:', allParks.size());
print('Their names (copy a piece into PARK_NAMES):', allParks.aggregate_array('NAME'));

var selected = allParks;
if (PARK_NAMES.length > 0) {
  selected = selected.filter(ee.Filter.or.apply(null, PARK_NAMES.map(function (n) {
    return ee.Filter.stringContains('NAME', n);
  })));
}
SKIP_NAMES.forEach(function (n) {
  selected = selected.filter(ee.Filter.stringContains('NAME', n).not());
});

var parks = USE_MANUAL
  ? ee.FeatureCollection([ee.Feature(parkPolygon, {NAME: 'Manual park'})])
  : selected;

var nParks = parks.size().getInfo();
print('Parks used in this run:', nParks);
print('Names used in this run:', parks.aggregate_array('NAME'));
if (nParks === 0) {
  throw new Error('No parks matched. Check PARK_NAMES and SKIP_NAMES against the names list in the Console.');
}

// 3. ZONES: inside, 0-5 km ring, 5-10 km ring ------------------
function makeZones(f) {
  var g = f.geometry();
  var b1 = g.buffer(RING_1, 100);
  var b2 = g.buffer(RING_2, 100);
  var props = {park: f.get('NAME'), park_id: f.get('system:index')};
  return ee.FeatureCollection([
    ee.Feature(g, props).set('zone', '0_inside'),
    ee.Feature(b1.difference(g, 100), props).set('zone', '1_0-5km'),
    ee.Feature(b2.difference(b1, 100), props).set('zone', '2_5-10km')
  ]);
}
var zones = parks.map(makeZones).flatten();

// 4. ANNUAL NIGHT-LIGHT IMAGE -------------------------------
// Monthly VIIRS day/night band composites (2012 onward). Band 'avg_rad' is in nW/cm2/sr.
// This series drops stray-light-affected data instead of correcting it, which mainly
// matters at high latitudes in summer, so it is fine for Pakistan.
// Keep pixels with at least 3 cloud-free observations in the month, set negatives to 0,
// then average the months of each year.
// Caution: snow can reflect moonlight and brighten northern parks in winter.
var viirs = ee.ImageCollection('NOAA/VIIRS/DNB/MONTHLY_V1/VCMCFG');

function annualRadiance(year) {
  year = ee.Number(year);
  var start = ee.Date.fromYMD(year, 1, 1);
  var monthly = viirs.filterDate(start, start.advance(1, 'year'))
    .filter(ee.Filter.calendarRange(FIRST_MONTH, LAST_MONTH, 'month'))
    .map(function (img) {
      return img.select('avg_rad').updateMask(img.select('cf_cvg').gte(3));
    });
  return monthly.mean().max(0).rename('rad').set('year', year);
}

// Data check. months_available = months that exist for that year.
// months_used = months inside your window; it should equal the window length for every year.
var check = ee.List.sequence(START_YEAR, END_YEAR).map(function (y) {
  var s = ee.Date.fromYMD(y, 1, 1);
  var yr = viirs.filterDate(s, s.advance(1, 'year'));
  return ee.Dictionary({
    year: y,
    months_available: yr.size(),
    months_used: yr.filter(ee.Filter.calendarRange(FIRST_MONTH, LAST_MONTH, 'month')).size()
  });
});
print('Month check (months_used should be ' + (LAST_MONTH - FIRST_MONTH + 1) + ' in every year):', check);

// 5. ZONAL STATISTICS: mean radiance and valid pixel count per zone and year
var reducer = ee.Reducer.mean().combine({reducer2: ee.Reducer.count(), sharedInputs: true});

function makeTable(zonesFC) {
  return ee.FeatureCollection(
    ee.List.sequence(START_YEAR, END_YEAR).map(function (y) {
      return annualRadiance(y).reduceRegions({
        collection: zonesFC,
        reducer: reducer,
        scale: 463.83,        // native VIIRS pixel size (15 arc-seconds)
        tileScale: 4
      }).map(function (f) { return f.set('year', y).setGeometry(null); });
    })
  ).flatten();
}

if (nParks <= 2) {
  print('First rows of the output table:', makeTable(zones).limit(12));
}

// 6. MAP (check your zones; also good for a quick screenshot) ----
Map.setOptions('SATELLITE');            // use 'ROADMAP' or 'TERRAIN' if you prefer
if (nParks === 1) {
  Map.centerObject(parks, 10);          // zoom 10 shows a whole 10 km ring for one park
} else {
  Map.centerObject(parks);
}

// Night lights drawn over the satellite image; very dark pixels are left transparent
var radiance = annualRadiance(END_YEAR);
// Square-root stretch so dim suburbs and the bright city are both visible (sqrt of 60 is about 7.7)
Map.addLayer(radiance.sqrt().updateMask(radiance.gt(1)),
  {min: 0.7, max: 7.7, palette: ['1a1a66', '6a1b9a', 'e65100', 'ffd54f', 'ffffff']},
  'Night lights ' + END_YEAR, true, 0.75);

// Thick outlines with a light tint so each zone is easy to see
function ringLayer(zone, outline, fill, label) {
  Map.addLayer(zones.filter(ee.Filter.eq('zone', zone))
    .style({color: outline, fillColor: fill, width: 3}), {}, label);
}
ringLayer('2_5-10km', 'ff9800', 'ff980022', '5-10 km ring');
ringLayer('1_0-5km',  'ffeb3b', 'ffeb3b22', '0-5 km ring');
ringLayer('0_inside', '00e676', '00e67633', 'Park boundary');

// Legend
var legend = ui.Panel({style: {position: 'bottom-left', padding: '8px 12px'}});
legend.add(ui.Label('Night-light analysis zones', {fontWeight: 'bold'}));
[['00e676', 'Park boundary'], ['ffeb3b', '0-5 km outside'], ['ff9800', '5-10 km outside']].forEach(function (r) {
  legend.add(ui.Panel([
    ui.Label('', {backgroundColor: '#' + r[0], padding: '8px', margin: '2px 6px 2px 0'}),
    ui.Label(r[1], {margin: '2px 0'})
  ], ui.Panel.Layout.Flow('horizontal')));
});
Map.add(legend);

// 7. EXPORT ---------------------------------------------------
var SELECTORS = ['park', 'park_id', 'zone', 'year', 'mean', 'count'];

function cleanName(s) {
  return String(s).replace(/[^A-Za-z0-9]+/g, '_').replace(/^_+|_+$/g, '').slice(0, 50);
}

if (ONE_FILE_PER_PARK) {
  // One export task per park. The file names all start with park_nightlight_zones_
  var ids = parks.aggregate_array('system:index').getInfo();
  var names = parks.aggregate_array('NAME').getInfo();
  ids.forEach(function (id, i) {
    var onePark = parks.filter(ee.Filter.eq('system:index', id));
    Export.table.toDrive({
      collection: makeTable(onePark.map(makeZones).flatten()),
      description: 'park_nightlight_zones_' + (i + 1) + '_' + cleanName(names[i]) + '_' + START_YEAR + '_' + END_YEAR,
      fileFormat: 'CSV',
      selectors: SELECTORS
    });
  });
  print('Export tasks created (one per park). Open the Tasks tab and run them one by one:', ids.length);
} else {
  Export.table.toDrive({
    collection: makeTable(zones),
    description: 'park_nightlight_zones_' + START_YEAR + '_' + END_YEAR,
    fileFormat: 'CSV',
    selectors: SELECTORS
  });
}

// Optional, single park only: files for making the final figure in QGIS
if (nParks === 1) {
  Export.table.toDrive({
    collection: zones,
    description: 'park_zones_for_qgis',
    fileFormat: 'GeoJSON'
  });
  Export.image.toDrive({
    image: radiance,
    description: 'viirs_radiance_' + END_YEAR,
    region: zones.geometry().bounds(),
    scale: 463.83,
    crs: 'EPSG:4326',
    maxPixels: 1e9
  });
}
