/*
 * Iowa soil-moisture drought viewer (Google Earth Engine Code Editor app)
 * SEES 3050 Geospatial Programming, Fall 2026 - Quazi Umme Rukiya (qrukiya), University of Iowa
 *
 * Shows the county results of run_pipeline.py (outputs/gee/*.csv, uploaded as table assets).
 * Choose dataset, soil layer, year, month and what to show; click a county for its time series.
 * Set ASSET_ROOT to the folder that holds the two uploaded tables.
 */

var ASSET_ROOT = 'projects/marc-457923/assets/';

var TABLES = {
  'SMAP L4': ee.FeatureCollection(ASSET_ROOT + 'iowa_drought_SMAP'),
  'ERA5-Land': ee.FeatureCollection(ASSET_ROOT + 'iowa_drought_ERA5Land')
};
var YEARS = {'SMAP L4': [2015, 2026], 'ERA5-Land': [2000, 2025]};
var BASELINE = {'SMAP L4': '2015-2025', 'ERA5-Land': '1990-2025'};
var CODE = {'SMAP L4': 'S', 'ERA5-Land': 'E'};
var LAYER_CODE = {'Root zone (0-100 cm)': 'R', 'Surface (0-5 cm)': 'S'};
var MONTHS = ['April', 'May', 'June', 'July', 'August', 'September', 'October'];

// USDM colours: no drought, D0 ... D4
var CLASS_COLORS = ['f2f2f2', 'ffff00', 'fcd37f', 'ffaa00', 'e60000', '730000'];
var CLASS_LABELS = ['No drought (> 30th percentile)', 'D0 Abnormally dry (21-30th)',
  'D1 Moderate drought (11-20th)', 'D2 Severe drought (6-10th)', 'D3 Extreme drought (3-5th)',
  'D4 Exceptional drought (0-2nd)'];
var PCT_COLORS = ['ffffcc', 'fed976', 'fd8d3c', 'e31a1c', '800026'];

// ---------------------------------------------------------------- helpers
function range(a, b) {
  var out = [];
  for (var i = a; i <= b; i++) out.push(String(i));
  return out;
}
function pad(m) { return m < 10 ? '0' + m : String(m); }

function propertyName(prefix) {
  var key = CODE[datasetSel.getValue()] + LAYER_CODE[layerSel.getValue()];
  var month = MONTHS.indexOf(monthSel.getValue()) + 4;
  return prefix + '_' + key + '_' + yearSel.getValue() + pad(month);
}

// ---------------------------------------------------------------- widgets
var title = ui.Label('Iowa soil-moisture drought', {fontSize: '20px', fontWeight: 'bold'});
var author = ui.Label('Quazi Umme Rukiya, University of Iowa (SEES 3050, Fall 2026)', {fontSize: '12px', color: '555555'});
var intro = ui.Label('County drought from SMAP L4 and ERA5-Land soil moisture, ranked against a baseline ' +
  'and classified with U.S. Drought Monitor percentile categories (April-October).', {fontSize: '12px'});

var datasetSel = ui.Select({items: Object.keys(TABLES), value: 'SMAP L4', onChange: onDataset});
var layerSel = ui.Select({items: Object.keys(LAYER_CODE), value: 'Root zone (0-100 cm)', onChange: draw});
var yearSel = ui.Select({items: range(2015, 2026), value: '2023', onChange: draw});
var monthSel = ui.Select({items: MONTHS, value: 'June', onChange: draw});
var showSel = ui.Select({items: ['County drought class', '% of county in drought'],
  value: 'County drought class', onChange: draw});

function row(label, widget) {
  return ui.Panel([ui.Label(label, {width: '90px', margin: '12px 4px 4px 8px'}), widget],
    ui.Panel.Layout.flow('horizontal'));
}

var status = ui.Label('', {fontSize: '12px', color: '555555'});
var legend = ui.Panel();
var chartPanel = ui.Panel([ui.Label('Click a county to see its drought over time.', {fontSize: '12px'})]);

var panel = ui.Panel({
  widgets: [title, author, intro, row('Dataset', datasetSel), row('Soil layer', layerSel), row('Year', yearSel),
    row('Month', monthSel), row('Show', showSel), status, legend, chartPanel],
  style: {width: '360px', padding: '8px'}
});
ui.root.insert(0, panel);
Map.setOptions('TERRAIN');
Map.centerObject(TABLES['SMAP L4'], 7);
Map.style().set('cursor', 'crosshair');

// ---------------------------------------------------------------- map
function onDataset() {
  var y = YEARS[datasetSel.getValue()];
  var current = Number(yearSel.getValue());
  yearSel.items().reset(range(y[0], y[1]));
  yearSel.setValue(String(Math.min(Math.max(current, y[0]), y[1])), false);
  draw();
}

function buildLegend(isClass) {
  legend.clear();
  legend.add(ui.Label(isClass ? 'County class (worst class covering at least 25% of the county)'
                              : '% of county area at or below the 20th percentile',
    {fontWeight: 'bold', fontSize: '12px'}));
  var colors = isClass ? CLASS_COLORS : PCT_COLORS;
  var labels = isClass ? CLASS_LABELS : ['0-10', '10-25', '25-50', '50-75', '75-100'];
  for (var i = 0; i < colors.length; i++) {
    legend.add(ui.Panel([
      ui.Label('', {backgroundColor: colors[i], padding: '8px', margin: '2px 6px 2px 8px', border: '1px solid #999'}),
      ui.Label(labels[i], {fontSize: '12px', margin: '4px'})
    ], ui.Panel.Layout.flow('horizontal')));
  }
}

function draw() {
  var fc = TABLES[datasetSel.getValue()];
  var isClass = showSel.getValue() === 'County drought class';
  var prop = propertyName(isClass ? 'c' : 'p');
  var colors = ee.List(isClass ? CLASS_COLORS : PCT_COLORS);
  var styled = fc.map(function(f) {
    var v = ee.Number(f.get(prop));
    var idx = isClass
      ? v.add(1)                                              // -1..4 -> 0..5
      : ee.List([10, 25, 50, 75]).filter(ee.Filter.lte('item', v)).size();   // fixed % classes
    return f.set('style', {color: '444444', width: 1,
                           fillColor: ee.String(colors.get(idx)).cat('dd')});
  });
  Map.layers().reset([
    ui.Map.Layer(styled.style({styleProperty: 'style'}), {},
                 'Drought ' + yearSel.getValue() + ' ' + monthSel.getValue())
  ]);
  buildLegend(isClass);
  status.setValue(datasetSel.getValue() + ', ' + layerSel.getValue() + ', ' + monthSel.getValue() + ' ' +
    yearSel.getValue() + ' (baseline ' + BASELINE[datasetSel.getValue()] + '). Loading...');
  var counted = fc.filter(ee.Filter.gte(propertyName('p'), 25)).size();
  counted.evaluate(function(n) {
    status.setValue(datasetSel.getValue() + ', ' + layerSel.getValue() + ', ' + monthSel.getValue() + ' ' +
      yearSel.getValue() + ' (baseline ' + BASELINE[datasetSel.getValue()] + '): ' + n +
      ' counties with at least 25% of their area in drought.');
  });
}

// ---------------------------------------------------------------- county time series on click
Map.onClick(function(coords) {
  var fc = TABLES[datasetSel.getValue()];
  var county = fc.filterBounds(ee.Geometry.Point([coords.lon, coords.lat])).first();
  var key = CODE[datasetSel.getValue()] + LAYER_CODE[layerSel.getValue()];
  chartPanel.clear();
  chartPanel.add(ui.Label('Loading county...', {fontSize: '12px'}));
  ee.Algorithms.If(county, ee.Feature(county).get('NAME'), null).evaluate(function(name) {
    chartPanel.clear();
    if (!name) {
      chartPanel.add(ui.Label('Click inside Iowa.', {fontSize: '12px'}));
      return;
    }
    var f = ee.Feature(county);
    var keys = f.propertyNames().filter(ee.Filter.stringStartsWith('item', 'p_' + key + '_')).sort();
    var values = ee.Array(keys.map(function(k) { return f.get(k); }));
    var xKeep = keys.map(function(k) {                     // p_SR_YYYYMM -> decimal year
      k = ee.String(k);
      var yr = ee.Number.parse(k.slice(-6, -2));
      var mo = ee.Number.parse(k.slice(-2));
      return yr.add(mo.subtract(1).divide(12));
    });
    var chart = ui.Chart.array.values(values, 0, xKeep)
      .setChartType('ScatterChart')
      .setOptions({
        title: name + ' County: % area in drought (' + datasetSel.getValue() + ', ' + layerSel.getValue() + ')',
        hAxis: {title: 'Year', format: '####'},
        vAxis: {title: '% of county area', viewWindow: {min: 0, max: 100}},
        pointSize: 3, lineWidth: 0, legend: {position: 'none'}, colors: ['#d95f0e']
      });
    chartPanel.add(chart);
  });
});

draw();
