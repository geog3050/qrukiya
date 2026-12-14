# -*- coding: utf-8 -*-
"""SEES 3050 Drought toolbox (ArcGIS Pro Python toolbox).

Tool 1  Run Drought Analysis : SMAP L4 / ERA5-Land soil-moisture drought for a state or counties
Tool 2  Show Drought Month   : pick a year + month (dropdowns) and map county drought for it

Lives in FinalProject/toolbox; uses FinalProject/src/drought_tool.py, config.json and data/cache.
Needs the ArcGIS Pro environment with earthengine-api, geopandas and xarray (see README).
Author: Quazi Umme Rukiya (qrukiya), University of Iowa - SEES 3050 Geospatial Programming, Fall 2026.
"""
import os, sys, datetime as dt
import arcpy

HERE = os.path.dirname(os.path.abspath(__file__))
PROJECT = os.path.dirname(HERE)                                  # FinalProject folder
SRC = os.path.join(PROJECT, 'src')
if SRC not in sys.path:
    sys.path.insert(0, SRC)


def _config():
    import json
    try:
        with open(os.path.join(PROJECT, 'config.json')) as f:
            return json.load(f)
    except Exception:
        return {}

MONTHS = ['January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September',
          'October', 'November', 'December']
LEVELS = {'D0 abnormally dry (<= 30th pct)': (30, 20), 'D1 moderate drought (<= 20th pct)': (20, 10),
          'D2 severe drought (<= 10th pct)': (10, 5), 'D3 extreme drought (<= 5th pct)': (5, 2)}
LAYERS = {'Root zone (0-100 cm)': 'sm_rootzone', 'Surface (0-5 cm)': 'sm_surface'}
FIRST_YEAR = {'SMAP': 2015, 'ERA5-Land': 1950}
SHOW_FIELDS = {'County drought class (USDM colours)': 'county_class',
               '% of county area in D0 or worse (<= 30th pct)': 'pct_D0',
               '% of county area in D1 or worse (<= 20th pct)': 'pct_D1',
               '% of county area in D2 or worse (<= 10th pct)': 'pct_D2',
               '% of county area in D3 or worse (<= 5th pct)': 'pct_D3',
               '% of county area in D4 (<= 2nd pct)': 'pct_D4',
               'Mean percentile (low = dry)': 'mean_pct'}
USDM_LABELS = {'None': 'No drought (> 30th percentile)',
               'D0': 'D0 Abnormally dry (21-30th percentile)',
               'D1': 'D1 Moderate drought (11-20th percentile)',
               'D2': 'D2 Severe drought (6-10th percentile)',
               'D3': 'D3 Extreme drought (3-5th percentile)',
               'D4': 'D4 Exceptional drought (0-2nd percentile)'}
USDM_RGB = {'None': [242, 242, 242], 'D0': [255, 255, 0], 'D1': [252, 211, 127], 'D2': [255, 170, 0],
            'D3': [230, 0, 0], 'D4': [115, 0, 0]}
FIXED_BREAKS = {'pct_area_drought': [10, 25, 50, 75, 100], 'pct_area_severe': [10, 25, 50, 75, 100],
                **{f'pct_D{i}': [10, 25, 50, 75, 100] for i in range(5)},
                'mean_pct': [10, 20, 30, 50, 100]}


def _style(lyr, field):
    """Fixed colours so they mean the same thing in every month (USDM colours for the class field)."""
    aprx = arcpy.mp.ArcGISProject('CURRENT')
    sym = lyr.symbology
    if field == 'county_class':
        sym.updateRenderer('UniqueValueRenderer')
        sym.renderer.fields = ['county_class']
        try:                                              # list every class in the legend, even if absent
            have = {str(it.values[0][0]) for g in sym.renderer.groups for it in g.items}
            missing = [[k] for k in USDM_LABELS if k not in have]
            if missing:
                sym.renderer.addValues({sym.renderer.groups[0].heading: missing})
        except Exception:
            pass
        for grp in sym.renderer.groups:
            grp.heading = 'County drought class (USDM categories)'
            for it in grp.items:
                v = str(it.values[0][0])
                it.symbol.color = {'RGB': USDM_RGB.get(v, [200, 200, 200]) + [100]}
                it.label = USDM_LABELS.get(v, v)
        lyr.symbology = sym
        _labels(lyr)
        return

    sym.updateRenderer('GraduatedColorsRenderer')
    sym.renderer.classificationField = field
    sym.renderer.breakCount = 5
    ramp = 'Yellow-Orange-Red (5 Classes)'
    sym.renderer.colorRamp = aprx.listColorRamps(ramp)[0]
    breaks = FIXED_BREAKS[field]
    lo = 0
    for brk, up in zip(sym.renderer.classBreaks, breaks):
        brk.upperBound = up
        brk.label = f'{lo:g} - {up:g}' + (' % of county area' if field != 'mean_pct' else ' percentile')
        lo = up
    if field == 'mean_pct':                       # low percentile = dry -> reverse ramp
        sym.renderer.colorRamp = aprx.listColorRamps(ramp)[0]
        try:
            sym.renderer.flipColorRamp()
        except Exception:
            pass
    lyr.symbology = sym
    _labels(lyr)


def _labels(lyr):
    """County names as labels."""
    try:
        lc = lyr.listLabelClasses()[0]
        try:
            lc.expressionEngine = 'Arcade'
            lc.expression = '$feature.NAME'
        except Exception:
            lc.expressionEngine = 'Python'
            lc.expression = '[NAME]'
        lc.visible = True
        lyr.showLabels = True
        arcpy.AddMessage(f'labels: {lc.expressionEngine} {lc.expression} | on={lyr.showLabels}')
    except Exception as ex:
        arcpy.AddWarning(f'labels not set automatically ({ex}); use Labeling tab > Label, field NAME')


def _to_gdb(gpkg, folder, names):
    gdb = os.path.join(folder, 'drought.gdb')
    if not arcpy.Exists(gdb):
        arcpy.management.CreateFileGDB(folder, 'drought.gdb')
    out = {}
    for n in names:
        fc = os.path.join(gdb, n)
        if arcpy.Exists(fc):
            arcpy.management.Delete(fc)
        arcpy.conversion.ExportFeatures(f'{gpkg}\\main.{n}', fc)
        out[n] = fc
    return out


class Toolbox:
    def __init__(self):
        self.label = 'SEES 3050 Drought'
        self.alias = 'sees3050drought'
        self.tools = [RunDrought, ShowMonth]


class RunDrought:
    def __init__(self):
        self.label = '1 Run Drought Analysis'
        self.description = ('Soil-moisture drought from SMAP L4 or ERA5-Land (Google Earth Engine): per-pixel '
                            'percentiles vs a baseline, USDM-style classes, area-weighted county statistics.')
        self.canRunInBackground = False

    def getParameterInfo(self):
        def p(name, label, dtype, ptype='Required', direction='Input', multi=False):
            return arcpy.Parameter(name=name, displayName=label, datatype=dtype, parameterType=ptype,
                                   direction=direction, multiValue=multi)
        ds = p('dataset', 'Dataset', 'GPString');            ds.filter.list = list(FIRST_YEAR); ds.value = 'SMAP'
        ly = p('layer', 'Soil layer', 'GPString');           ly.filter.list = list(LAYERS); ly.value = 'Root zone (0-100 cm)'
        st = p('state', 'State', 'GPString')
        import drought_tool as dtool
        st.filter.list = sorted(dtool.STATES); st.value = 'IA'
        co = p('counties', 'Counties (empty = whole state)', 'GPString', 'Optional', multi=True)
        y0 = p('start_year', 'Start year', 'GPLong');          y0.value = 2015
        y1 = p('end_year', 'End year', 'GPLong');              y1.value = dt.date.today().year
        mo = p('months', 'Months', 'GPString', multi=True);   mo.filter.list = MONTHS; mo.value = MONTHS[3:10]
        lv = p('level', 'Drought level', 'GPString');         lv.filter.list = list(LEVELS)
        lv.value = 'D1 moderate drought (<= 20th pct)'
        ca = p('county_pct', 'County in drought if at least this % of its area is (%)', 'GPDouble')
        ca.value = 25; ca.filter.type = 'Range'; ca.filter.list = [1, 100]
        b0 = p('base_start', 'Baseline start year (empty = default)', 'GPLong', 'Optional')
        b1 = p('base_end', 'Baseline end year (empty = default)', 'GPLong', 'Optional')
        pl = p('pool', 'Months pooled into baseline (+/-)', 'GPLong'); pl.value = 1; pl.filter.list = [0, 1, 2]
        sm = p('smooth', 'Running-mean window (months, 1 = off)', 'GPLong'); sm.value = 1; sm.filter.list = [1, 2, 3]
        cfg = _config()
        of = p('out_folder', 'Output folder', 'DEFolder')
        of.value = os.path.join(PROJECT, cfg.get('folders', {}).get('outputs', 'outputs'), 'toolbox_runs')
        ep = p('ee_project', 'Earth Engine Cloud project', 'GPString'); ep.value = cfg.get('earth_engine_project', '')
        out = p('out_fc', 'Output county drought', 'DEFeatureClass', 'Derived', 'Output')
        for q in (b0, b1, pl, sm, ep):
            q.category = 'Advanced'
        return [ds, ly, st, co, y0, y1, mo, lv, ca, b0, b1, pl, sm, of, ep, out]

    def updateParameters(self, params):
        ds, y0 = params[0], params[4]
        first = FIRST_YEAR.get(ds.valueAsText, 2015)
        years = list(range(first, dt.date.today().year + 1))
        params[4].filter.list = years
        params[5].filter.list = years
        if ds.altered and not ds.hasBeenValidated and y0.value and y0.value < first:
            y0.value = first
        st = params[2]
        if st.altered and not st.hasBeenValidated:      # county list from cache, if downloaded before
            f = os.path.join(PROJECT, 'data', 'cache', f'counties_{st.valueAsText}.gpkg')
            if arcpy.Exists(f'{f}\\main.counties_{st.valueAsText}'):
                with arcpy.da.SearchCursor(f'{f}\\main.counties_{st.valueAsText}', ['NAME']) as cur:
                    params[3].filter.list = sorted({r[0] for r in cur})
            else:
                params[3].filter.list = []

    def updateMessages(self, params):
        if params[4].value and params[5].value and params[4].value > params[5].value:
            params[5].setErrorMessage('End year must be >= start year')
        if (params[9].value is None) != (params[10].value is None):
            params[10].setErrorMessage('Give both baseline years, or neither')

    def execute(self, params, messages):
        import logging, importlib
        import drought_tool as dtool
        importlib.reload(dtool)

        class ToArcpy(logging.Handler):
            def emit(self, record):
                arcpy.AddMessage(self.format(record))
        setup = dtool._setup_log
        def _setup(out):
            setup(out)
            h = ToArcpy(); h.setFormatter(logging.Formatter('%(message)s'))
            dtool.log.handlers = [x for x in dtool.log.handlers if not isinstance(x, logging.StreamHandler)
                                  or isinstance(x, logging.FileHandler)] + [h]
        dtool._setup_log = _setup

        v = {q.name: q for q in params}
        cache = os.path.join(PROJECT, _config().get('folders', {}).get('cache', os.path.join('data', 'cache')))
        pct, sev = LEVELS[v['level'].valueAsText]
        months = sorted(MONTHS.index(m) + 1 for m in v['months'].values)
        base = (int(v['base_start'].value), int(v['base_end'].value)) if v['base_start'].value else None
        counties = list(v['counties'].values) if v['counties'].values else None
        R = dtool.run(v['out_folder'].valueAsText, dataset=v['dataset'].valueAsText,
                      layer=LAYERS[v['layer'].valueAsText], state=v['state'].valueAsText, counties=counties,
                      years=(int(v['start_year'].value), int(v['end_year'].value)), months=months, baseline=base,
                      percentile=pct, severe=sev, county_area_pct=float(v['county_pct'].value),
                      pool_months=int(v['pool'].value), smooth_months=int(v['smooth'].value),
                      cache_dir=cache, ee_project=v['ee_project'].valueAsText)

        fcs = _to_gdb(str(R['gpkg']), str(R['folder']), ['county_drought_monthly', 'county_longest_run'])
        arcpy.AddMessage(f"file geodatabase: {os.path.join(str(R['folder']), 'drought.gdb')}")
        params[-1].value = fcs['county_drought_monthly']
        try:
            m = arcpy.mp.ArcGISProject('CURRENT').listMaps()[0]
            lr = m.addDataFromPath(fcs['county_longest_run'])
            lr.name = f"{R['tag']} - longest drought run"
            lr.visible = False
            lyr = m.addDataFromPath(fcs['county_drought_monthly'])
            lyr.name = f"{R['tag']} - county drought (time)"
            _style(lyr, 'pct_area_drought')
            lyr.enableTime('month_start')
            arcpy.AddMessage('Added to map. Time tab: Span 0, Step 1 Months, type a Start date like 6/1/2023. '
                             'Or use tool 2 to pick a month.')
        except Exception as ex:
            arcpy.AddWarning(f'could not add to map automatically: {ex}')


class ShowMonth:
    def __init__(self):
        self.label = '2 Show Drought Month'
        self.description = 'Map county drought for one year and month (works without the time slider).'
        self.canRunInBackground = False

    def getParameterInfo(self):
        fc = arcpy.Parameter(name='in_fc', displayName='County drought feature class (from tool 1)',
                             datatype='DEFeatureClass', parameterType='Required', direction='Input')
        yr = arcpy.Parameter(name='year', displayName='Year', datatype='GPLong', parameterType='Required',
                             direction='Input')
        mo = arcpy.Parameter(name='month', displayName='Month', datatype='GPString', parameterType='Required',
                             direction='Input')
        fd = arcpy.Parameter(name='field', displayName='Show', datatype='GPString', parameterType='Required',
                             direction='Input')
        fd.filter.list = list(SHOW_FIELDS); fd.value = 'County drought class (USDM colours)'
        return [fc, yr, mo, fd]

    def updateParameters(self, params):
        fc = params[0]
        if fc.value and fc.altered and not fc.hasBeenValidated:
            try:
                with arcpy.da.SearchCursor(fc.valueAsText, ['month']) as cur:
                    months = sorted({r[0] for r in cur})
                params[1].filter.list = sorted({int(x[:4]) for x in months})
                params[2].filter.list = [MONTHS[i - 1] for i in sorted({int(x[5:7]) for x in months})]
            except Exception:
                pass

    def execute(self, params, messages):
        fc, year = params[0].valueAsText, int(params[1].value)
        mnum = MONTHS.index(params[2].valueAsText) + 1
        key, field = f'{year}-{mnum:02d}', SHOW_FIELDS[params[3].valueAsText]
        with arcpy.da.SearchCursor(fc, [field], f"month = '{key}'") as cur:
            vals = [r[0] for r in cur if r[0] is not None]
        if field == 'county_class':
            from collections import Counter
            summary = ', '.join(f'{k}: {n}' for k, n in sorted(Counter(vals).items()))
        if not vals:
            arcpy.AddError(f'No data for {key} in this feature class.')
            return
        m = arcpy.mp.ArcGISProject('CURRENT').listMaps()[0]
        base = os.path.basename(fc)
        def same(l):
            try:
                return os.path.basename(l.dataSource).lower() == base.lower()
            except Exception:
                return False
        lyr = next((l for l in m.listLayers() if l.name.startswith('Drought month view') and same(l)), None)
        if lyr is None:
            lyr = m.addDataFromPath(fc)                 # separate copy WITHOUT time, so the slider can't hide it
        lyr.definitionQuery = f"month = '{key}'"
        lyr.name = f'Drought month view - {key} - {params[3].valueAsText}'
        _style(lyr, field)
        stats = summary if field == 'county_class' else f'mean {sum(vals) / len(vals):.1f}, max {max(vals):.1f}'
        arcpy.AddMessage(f'{key}: {len(vals)} counties | {stats} ({base}). '
                         f'If the map looks empty, turn OFF the Time button on the Time tab.')
