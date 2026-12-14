"""
SEES 3050 - Automated soil-moisture drought tool (SMAP L4 / ERA5-Land)
======================================================================
One function, run(), does the whole workflow for any US state (or a subset of its counties):

  1. fetch monthly soil moisture from Google Earth Engine (server-side averaging; small results, cached)
  2. per-pixel percentiles vs. a baseline (monthly anomalies, +/- pool_months pooling, Weibull position)
  3. USDM-style classes (D0-D4) per pixel
  4. area-weighted county statistics (pixel footprints x counties in an equal-area CRS)
  5. outputs: GeoPackage (county drought by month, pixel classes, longest drought run), CSV tables, PNG maps
publish() then puts the county layer on ArcGIS Online as a time-enabled hosted feature layer.

Requires: earthengine-api, geopandas, xarray, netCDF4, matplotlib (+ arcgis for publish).
Author: Quazi Umme Rukiya (qrukiya), University of Iowa - SEES 3050 Geospatial Programming, Fall 2026.
"""
import calendar, datetime as dt, hashlib, json, logging, sys, time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
import geopandas as gpd
from shapely.geometry import box

DATASETS = {
    'SMAP': {'collection': 'NASA/SMAP/SPL4SMGP/008', 'first_year': 2015, 'baseline': (2015, 2025),
             'label': 'SMAP L4 (V8)'},
    'ERA5-Land': {'collection': 'ECMWF/ERA5_LAND/MONTHLY_AGGR', 'first_year': 1950, 'baseline': (1990, 2025),
                  'label': 'ERA5-Land'},
}
LAYERS = ('sm_surface', 'sm_rootzone')
ERA5_LAYERS = ['volumetric_soil_water_layer_1', 'volumetric_soil_water_layer_2', 'volumetric_soil_water_layer_3']
ERA5_THICKNESS_CM = np.array([7.0, 21.0, 72.0])          # 0-7, 7-28, 28-100 cm
USDM_BREAKS = (30, 20, 10, 5, 2)                         # D0..D4 percentile upper limits (Svoboda et al. 2002)
COUNTIES_URL = 'https://www2.census.gov/geo/tiger/GENZ2022/shp/cb_2022_us_county_500k.zip'
STATES = dict(AL='01', AK='02', AZ='04', AR='05', CA='06', CO='08', CT='09', DE='10', DC='11', FL='12', GA='13',
              HI='15', ID='16', IL='17', IN='18', IA='19', KS='20', KY='21', LA='22', ME='23', MD='24', MA='25',
              MI='26', MN='27', MS='28', MO='29', MT='30', NE='31', NV='32', NH='33', NJ='34', NM='35', NY='36',
              NC='37', ND='38', OH='39', OK='40', OR='41', PA='42', RI='44', SC='45', SD='46', TN='47', TX='48',
              UT='49', VT='50', VA='51', WA='53', WV='54', WI='55', WY='56')
AREA_CRS = 'EPSG:5070'                                   # NAD83 / CONUS Albers (equal area)

log = logging.getLogger('drought_tool')


# ----------------------------------------------------------------------------- helpers
def _setup_log(out):
    log.setLevel(logging.INFO)
    log.propagate = False
    for h in list(log.handlers):
        log.removeHandler(h)
    fmt = logging.Formatter('%(asctime)s %(message)s', '%H:%M:%S')
    for h in (logging.StreamHandler(sys.stdout), logging.FileHandler(out / 'run.log', encoding='utf-8')):
        h.setFormatter(fmt)
        log.addHandler(h)


def utm_crs(lon):
    """NAD83 / UTM zone (north) for a longitude, e.g. Iowa -> EPSG:26915."""
    return f'EPSG:{26900 + int((lon + 180) // 6) + 1}'


def save_nc(ds, path):
    enc = {v: {'zlib': True, 'complevel': 4, 'dtype': 'float32'} for v in ds.data_vars if ds[v].dtype.kind == 'f'}
    ds.to_netcdf(path, encoding=enc)


def load_counties(state, counties, cache_dir):
    """County polygons for a state (cached); optional subset by county NAME or 5-digit GEOID."""
    state = state.upper()
    if state not in STATES:
        raise ValueError(f'unknown state {state!r}')
    f = Path(cache_dir) / f'counties_{state}.gpkg'
    if not f.exists():
        allc = gpd.read_file(COUNTIES_URL)
        allc[allc['STATEFP'] == STATES[state]][['GEOID', 'NAME', 'geometry']].to_crs(4326).to_file(f, driver='GPKG')
    c = gpd.read_file(f)
    for fld in ('GEOID', 'NAME'):
        if fld not in c.columns:
            raise KeyError(f'county file {f} has no {fld} field')
    if c.crs is None:
        raise ValueError(f'county file {f} has no coordinate system')
    c = c.to_crs(4326)
    c['GEOID'] = c['GEOID'].astype(str)
    if counties:
        want = {str(x).strip().lower() for x in counties}
        c = c[c['NAME'].str.lower().isin(want) | c['GEOID'].isin(want)]
        if c.empty:
            raise ValueError(f'none of {counties} found in {state}')
    return c.reset_index(drop=True)


# ----------------------------------------------------------------------------- Earth Engine fetch
def _region_to_ds(rows, value_cols, has_time):
    df = pd.DataFrame(rows[1:], columns=rows[0])
    df[['latitude', 'longitude']] = df[['latitude', 'longitude']].round(5)
    if has_time:
        df['time'] = pd.to_datetime(df['time'], unit='ms').dt.to_period('M').dt.to_timestamp()
        idx = ['time', 'latitude', 'longitude']
    else:
        idx = ['latitude', 'longitude']
    return df.set_index(idx)[value_cols].to_xarray().sortby('latitude', ascending=False)


def _fetch_smap_month(ee, col, proj, rect, y, m, min_valid_frac):
    start = ee.Date.fromYMD(y, m, 1)
    c = col.filterDate(start, start.advance(1, 'month')).select(list(LAYERS))
    img = c.mean().addBands(c.count().rename([f'n_{b}' for b in LAYERS]))
    rows = ee.ImageCollection([img]).getRegion(rect, crs=proj).getInfo()
    ds = _region_to_ds(rows, list(LAYERS) + [f'n_{b}' for b in LAYERS], has_time=False)
    n_exp = calendar.monthrange(y, m)[1] * 8                     # 3-hourly steps
    for b in LAYERS:
        ds[b] = ds[b].where(ds[f'n_{b}'].fillna(0) >= min_valid_frac * n_exp)
    for b in LAYERS:
        ds[f'n_{b}'] = ds[f'n_{b}'].fillna(0).astype('int16')
    ds.attrs.update(n_expected=n_exp, min_valid_frac=min_valid_frac)
    return ds.expand_dims(time=[pd.Timestamp(y, m, 1)])


def _fetch_era5_year(ee, col, proj, rect, y, months):
    c = (col.filterDate(f'{y}-01-01', f'{y + 1}-01-01')
            .filter(ee.Filter.calendarRange(min(months), max(months), 'month')).select(ERA5_LAYERS))
    rows = c.getRegion(rect, crs=proj).getInfo()
    if len(rows) < 2:
        return None
    ds = _region_to_ds(rows, ERA5_LAYERS, has_time=True)
    ds = ds.sel(time=ds['time.month'].isin(months))
    L = np.stack([ds[v].values for v in ERA5_LAYERS], axis=-1)
    out = xr.Dataset({'sm_surface': ds[ERA5_LAYERS[0]],
                      'sm_rootzone': (ds[ERA5_LAYERS[0]].dims, (L * ERA5_THICKNESS_CM).sum(-1) / ERA5_THICKNESS_CM.sum())},
                     coords=ds.coords)
    out['sm_rootzone'] = out['sm_rootzone'].where(np.isfinite(L).all(-1))
    return out


_EE = {}


def init_earth_engine(project):
    """Start Earth Engine once per session (asks for a browser sign-in the first time only)."""
    if 'ee' not in _EE:
        import ee
        if not project:
            raise ValueError('Earth Engine project is not set (config.json: earth_engine_project)')
        try:
            ee.Initialize(project=project)
        except Exception:
            ee.Authenticate()
            ee.Initialize(project=project)
        _EE['ee'] = ee
    return _EE['ee']


def get_monthly(dataset, aoi, years, months, cache_dir, min_valid_frac=0.75, ee_project=None):
    """Monthly soil moisture over the AOI bounding box (cached: one file per month for SMAP, per year for
    ERA5-Land). Earth Engine is contacted only for months missing from the cache."""
    spec = DATASETS[dataset]
    cache = Path(cache_dir)
    cache.mkdir(parents=True, exist_ok=True)
    today = pd.Timestamp.today().normalize()
    parts, ctx = [], {}

    def context():                                   # Earth Engine objects, created on first use only
        if not ctx:
            ee = init_earth_engine(ee_project)
            col = ee.ImageCollection(spec['collection'])
            band = 'sm_rootzone' if dataset == 'SMAP' else ERA5_LAYERS[0]
            w, s, e, n = aoi.total_bounds + np.array([-0.1, -0.1, 0.1, 0.1])
            ctx.update(ee=ee, col=col, proj=col.first().select(band).projection(),
                       rect=ee.Geometry.Rectangle([float(w), float(s), float(e), float(n)]))
        return ctx

    if dataset == 'SMAP':
        for y in years:
            for m in months:
                f = cache / f'{y}-{m:02d}.nc'
                if f.exists():
                    parts.append(xr.open_dataset(f).load())
                    continue
                month_end = pd.Timestamp(y, m, 1) + pd.offsets.MonthEnd(0)
                if y < spec['first_year'] or month_end + pd.Timedelta(days=5) > today:
                    continue                          # outside the record or not complete yet
                c = context()
                for attempt in range(3):
                    try:
                        ds = _fetch_smap_month(c['ee'], c['col'], c['proj'], c['rect'], y, m, min_valid_frac)
                        save_nc(ds, f)
                        parts.append(ds)
                        log.info(f'  fetched SMAP {y}-{m:02d}')
                        break
                    except Exception as ex:
                        log.info(f'  retry {y}-{m:02d}: {str(ex)[:120]}')
                        time.sleep(10)
    else:
        for y in years:
            f = cache / f'{y}.nc'
            if f.exists():
                parts.append(xr.open_dataset(f).load())
                continue
            if y < spec['first_year'] or pd.Timestamp(y, min(months), 1) > today:
                continue
            c = context()
            for attempt in range(3):
                try:
                    ds = _fetch_era5_year(c['ee'], c['col'], c['proj'], c['rect'], y, months)
                    if ds is not None:
                        if ds.sizes['time'] == len(months):        # cache complete years only
                            save_nc(ds, f)
                        parts.append(ds)
                        log.info(f'  fetched ERA5-Land {y} ({ds.sizes["time"]} months)')
                    break
                except Exception as ex:
                    log.info(f'  retry {y}: {str(ex)[:120]}')
                    time.sleep(10)
    if not parts:
        raise RuntimeError(f'no {dataset} data for years {years[0]}-{years[-1]}: check the years, '
                           f'the cache folder and the Earth Engine sign-in')
    ds = xr.concat(parts, dim='time', data_vars='all').sortby('time')
    return ds.sel(time=ds['time.month'].isin(list(months)))


# ----------------------------------------------------------------------------- drought math
def smooth_in_season(da, k):
    if k <= 1:
        return da
    return da.groupby('time.year').map(lambda g: g.rolling(time=k, center=True, min_periods=1).mean())


def percentiles(da, base_years, halfwidth, season):
    """Weibull percentile (100*rank/(N+1)) of each month vs. baseline monthly anomalies pooled +/- halfwidth months."""
    yrs, mons = da['time.year'].values, da['time.month'].values
    base = (yrs >= base_years[0]) & (yrs <= base_years[1])
    A = da.values.astype('float64').copy()
    for m in season:
        sel = mons == m
        if (sel & base).any():
            A[sel] -= np.nanmean(A[sel & base], axis=0)
    out = np.full(A.shape, np.nan, dtype='float32')
    n_max = {}
    for m in season:
        win = [w for w in season if abs(w - m) <= halfwidth]
        S = A[np.isin(mons, win) & base]
        N = np.isfinite(S).sum(axis=0)
        for i in np.where(mons == m)[0]:
            v = A[i]
            r = (S <= v[None]).sum(axis=0)
            if base[i]:            # month is part of the baseline sample: rank among N
                p_ = 100 * r / (N + 1)
            else:                  # month outside the baseline: rank as one extra value among N + 1
                p_ = 100 * (r + 1) / (N + 2)
            out[i] = np.where(np.isfinite(v) & (N > 0), p_, np.nan)
        n_max[m] = int(N.max()) if N.size else 0
    return xr.DataArray(out, coords=da.coords, dims=da.dims), n_max


def usdm_class(p, breaks=USDM_BREAKS):
    """-9 no data, -1 none, 0..4 = D0..D4."""
    cls = np.full(p.shape, -1, dtype='int8')
    for i, b in enumerate(breaks):
        cls[p <= b] = i
    cls[~np.isfinite(p)] = -9
    return cls


def build_pieces(lat, lon, counties):
    hy, hx = abs(np.median(np.diff(lat))) / 2, abs(np.median(np.diff(lon))) / 2
    LA, LO = np.meshgrid(lat, lon, indexing='ij')
    IY, IX = np.meshgrid(np.arange(len(lat)), np.arange(len(lon)), indexing='ij')
    cells = gpd.GeoDataFrame({'iy': IY.ravel(), 'ix': IX.ravel()},
                             geometry=[box(x - hx, y - hy, x + hx, y + hy).segmentize(0.01)
                                       for y, x in zip(LA.ravel(), LO.ravel())], crs=4326)
    W = gpd.overlay(cells.to_crs(AREA_CRS), counties[['GEOID', 'NAME', 'geometry']].to_crs(AREA_CRS),
                    how='intersection')
    W['area_km2'] = W.area / 1e6
    return W


def county_table(pct, sm, W, times, thr, sev, cthr, breaks=USDM_BREAKS):
    iy, ix, a = W['iy'].values, W['ix'].values, W['area_km2'].values
    pv, sv = pct[:, iy, ix].ravel(), sm[:, iy, ix].ravel()
    nt, nw = len(times), len(W)
    df = pd.DataFrame({'month': np.repeat(times, nw), 'GEOID': np.tile(W['GEOID'].values, nt),
                       'NAME': np.tile(W['NAME'].values, nt), 'a': np.tile(a, nt)})
    ok = np.isfinite(pv)
    df['va'] = np.where(ok, df['a'], 0.0)
    df['da'] = np.where(ok & (pv <= thr), df['a'], 0.0)
    df['sa'] = np.where(ok & (pv <= sev), df['a'], 0.0)
    df['pw'] = np.where(ok, pv, 0.0) * df['va']
    df['sw'] = np.where(ok, sv, 0.0) * df['va']
    dcols = [f'd{i}' for i in range(len(breaks))]
    for c, b in zip(dcols, breaks):                       # area at class Di or worse
        df[c] = np.where(ok & (pv <= b), df['a'], 0.0)
    g = df.groupby(['GEOID', 'NAME', 'month'], as_index=False)[['a', 'va', 'da', 'sa', 'pw', 'sw'] + dcols].sum()
    with np.errstate(invalid='ignore', divide='ignore'):
        t = pd.DataFrame({'GEOID': g['GEOID'], 'NAME': g['NAME'], 'month': g['month'],
                          'mean_sm': g['sw'] / g['va'], 'mean_pct': g['pw'] / g['va'],
                          'pct_area_drought': 100 * g['da'] / g['va'], 'pct_area_severe': 100 * g['sa'] / g['va'],
                          'valid_area_frac': g['va'] / g['a']})
        s = df.groupby('month')[['va', 'da', 'sa']].sum()
        state = pd.DataFrame({'month': s.index, 'pct_area_drought': 100 * s['da'].values / s['va'].values,
                              'pct_area_severe': 100 * s['sa'].values / s['va'].values})
    t['county_drought'] = (t['pct_area_drought'] >= cthr).astype('int8')
    cls = np.full(len(t), 'None', dtype=object)
    for i, c in enumerate(dcols):
        with np.errstate(invalid='ignore', divide='ignore'):
            t[f'pct_D{i}'] = 100 * g[c] / g['va']
        cls[(t[f'pct_D{i}'] >= cthr).values] = f'D{i}'       # worst class covering >= cthr % of the county
    t['county_class'] = cls
    return t, state


def longest_run(county):
    """Longest run of consecutive county-drought months within one season, and the (first) year it happened."""
    d = county.sort_values(['GEOID', 'month']).assign(year=lambda x: x['month'].str[:4].astype(int))

    def run(flags):
        best = cur = 0
        for f in flags:
            cur = cur + 1 if f else 0
            best = max(best, cur)
        return best

    r = d.groupby(['GEOID', 'year'])['county_drought'].apply(run).reset_index(name='run_months')
    r = r.sort_values(['GEOID', 'run_months', 'year'], ascending=[True, False, True])
    return r.drop_duplicates('GEOID').reset_index(drop=True)


# ----------------------------------------------------------------------------- maps
USDM_COLORS = ['#bdbdbd', '#f2f2f2', '#FFFF00', '#FCD37F', '#FFAA00', '#E60000', '#730000']
USDM_LABELS = ['No data', 'No drought (> 30th pct)', 'D0 Abnormally dry (21-30th)', 'D1 Moderate (11-20th)',
               'D2 Severe (6-10th)', 'D3 Extreme (3-5th)', 'D4 Exceptional (0-2nd)']
USDM_BOUNDS = [-10, -1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 4.5]


def _furniture(ax, cm):
    cm.boundary.plot(ax=ax, color='black', lw=0.3)
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    L = max([v for v in (5e3, 1e4, 2e4, 5e4, 1e5, 2e5, 5e5) if v <= (x1 - x0) / 3] or [5e3])  # round length
    x, y = x0 + 0.04 * (x1 - x0), y0 + 0.05 * (y1 - y0)
    ax.plot([x, x + L], [y, y], color='black', lw=2.5)
    ax.text(x + L / 2, y + 0.03 * (y1 - y0), f'{L / 1000:g} km', ha='center', fontsize=7)
    ax.annotate('N', xy=(x1 - 0.04 * (x1 - x0), y1 - 0.05 * (y1 - y0)),
                xytext=(x1 - 0.04 * (x1 - x0), y1 - 0.2 * (y1 - y0)), ha='center', fontsize=9,
                arrowprops=dict(arrowstyle='-|>', color='black'))
    ax.set_axis_off()


def make_maps(pix, county_gdf, runs_gdf, snap, thr, period, title, png):
    import matplotlib
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.patches import Patch
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.6), dpi=150, constrained_layout=True)
    pix.plot(column='cls', ax=axes[0], cmap=ListedColormap(USDM_COLORS),
             norm=BoundaryNorm(USDM_BOUNDS, len(USDM_COLORS)), linewidth=0)
    axes[0].legend(handles=[Patch(facecolor=c, edgecolor='#888888', lw=0.4, label=l)
                            for c, l in zip(USDM_COLORS, USDM_LABELS)], fontsize=7, loc='center left',
                   bbox_to_anchor=(1.0, 0.5), title='USDM category (percentile)', title_fontsize=7, frameon=False)
    _furniture(axes[0], county_gdf); axes[0].set_title(f'(a) Pixel drought class, {snap}', fontsize=10)
    c = county_gdf[county_gdf['month'] == snap]
    c.plot(column='pct_area_drought', ax=axes[1], cmap='YlOrRd', vmin=0, vmax=100, legend=True,
           legend_kwds={'label': f'% of county area ≤ {thr}th pct', 'shrink': 0.7})
    for _, r in c.iterrows():                                            # county names
        pt = r.geometry.representative_point()
        axes[1].annotate(r['NAME'], (pt.x, pt.y), ha='center', va='center', fontsize=3.5, color='#333333')
    _furniture(axes[1], c); axes[1].set_title(f'(b) County area in drought, {snap}', fontsize=10)
    n_max = int(max(runs_gdf['run_months'].max(), 1))
    runs_gdf.plot(column='run_months', ax=axes[2], cmap='Oranges', norm=BoundaryNorm(np.arange(-0.5, n_max + 1), 256),
                  legend=True, legend_kwds={'label': 'consecutive months in drought', 'shrink': 0.7,
                                            'ticks': list(range(n_max + 1))})
    _furniture(axes[2], runs_gdf); axes[2].set_title(f'(c) Longest drought run, {period}', fontsize=10)
    fig.suptitle(title, fontsize=11)
    fig.savefig(png, dpi=200, bbox_inches='tight')
    plt.close(fig)


def make_timeseries(state_tab, thr, title, png):
    import matplotlib.pyplot as plt
    st = state_tab.assign(date=pd.to_datetime(state_tab['month']))
    full = pd.date_range(st['date'].min(), st['date'].max(), freq='MS')
    fig, ax = plt.subplots(figsize=(12, 3.4), dpi=150)
    for col, c, lab in [('pct_area_drought', '#0072B2', f'≤ {thr}th pct (drought)'),
                        ('pct_area_severe', '#D55E00', 'severe')]:
        s = st.set_index('date')[col].reindex(full)
        ax.plot(s.index, s.values, marker='o', ms=2.5, lw=1.2, color=c, label=lab)
    ax.set_ylabel('% of study area'); ax.set_ylim(0, 100); ax.grid(alpha=0.3)
    ax.legend(frameon=False, loc='upper left', bbox_to_anchor=(1.0, 1.0))
    ax.set_title(title)
    fig.savefig(png, dpi=200, bbox_inches='tight')
    plt.close(fig)


# ----------------------------------------------------------------------------- main tool
def check_inputs(dataset, layer, state, years, months, baseline, percentile, severe, county_area_pct,
                 pool_months, smooth_months, min_valid_frac):
    """Stop early, with a clear message, when a setting is out of range."""
    errs = []
    if dataset not in DATASETS:
        errs.append(f'dataset must be one of {list(DATASETS)}, got {dataset!r}')
    if layer not in LAYERS:
        errs.append(f'layer must be one of {LAYERS}, got {layer!r}')
    if str(state).upper() not in STATES:
        errs.append(f'unknown state {state!r} (use a two-letter code such as IA)')
    if len(years) != 2 or int(years[0]) > int(years[1]):
        errs.append(f'years must be (first, last) with first <= last, got {years}')
    if dataset in DATASETS and int(years[0]) < DATASETS[dataset]['first_year']:
        errs.append(f"{dataset} starts in {DATASETS[dataset]['first_year']}, got first year {years[0]}")
    if not months or any(m < 1 or m > 12 for m in months):
        errs.append(f'months must be between 1 and 12, got {months}')
    if baseline[0] > baseline[1]:
        errs.append(f'baseline must be (first, last), got {baseline}')
    if not 0 < severe <= percentile <= 50:
        errs.append(f'need 0 < severe ({severe}) <= percentile ({percentile}) <= 50')
    if not 0 < county_area_pct <= 100:
        errs.append(f'county_area_pct must be in (0, 100], got {county_area_pct}')
    if int(pool_months) not in (0, 1, 2) or int(smooth_months) not in (1, 2, 3):
        errs.append('pool_months must be 0-2 and smooth_months 1-3')
    if not 0 < min_valid_frac <= 1:
        errs.append(f'min_valid_frac must be in (0, 1], got {min_valid_frac}')
    if errs:
        raise ValueError('invalid settings:\n  - ' + '\n  - '.join(errs))


def run(out_dir, dataset='SMAP', layer='sm_rootzone', state='IA', counties=None,
        years=(2015, 2025), months=(4, 5, 6, 7, 8, 9, 10), baseline=None,
        percentile=20, severe=10, county_area_pct=25, pool_months=1, smooth_months=1,
        min_valid_frac=0.75, map_month=None, map_crs=None, cache_dir=None, ee_project=None):
    """Run the full drought workflow. Returns a dict with output paths and tables.

    out_dir         folder for all outputs (created if missing)
    dataset         'SMAP' or 'ERA5-Land'
    layer           'sm_rootzone' (default) or 'sm_surface'
    state, counties two-letter state; optional list of county names or GEOIDs (None = whole state)
    years, months   analysis period (inclusive year range; list of months)
    baseline        (first, last) year of the percentile baseline; None = dataset default
    percentile      drought threshold (default 20 = USDM D1); severe = 10 (D2)
    county_area_pct a county counts as 'in drought' when >= this % of its area is in drought
    pool_months     +/- months pooled into the baseline sample; smooth_months = running-mean window (1 = off)
    map_month       'YYYY-MM' for the maps (default: latest month); map_crs default = NAD83 UTM zone of the AOI
    cache_dir       folder for downloaded monthly data (default: out_dir/_cache)
    ee_project      Earth Engine Cloud project, used only when data are missing from the cache
    """
    t0 = time.time()
    spec = DATASETS.get(dataset)
    months = sorted(int(m) for m in months)
    baseline = tuple(baseline or (spec['baseline'] if spec else (0, 0)))
    check_inputs(dataset, layer, state, years, months, baseline, percentile, severe, county_area_pct,
                 pool_months, smooth_months, min_valid_frac)
    y_an = list(range(int(years[0]), int(years[1]) + 1))
    y_all = sorted(set(y_an) | set(range(baseline[0], baseline[1] + 1)))

    aoi_tag = state.upper() + ('' if not counties else '_' + hashlib.md5(
        ','.join(sorted(map(str, counties))).encode()).hexdigest()[:6])
    tag = f"{dataset.replace('-', '').lower()}_{layer.replace('sm_', '')}_{aoi_tag}"
    out = Path(out_dir) / tag
    for d in ('maps', 'tables'):
        (out / d).mkdir(parents=True, exist_ok=True)
    cache_root = Path(cache_dir) if cache_dir else Path(out_dir) / '_cache'
    cache_root.mkdir(parents=True, exist_ok=True)
    _setup_log(out)
    params = dict(dataset=dataset, layer=layer, state=state, counties=counties, years=list(years), months=months,
                  baseline=list(baseline), percentile=percentile, severe=severe, county_area_pct=county_area_pct,
                  pool_months=pool_months, smooth_months=smooth_months, min_valid_frac=min_valid_frac)
    (out / 'run_parameters.json').write_text(json.dumps(params, indent=2))
    log.info(f'RUN {tag}: {params}')

    # 1 AOI + data
    aoi = load_counties(state, counties, cache_root)
    map_crs = map_crs or utm_crs(float(aoi.to_crs(AREA_CRS).dissolve().centroid.to_crs(4326).x.iloc[0]))
    log.info(f'1/5 AOI: {len(aoi)} counties | map CRS {map_crs} | fetching {dataset} {y_all[0]}-{y_all[-1]}')
    ds = get_monthly(dataset, aoi, y_all, months, cache_root / f'{dataset}_{aoi_tag}', min_valid_frac, ee_project)
    da = smooth_in_season(ds[layer], int(smooth_months))
    times = pd.to_datetime(da.time.values).strftime('%Y-%m').values
    missing = sorted(set(f'{y}-{m:02d}' for y in y_all for m in months) - set(times))
    nan_share = float(np.isnan(da.values).mean() * 100)
    log.info(f'    {len(times)} months on a {ds.sizes["latitude"]} x {ds.sizes["longitude"]} grid | '
             f'{nan_share:.1f}% of pixel-months missing | months not available: {missing or "none"}')
    yrs_have = sorted(set(pd.to_datetime(da.time.values).year))
    if not set(range(baseline[0], baseline[1] + 1)) <= set(yrs_have):
        log.info(f'    WARNING: baseline {baseline} not fully covered by the data (years present: '
                 f'{yrs_have[0]}-{yrs_have[-1]})')

    # 2 percentiles + classes
    pct, n_max = percentiles(da, baseline, int(pool_months), months)
    cls = usdm_class(pct.values)
    log.info(f'2/5 percentiles vs {baseline[0]}-{baseline[1]} | baseline values per pixel by month {n_max} '
             f'| lowest percentile {float(np.nanmin(pct.values)):.1f}')

    # 3 county statistics (analysis years only)
    W = build_pieces(ds.latitude.values, ds.longitude.values, aoi)
    keep = np.isin(pd.to_datetime(da.time.values).year, y_an)
    county, state_tab = county_table(pct.values[keep], da.values[keep], W, times[keep],
                                     percentile, severe, county_area_pct)
    runs = longest_run(county)
    if set(county['GEOID']) != set(aoi['GEOID']):
        raise RuntimeError(f'join check failed: {len(set(aoi.GEOID) - set(county.GEOID))} counties have no pixels')
    low = county.groupby('NAME')['valid_area_frac'].min()
    low = low[low < 0.9]
    log.info(f'3/5 {len(W)} pixel-county pieces, area {W["area_km2"].sum():,.0f} km² '
             f'(counties {aoi.to_crs(AREA_CRS).area.sum() / 1e6:,.0f} km²) | '
             f'counties with < 90% valid area in some month: {list(low.index) or "none"}')

    # 4 outputs: tables + GeoPackage
    county.round(3).to_csv(out / 'tables' / 'county_monthly_drought.csv', index=False)
    state_tab.round(2).to_csv(out / 'tables' / 'aoi_monthly_drought_area.csv', index=False)
    runs.merge(aoi[['GEOID', 'NAME']], on='GEOID').to_csv(out / 'tables' / 'county_longest_run.csv', index=False)

    geo = aoi.to_crs(map_crs)
    geo['geometry'] = geo.simplify(100)                                  # 100 m: keeps files small
    cg = geo.merge(county, on=['GEOID', 'NAME'])
    cg['month_start'] = pd.to_datetime(cg['month'])
    cg['dataset'], cg['layer'] = dataset, layer
    cg = cg[['GEOID', 'NAME', 'dataset', 'layer', 'month', 'month_start', 'pct_area_drought', 'pct_area_severe',
             'mean_pct', 'mean_sm', 'valid_area_frac', 'county_drought', 'county_class',
             'pct_D0', 'pct_D1', 'pct_D2', 'pct_D3', 'pct_D4', 'geometry']]
    num = ['pct_area_drought', 'pct_area_severe', 'mean_pct', 'mean_sm', 'valid_area_frac',
           'pct_D0', 'pct_D1', 'pct_D2', 'pct_D3', 'pct_D4']
    cg[num] = cg[num].round(3)
    snap = map_month or times[keep][-1]
    if snap not in set(times):
        raise ValueError(f'map_month {snap} not in the data ({times[0]} to {times[-1]})')
    it = int(np.where(times == snap)[0][0])
    pix = W.to_crs(map_crs).copy()
    pix['pct'] = pct.values[it][W['iy'].values, W['ix'].values].round(1)
    pix['cls'] = cls[it][W['iy'].values, W['ix'].values]
    pix['class'] = pd.Series(pix['cls']).map({-9: 'no data', -1: 'none', 0: 'D0', 1: 'D1', 2: 'D2', 3: 'D3',
                                               4: 'D4'}).values
    pix['month'] = snap
    rg = geo.merge(runs, on='GEOID')
    gpkg = out / f'drought_{tag}.gpkg'
    if gpkg.exists():
        gpkg.unlink()
    cg.to_file(gpkg, layer='county_drought_monthly', driver='GPKG')
    pix[['GEOID', 'NAME', 'month', 'pct', 'cls', 'class', 'geometry']].to_file(gpkg, layer=f'pixel_class_{snap.replace("-", "_")}', driver='GPKG')
    rg.to_file(gpkg, layer='county_longest_run', driver='GPKG')
    log.info(f'4/5 wrote {gpkg.name} (3 layers) + 3 CSV tables')

    # 5 maps
    label = f"{spec['label']} {layer.replace('sm_', '').replace('rootzone', 'root zone')}"
    period = f'{y_an[0]}-{y_an[-1]} ' + ('Apr-Oct' if months == list(range(4, 11)) else f'months {months}')
    title = f'{label} drought ({baseline[0]}-{baseline[1]} baseline) - {map_crs}'
    map_png = out / 'maps' / f'drought_maps_{snap}.png'
    make_maps(pix, cg, rg, snap, percentile, period, title, map_png)
    ts_png = out / 'maps' / 'drought_area_timeseries.png'
    make_timeseries(state_tab, percentile, f'{label}: share of study area in drought', ts_png)
    log.info(f'5/5 maps saved | done in {time.time() - t0:.0f} s -> {out}')

    return {'folder': out, 'gpkg': gpkg, 'county_layer': 'county_drought_monthly', 'map_png': map_png,
            'timeseries_png': ts_png, 'county': county, 'aoi_series': state_tab, 'longest_run': runs,
            'aoi': aoi, 'pieces': W, 'pct': pct, 'data': ds, 'baseline': baseline,
            'map_crs': map_crs, 'tag': tag, 'params': params}


# ----------------------------------------------------------------------------- web layer
CLASS_LABELS = {'None': 'No drought (> 30th percentile)', 'D0': 'D0 Abnormally dry (21-30th percentile)',
                'D1': 'D1 Moderate drought (11-20th percentile)', 'D2': 'D2 Severe drought (6-10th percentile)',
                'D3': 'D3 Extreme drought (3-5th percentile)', 'D4': 'D4 Exceptional drought (0-2nd percentile)'}


def combine_for_web(results, simplify_m=300):
    """Merge several run() results (e.g. SMAP/ERA5-Land x root zone/surface) into one county layer with
    dataset / soil_layer / year / month fields, ready for dropdown filters in a web app."""
    parts = []
    for r in results:
        g = gpd.read_file(r['gpkg'], layer=r['county_layer'])
        g['geometry'] = g.simplify(simplify_m)
        d = pd.to_datetime(g['month_start'])
        g['soil_layer'] = g['layer'].map({'sm_rootzone': 'Root zone (0-100 cm)', 'sm_surface': 'Surface (0-5 cm)'})
        g['year'], g['month_num'] = d.dt.year.astype('int16'), d.dt.month.astype('int16')
        g['month_name'] = d.dt.strftime('%B')
        g['class_label'] = g['county_class'].map(CLASS_LABELS)
        g['baseline'] = '-'.join(map(str, r['params']['baseline']))
        parts.append(g.to_crs(4326))
    web = pd.concat(parts, ignore_index=True)
    cols = ['NAME', 'GEOID', 'dataset', 'soil_layer', 'year', 'month_num', 'month_name', 'month', 'month_start',
            'county_class', 'class_label', 'pct_D0', 'pct_D1', 'pct_D2', 'pct_D3', 'pct_D4', 'mean_pct', 'mean_sm',
            'baseline', 'geometry']
    return gpd.GeoDataFrame(web[cols], geometry='geometry', crs=4326)


# ----------------------------------------------------------------------------- ArcGIS Online
def publish(result, gis, title=None, folder=None, tags='drought,soil moisture,SMAP,ERA5-Land,USDM'):
    """Publish (or update in place) a county drought layer as a time-enabled hosted feature layer.
    result: a run() result, or a GeoDataFrame from combine_for_web().
    First run creates the layer; later runs replace its features, so web maps/apps that use it keep working."""
    from arcgis.features import GeoAccessor, FeatureLayerCollection  # noqa: F401  (registers .spatial)
    if isinstance(result, gpd.GeoDataFrame):
        g = result.to_crs(4326)
        title = title or 'Iowa soil moisture drought (SEES 3050)'
        snippet = 'County drought from SMAP L4 and ERA5-Land soil moisture, USDM-style percentile classes (SEES 3050)'
        desc = f'{len(g)} county-months; datasets {sorted(g.dataset.unique())}'
    else:
        g = gpd.read_file(result['gpkg'], layer=result['county_layer']).to_crs(4326)
        title = title or f"Soil moisture drought - {result['tag']}"
        snippet = (f"County drought from {result['params']['dataset']} {result['params']['layer']}, "
                   f"percentile vs baseline {result['params']['baseline']}, SEES 3050 tool")
        desc = json.dumps(result['params'])
    g['month_start'] = pd.to_datetime(g['month_start'])
    sdf = GeoAccessor.from_geodataframe(g, column_name='SHAPE')
    me = gis.users.me.username
    found = [i for i in gis.content.search(f'title:"{title}" AND owner:{me}', item_type='Feature Layer')
             if i.title == title]
    if found:
        item = found[0]
        lyr = item.layers[0]
        lyr.manager.truncate()
        fs = sdf.spatial.to_featureset()
        feats = fs.features
        for i in range(0, len(feats), 1000):
            res = lyr.edit_features(adds=feats[i:i + 1000])
            bad = [r for r in res['addResults'] if not r.get('success')]
            if bad:
                raise RuntimeError(f'append failed: {bad[:2]}')
        print(f'updated {len(feats)} features in existing layer')
    else:
        item = sdf.spatial.to_featurelayer(title=title, gis=gis, tags=tags, folder=folder)
        lyr = item.layers[0]
        print(f'published new layer with {len(sdf)} features')
    fields = {f['name'].lower(): f['name'] for f in lyr.properties.fields}
    tfield = fields.get('month_start')
    try:
        lyr.manager.update_definition({'timeInfo': {'startTimeField': tfield, 'endTimeField': None,
                                                    'trackIdField': fields.get('geoid'), 'timeInterval': 1,
                                                    'timeIntervalUnits': 'esriTimeUnitsMonths'}})
        print('time enabled on', tfield)
    except Exception as ex:
        print('could not time-enable automatically (enable it in the item settings):', str(ex)[:150])
    item.update(item_properties={'snippet': snippet, 'description': desc})
    return item
