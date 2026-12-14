"""
SEES 3050 - checks and validation for the soil-moisture drought tool
====================================================================
  data_inventory()   valid pixels, value range, valid 3-hourly counts and missing months (SMAP data check)
  snapshot_map()     one monthly SMAP field over the study area with county boundaries
  baseline_check()   ERA5-Land: same months ranked against a short and a long baseline
  fetch_usdm()       US Drought Monitor weekly county statistics (cached per year)
  usdm_monthly()     weekly -> monthly county means of % area in D1+ and D2+
  usdm_validation()  Spearman, Cohen's kappa, POD, FAR, CSI, bias, and lead/lag vs USDM
  class_area_figure() share of the study area in each drought class (D0-D4) per month

Author: Quazi Umme Rukiya (qrukiya), University of Iowa - SEES 3050 Geospatial Programming, Fall 2026.
"""
import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import geopandas as gpd
import shapely

import drought_tool as dt

USDM_API = 'https://usdmdataservices.unl.edu/api/CountyStatistics/GetDroughtSeverityStatisticsByAreaPercent'


def _plt():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


def _aoi_mask(ds, aoi):
    """True for grid cells whose centre lies inside the study area."""
    geom = aoi.union_all() if hasattr(aoi, 'union_all') else aoi.unary_union
    lon2d, lat2d = np.meshgrid(ds.longitude.values, ds.latitude.values)
    return shapely.contains_xy(geom, lon2d, lat2d)


# ----------------------------------------------------------------------------- data checks
def data_inventory(result, out_csv):
    """Per-month data check inside the study area: valid cells, value range, minimum valid 3-hourly count."""
    ds, aoi = result['data'], result['aoi']
    inside = _aoi_mask(ds, aoi)
    rows = []
    for i, t in enumerate(pd.to_datetime(ds.time.values)):
        r = {'month': t.strftime('%Y-%m'), 'cells_in_aoi': int(inside.sum())}
        for b in dt.LAYERS:
            v = ds[b].values[i][inside]
            r[f'{b}_valid_cells'] = int(np.isfinite(v).sum())
            r[f'{b}_min'] = float(np.nanmin(v)) if np.isfinite(v).any() else np.nan
            r[f'{b}_mean'] = float(np.nanmean(v)) if np.isfinite(v).any() else np.nan
            r[f'{b}_max'] = float(np.nanmax(v)) if np.isfinite(v).any() else np.nan
            if f'n_{b}' in ds:
                r[f'n_{b}_min'] = int(np.nanmin(ds[f'n_{b}'].values[i][inside]))
        rows.append(r)
    inv = pd.DataFrame(rows).round(4)
    inv.to_csv(out_csv, index=False)
    p = result['params']
    expected = [f'{y}-{m:02d}' for y in range(p['baseline'][0], p['years'][1] + 1) for m in p['months']]
    missing = sorted(set(expected) - set(inv['month']))
    return inv, missing


def snapshot_map(result, month, out_png):
    """One monthly field (surface and root zone) over the study area with county boundaries (UTM)."""
    plt = _plt()
    ds, aoi = result['data'], result['aoi']
    W = result['pieces']
    it = list(pd.to_datetime(ds.time.values).strftime('%Y-%m')).index(month)
    pm = W.to_crs(result['map_crs']).copy()
    cm = aoi.to_crs(result['map_crs'])
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.6), dpi=150, constrained_layout=True)
    for ax, b in zip(axes, dt.LAYERS):
        pm['v'] = ds[b].values[it][W['iy'].values, W['ix'].values]
        pm.plot(column='v', ax=ax, cmap='YlGnBu', vmin=0.10, vmax=0.45, linewidth=0,
                missing_kwds={'color': '#bdbdbd'})
        dt._furniture(ax, cm)
        ax.set_title(f"SMAP L4 {b.replace('sm_', '').replace('rootzone', 'root zone')} - {month} mean", fontsize=10)
    sm = plt.cm.ScalarMappable(cmap='YlGnBu', norm=plt.Normalize(0.10, 0.45))
    fig.colorbar(sm, ax=axes, label='Soil moisture (m³/m³)', shrink=0.85)
    fig.suptitle(f"Monthly SMAP L4 soil moisture, {result['map_crs']}", fontsize=11)
    fig.savefig(out_png, dpi=200, bbox_inches='tight')
    plt.close(fig)


# ----------------------------------------------------------------------------- baseline-length check
def _kappa(a, b):
    po = (a == b).mean()
    pe = a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean())
    return (po - pe) / (1 - pe) if pe < 1 else np.nan


def baseline_check(result, short, long, compare_years, threshold, out_dir):
    """Rank the same months against a short and a long baseline (ERA5-Land) and compare drought flags."""
    plt = _plt()
    ds, W = result['data'], result['pieces']
    months = result['params']['months']
    pool, smooth = result['params']['pool_months'], result['params']['smooth_months']
    yrs = pd.to_datetime(ds.time.values).year
    keep = (yrs >= compare_years[0]) & (yrs <= compare_years[1])
    times = pd.to_datetime(ds.time.values[keep]).strftime('%Y-%m').values
    iy, ix = W['iy'].values, W['ix'].values
    cells = np.unique(np.c_[iy, ix], axis=0)                     # pixels touching the study area
    metrics, series = [], {'month': times}
    for b in dt.LAYERS:
        da = dt.smooth_in_season(ds[b], int(smooth))
        pS = dt.percentiles(da, short, pool, months)[0].values[keep]
        pL = dt.percentiles(da, long, pool, months)[0].values[keep]
        _, sS = dt.county_table(pS, da.values[keep], W, times, threshold, threshold / 2, 25)
        _, sL = dt.county_table(pL, da.values[keep], W, times, threshold, threshold / 2, 25)
        fS = pS[:, cells[:, 0], cells[:, 1]]
        fL = pL[:, cells[:, 0], cells[:, 1]]
        ok = np.isfinite(fS) & np.isfinite(fL)
        a, r = (fS <= threshold)[ok], (fL <= threshold)[ok]
        aS, aL = sS['pct_area_drought'].values, sL['pct_area_drought'].values
        series[f'{b}_short'], series[f'{b}_long'] = aS.round(2), aL.round(2)
        metrics.append({'layer': b, 'pearson_r_area': np.corrcoef(aS, aL)[0, 1],
                        'spearman_rho_area': pd.Series(aS).corr(pd.Series(aL), method='spearman'),
                        'pixel_agreement': (a == r).mean(), 'cohen_kappa': _kappa(a, r),
                        'POD_short_vs_long': (a & r).sum() / max(r.sum(), 1),
                        'FAR_short_vs_long': (a & ~r).sum() / max(a.sum(), 1),
                        'mean_area_short_pct': aS.mean(), 'mean_area_long_pct': aL.mean()})
    met = pd.DataFrame(metrics).round(3)
    ts = pd.DataFrame(series)
    met.to_csv(Path(out_dir) / 'tables' / 'baseline_check_metrics.csv', index=False)
    ts.to_csv(Path(out_dir) / 'tables' / 'baseline_check_monthly.csv', index=False)

    d = ts.assign(date=pd.to_datetime(ts['month']))
    full = pd.date_range(d['date'].min(), d['date'].max(), freq='MS')
    fig, axes = plt.subplots(2, 1, figsize=(12, 6), dpi=150, sharex=True, constrained_layout=True)
    for ax, b in zip(axes, dt.LAYERS):
        for col, lab, c in [(f'{b}_short', f'{short[0]}-{short[1]} baseline', '#0072B2'),
                            (f'{b}_long', f'{long[0]}-{long[1]} baseline', '#D55E00')]:
            s = d.set_index('date')[col].reindex(full)
            ax.plot(s.index, s.values, lw=1.2, marker='o', ms=2, color=c, label=lab)
        m_ = met.set_index('layer').loc[b]
        ax.set_title(f"ERA5-Land {b.replace('sm_', '').replace('rootzone', 'root zone')}: "
                     f"kappa {m_['cohen_kappa']:.2f}, r {m_['pearson_r_area']:.2f}", fontsize=10)
        ax.set_ylabel(f'% of area ≤ {threshold}th pct'); ax.set_ylim(0, 100); ax.grid(alpha=0.3)
    axes[0].legend(frameon=False, fontsize=8)
    fig.savefig(Path(out_dir) / 'figures' / 'baseline_check_timeseries.png', dpi=200, bbox_inches='tight')
    plt.close(fig)
    return met


# ----------------------------------------------------------------------------- USDM
def fetch_usdm(state, years, cache_dir, log=print):
    """Weekly USDM county statistics (% area, cumulative categories D0+..D4), one cached file per year."""
    import requests
    cache = Path(cache_dir)
    cache.mkdir(parents=True, exist_ok=True)
    files = []
    for y in range(years[0], years[1] + 1):
        f = cache / f'usdm_{state}_{y}.csv.gz'
        if not f.exists():
            for attempt in range(3):
                try:
                    r = requests.get(USDM_API, params={'aoi': state, 'startdate': f'1/1/{y}',
                                                       'enddate': f'12/31/{y}', 'statisticsType': 1}, timeout=120)
                    r.raise_for_status()
                    df = pd.read_csv(io.StringIO(r.text))
                    if df.empty:
                        raise ValueError('empty response')
                    df.to_csv(f, index=False, compression='gzip')
                    log(f'  fetched USDM {y}: {len(df)} county-weeks')
                    break
                except Exception as ex:
                    log(f'  USDM {y} attempt {attempt + 1} failed: {str(ex)[:120]}')
                    time.sleep(10)
            else:
                raise RuntimeError(f'USDM {y} could not be downloaded; rerun later')
        files.append(f)
    return pd.concat([pd.read_csv(f) for f in files], ignore_index=True)


def usdm_monthly(raw):
    """Weekly -> monthly county means of % area in D1+ and D2+ (checks the expected columns)."""
    cols = {c.lower(): c for c in raw.columns}

    def col(*names):
        for n in names:
            if n.lower() in cols:
                return cols[n.lower()]
        raise KeyError(f'USDM data: none of {names} in columns {list(raw.columns)}')

    wk = pd.DataFrame({
        'GEOID': raw[col('FIPS')].astype(str).str.zfill(5),
        'date': pd.to_datetime(raw[col('MapDate', 'ValidStart')].astype(str).str[:10], errors='coerce',
                               format='mixed'),
        'usdm_d1': pd.to_numeric(raw[col('D1')], errors='coerce'),
        'usdm_d2': pd.to_numeric(raw[col('D2')], errors='coerce')})
    n_bad = int(wk['date'].isna().sum() + wk['usdm_d1'].isna().sum())
    wk = wk.dropna().drop_duplicates(['GEOID', 'date'])
    if wk['usdm_d1'].max() <= 1.0:                                  # fractions -> percent
        wk[['usdm_d1', 'usdm_d2']] *= 100
    wk['date'] = wk['date'].dt.to_period('M').dt.to_timestamp()
    m = wk.groupby(['GEOID', 'date'], as_index=False)[['usdm_d1', 'usdm_d2']].mean()
    return m, n_bad


def _scores(x, y, thr):
    a, b = x >= thr, y >= thr
    hits, miss, fa = (a & b).sum(), (~a & b).sum(), (a & ~b).sum()
    return {'n': len(x), 'spearman': pd.Series(x).corr(pd.Series(y), method='spearman'),
            'kappa': _kappa(a, b), 'POD': hits / max(hits + miss, 1), 'FAR': fa / max(hits + fa, 1),
            'CSI': hits / max(hits + miss + fa, 1), 'bias_pp': float(np.mean(x - y))}


def _join(p, usdm, lag=0):
    """Product month m vs USDM month m + lag (lag > 0: soil moisture leads USDM)."""
    u = usdm.copy()
    u['date'] = u['date'] - pd.DateOffset(months=lag)
    return p.merge(u, on=['GEOID', 'date'])


def usdm_validation(results, usdm, periods, county_area_pct, lags, out_dir):
    """Agreement of every product run with USDM (D1+ vs <= percentile, D2+ vs <= severe) and lead/lag."""
    plt = _plt()
    prod = []
    for r in results:
        t = r['county'].copy()
        t['date'] = pd.to_datetime(t['month'])
        t['product'], t['layer'] = r['params']['dataset'], r['params']['layer']
        prod.append(t)
    prod = pd.concat(prod, ignore_index=True)
    rows, lag_rows = [], []
    for (pname, layer), p in prod.groupby(['product', 'layer']):
        for y0, y1 in periods.get(pname, []):
            pp = p[p['date'].dt.year.between(y0, y1)]
            m = _join(pp, usdm)
            if m.empty:
                raise RuntimeError(f'no overlap between {pname} and USDM for {y0}-{y1}')
            for lev, xc, yc in [('D1+', 'pct_area_drought', 'usdm_d1'), ('D2+', 'pct_area_severe', 'usdm_d2')]:
                rows.append({'product': pname, 'layer': layer, 'period': f'{y0}-{y1}', 'level': lev,
                             **_scores(m[xc].values, m[yc].values, county_area_pct)})
            for lag in range(lags[0], lags[1] + 1):
                ml = _join(pp, usdm, lag)
                lag_rows.append({'product': pname, 'layer': layer, 'period': f'{y0}-{y1}', 'lag_months': lag,
                                 'spearman': ml['pct_area_drought'].corr(ml['usdm_d1'], method='spearman')})
    met = pd.DataFrame(rows).round(3)
    lag = pd.DataFrame(lag_rows).round(3)
    best = lag.loc[lag.groupby(['product', 'layer', 'period'])['spearman'].idxmax()]
    tables, figs = Path(out_dir) / 'tables', Path(out_dir) / 'figures'
    met.to_csv(tables / 'usdm_validation_metrics.csv', index=False)
    lag.to_csv(tables / 'usdm_lag_correlation.csv', index=False)
    best.to_csv(tables / 'usdm_best_lag.csv', index=False)

    # statewide series (county areas in the equal-area CRS)
    aoi = results[0]['aoi']
    area = aoi.set_index('GEOID').to_crs(dt.AREA_CRS).area / 1e6
    u = usdm.assign(w=usdm['GEOID'].map(area))
    us = (u.assign(wx=u['w'] * u['usdm_d1']).groupby('date')[['wx', 'w']].sum().pipe(lambda g: g['wx'] / g['w']))
    full = pd.date_range(us.index.min(), us.index.max(), freq='MS')
    fig, ax = plt.subplots(figsize=(13, 3.8), dpi=150)
    ax.fill_between(full, us.reindex(full).values, color='#cccccc', step='mid', label='USDM D1+ (all months)')
    for r, c in zip([x for x in results if x['params']['layer'] == 'sm_rootzone'], ['#0072B2', '#D55E00']):
        s = r['aoi_series'].assign(date=pd.to_datetime(r['aoi_series']['month'])).set_index('date')
        s = s['pct_area_drought'].reindex(full)
        s = s[s.index >= us.index.min()]
        ax.plot(s.index, s.values, lw=1.1, marker='o', ms=2, color=c,
                label=f"{r['params']['dataset']} root zone ≤ {r['params']['percentile']}th pct")
    ax.set_ylabel('% of study area'); ax.set_ylim(0, 100); ax.grid(alpha=0.3)
    ax.legend(frameon=False, ncol=3, loc='upper left', fontsize=8)
    ax.set_title('Drought extent: USDM D1+ vs soil-moisture products (April-October)')
    fig.savefig(figs / 'usdm_vs_products_statewide.png', dpi=200, bbox_inches='tight')
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.5, 3.6), dpi=150)
    for (pname, layer, per), g in lag.groupby(['product', 'layer', 'period']):
        ax.plot(g['lag_months'], g['spearman'], marker='o', ms=3, ls='-' if layer == 'sm_rootzone' else '--',
                label=f"{pname} {layer.replace('sm_', '')} {per}")
    ax.axvline(0, color='black', lw=0.6)
    ax.set_xlabel('lag (months), positive = soil moisture leads USDM')
    ax.set_ylabel('Spearman ρ (county-months)')
    ax.legend(frameon=False, fontsize=6.5); ax.grid(alpha=0.3)
    fig.savefig(figs / 'usdm_lag_correlation.png', dpi=200, bbox_inches='tight')
    plt.close(fig)

    cm = aoi.to_crs(results[0]['map_crs'])
    roots = [x for x in results if x['params']['layer'] == 'sm_rootzone']
    fig, axes = plt.subplots(1, len(roots), figsize=(6.5 * len(roots), 4.6), dpi=150, constrained_layout=True)
    for ax, r in zip(np.atleast_1d(axes), roots):
        pname = r['params']['dataset']
        y0, y1 = periods[pname][0]
        p = prod[(prod['product'] == pname) & (prod['layer'] == 'sm_rootzone') & prod['date'].dt.year.between(y0, y1)]
        m = _join(p, usdm)
        rc = m.groupby('GEOID')[['pct_area_drought', 'usdm_d1']].apply(
            lambda g: g['pct_area_drought'].corr(g['usdm_d1'], method='spearman')).rename('rho')
        cm.merge(rc, on='GEOID').plot(column='rho', ax=ax, cmap='RdYlGn', vmin=-1, vmax=1, legend=True,
                                      legend_kwds={'label': 'Spearman ρ vs USDM D1+', 'shrink': 0.7})
        dt._furniture(ax, cm)
        ax.set_title(f'{pname} root zone, {y0}-{y1}: median ρ {rc.median():.2f}', fontsize=10)
    fig.suptitle(f"County agreement with USDM - {results[0]['map_crs']}", fontsize=11)
    fig.savefig(figs / 'usdm_county_spearman.png', dpi=200, bbox_inches='tight')
    plt.close(fig)
    return met, best


# ----------------------------------------------------------------------------- all drought classes
def class_area_figure(result, out_png, out_csv):
    """Share of the study area in each drought class (D0-D4, exclusive) per month, stacked bars."""
    plt = _plt()
    c = result['county'].copy()
    va = (result['pieces'].groupby('GEOID')['area_km2'].sum()).rename('area')
    c = c.merge(va, on='GEOID')
    c['valid'] = c['area'] * c['valid_area_frac']
    cum = {f'D{i}': (c[f'pct_D{i}'] * c['valid']).groupby(c['month']).sum() / c['valid'].groupby(c['month']).sum()
           for i in range(5)}
    cum = pd.DataFrame(cum)
    excl = cum.copy()                                               # exclusive classes from cumulative ones
    for i in range(4):
        excl[f'D{i}'] = cum[f'D{i}'] - cum[f'D{i + 1}']
    excl.round(3).to_csv(out_csv)
    colors = dt.USDM_COLORS[2:]
    labels = dt.USDM_LABELS[2:]
    fig, ax = plt.subplots(figsize=(13, 3.6), dpi=150)
    x = np.arange(len(excl))
    bottom = np.zeros(len(excl))
    for k, col, lab in zip(excl.columns, colors, labels):
        ax.bar(x, excl[k].values, bottom=bottom, color=col, width=0.9, label=lab, edgecolor='none')
        bottom += excl[k].values
    ticks = [i for i, m in enumerate(excl.index) if m.endswith('-04')]
    ax.set_xticks(ticks, [excl.index[i][:4] for i in ticks])
    ax.set_ylabel('% of study area'); ax.set_ylim(0, 100); ax.grid(alpha=0.3, axis='y')
    ax.legend(frameon=False, fontsize=7, loc='upper left', bbox_to_anchor=(1.0, 1.0))
    p = result['params']
    ax.set_title(f"{dt.DATASETS[p['dataset']]['label']} {p['layer'].replace('sm_', '').replace('rootzone', 'root zone')}: "
                 f"area in each drought class (baseline {p['baseline'][0]}-{p['baseline'][1]}, April-October)",
                 fontsize=10)
    fig.savefig(out_png, dpi=200, bbox_inches='tight')
    plt.close(fig)
    return excl
