"""
SEES 3050 final project Steps (all settings come from the config file):
  1. drought runs     SMAP and ERA5-Land, root zone and surface: monthly data -> percentiles ->
                      USDM-style classes -> county statistics -> GeoPackage, CSV tables, maps
  2. data check       SMAP inventory (valid cells, value range, valid 3-hourly counts, missing months)
                      and a snapshot map of one monthly field with county boundaries
  3. baseline check   ERA5-Land: short (SMAP-length) vs long baseline
  4. USDM validation  agreement and lead/lag against the US Drought Monitor
  5. class figures    share of the study area in each drought class over time
  6. viewer tables    county tables for the Earth Engine viewer (gee_app/)
  7. summary.json     key numbers used in the report

Author: Quazi Umme Rukiya (qrukiya), University of Iowa - SEES 3050 Geospatial Programming, Fall 2026.
"""
import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'src'))
import drought_tool as dt      # noqa: E402
import validation as va        # noqa: E402
import gee_export as ge        # noqa: E402

REQUIRED = ['earth_engine_project', 'study_area', 'folders', 'months', 'drought', 'runs', 'data_check',
            'baseline_check', 'usdm']


def load_config(path):
    """Read the settings file and stop with a clear message if something is missing."""
    path = Path(path)
    if not path.is_absolute():
        path = HERE / path
    if not path.exists():
        raise FileNotFoundError(f'config file not found: {path}')
    cfg = json.loads(path.read_text())
    missing = [k for k in REQUIRED if k not in cfg]
    if missing:
        raise KeyError(f'config file {path.name} is missing: {missing}')
    if not any(r['dataset'] == 'SMAP' for r in cfg['runs']):
        raise ValueError('config runs must include at least one SMAP run')
    return cfg


def main(config='config.json'):
    t0 = time.time()
    cfg = load_config(config)
    out = HERE / cfg['folders']['outputs']
    cache = HERE / cfg['folders']['cache']
    for sub in ('tables', 'figures'):
        (out / sub).mkdir(parents=True, exist_ok=True)
    area, D = cfg['study_area'], cfg['drought']

    # 1 drought runs
    results = []
    for i, r in enumerate(cfg['runs'], 1):
        print(f"\n=== run {i}/{len(cfg['runs'])}: {r['dataset']} {r['layer']} {r['years'][0]}-{r['years'][1]} ===")
        results.append(dt.run(out, dataset=r['dataset'], layer=r['layer'], state=area['state'],
                              counties=area['counties'], years=tuple(r['years']), months=cfg['months'],
                              baseline=tuple(r['baseline']), map_month=r.get('map_month'), cache_dir=cache,
                              ee_project=cfg['earth_engine_project'], **D))
    smap = next(x for x in results if x['params']['dataset'] == 'SMAP' and x['params']['layer'] == 'sm_rootzone')

    # 2 data check
    print('\n=== data check (SMAP) ===')
    inv, missing = va.data_inventory(smap, out / 'tables' / 'smap_data_inventory.csv')
    snap = cfg['data_check']['snapshot_month']
    va.snapshot_map(smap, snap, out / 'figures' / f'smap_snapshot_{snap}.png')
    n_cols = [c for c in inv.columns if c.startswith('n_')]
    print(f"{len(inv)} months | cells in study area {inv['cells_in_aoi'].iloc[0]} | valid root-zone cells "
          f"{inv['sm_rootzone_valid_cells'].min()}-{inv['sm_rootzone_valid_cells'].max()} | root zone "
          f"{inv['sm_rootzone_min'].min():.3f}-{inv['sm_rootzone_max'].max():.3f} m3/m3 | missing months: "
          f"{missing or 'none'}" + (f" | min valid 3-hourly count {int(inv[n_cols].min().min())}" if n_cols else ''))

    # 3 baseline-length check
    bc = None
    era = [x for x in results if x['params']['dataset'] == 'ERA5-Land' and x['params']['layer'] == 'sm_rootzone']
    if era:
        print('\n=== baseline check (ERA5-Land) ===')
        b = cfg['baseline_check']
        bc = va.baseline_check(era[0], tuple(b['short']), tuple(b['long']), tuple(b['compare_years']),
                               D['percentile'], out)
        print(bc.to_string(index=False))

    # 4 USDM validation
    print('\n=== USDM validation ===')
    u = cfg['usdm']
    raw = va.fetch_usdm(area['state'], tuple(u['years']), cache / 'usdm')
    usdm, n_bad = va.usdm_monthly(raw)
    print(f"USDM: {usdm['GEOID'].nunique()} counties, {len(usdm)} county-months, {n_bad} unusable weekly rows")
    periods = {k: [tuple(p) for p in v] for k, v in u['periods'].items()}
    met, best = va.usdm_validation(results, usdm, periods, D['county_area_pct'], tuple(u['lags']), out)
    print(met.to_string(index=False))
    print('best lag (months, positive = soil moisture leads USDM):')
    print(best.to_string(index=False))

    # 5 drought classes over time
    for r in results:
        if r['params']['layer'] == 'sm_rootzone':
            va.class_area_figure(r, out / 'figures' / f"class_area_{r['tag']}.png",
                                 out / 'tables' / f"class_area_{r['tag']}.csv")

    # 6 tables for the Earth Engine viewer
    gee = ge.export_gee_tables(results, out)
    print('\nviewer tables:', ', '.join(p.name for p in gee.values()))

    # 7 summary of key numbers
    summary = {'runs': [{'tag': r['tag'], 'months': len(r['aoi_series']),
                         'lowest_percentile': round(float(r['pct'].min()), 2)} for r in results],
               'smap_inventory': {'months': len(inv), 'missing_months': missing,
                                  'valid_rootzone_cells_min': int(inv['sm_rootzone_valid_cells'].min())},
               'baseline_check': bc.to_dict('records') if bc is not None else None,
               'usdm': met.to_dict('records'), 'usdm_best_lag': best.to_dict('records'),
               'runtime_s': round(time.time() - t0)}
    (out / 'summary.json').write_text(json.dumps(summary, indent=2, default=str))
    print(f"\nDone in {summary['runtime_s']} s. Outputs: {out}")
    return results


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='SEES 3050 soil-moisture drought workflow')
    ap.add_argument('--config', default='config.json', help='settings file (default: config.json)')
    main(ap.parse_args().config)
