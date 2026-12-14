"""
SEES 3050 final project - test of the county drought areas against ArcGIS Pro tools
==================================================================================
Run with ArcGIS Pro's Python (the sees3050-py3 environment):
    python tests/test_vs_arcgis.py

For each test month in config.json, the share of every county in drought (pixel percentile <= threshold)
is computed again with ArcGIS Pro tools, independently of the Python area weighting in drought_tool.py:
    Project (EPSG:5070) -> Repair Geometry -> Pairwise Dissolve -> Pairwise Intersect -> Calculate Geometry
and compared with the tool's pct_area_drought. Pass: every county within 0.5 percentage points.

Author: Quazi Umme Rukiya (qrukiya), University of Iowa - SEES 3050 Geospatial Programming, Fall 2026.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import geopandas as gpd
from shapely.geometry import box

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
sys.path.insert(0, str(ROOT))
import drought_tool as dt                 # noqa: E402
from run_pipeline import load_config      # noqa: E402

TOLERANCE_PP = 0.5


def pro_county_drought(cells, counties, work_gdb, scratch_gpkg):
    """County % area in drought from ArcGIS Pro tools (areas in EPSG:5070)."""
    import arcpy
    arcpy.env.overwriteOutput = True
    sr = arcpy.SpatialReference(5070)
    cells.to_file(scratch_gpkg, layer='cells', driver='GPKG')
    counties.to_file(scratch_gpkg, layer='counties', driver='GPKG')
    arcpy.management.Project(f'{scratch_gpkg}\\main.counties', f'{work_gdb}\\t_counties', sr)
    arcpy.management.Project(f'{scratch_gpkg}\\main.cells', f'{work_gdb}\\t_cells', sr)
    for fc in ('t_counties', 't_cells'):
        arcpy.management.RepairGeometry(f'{work_gdb}\\{fc}')
    arcpy.analysis.PairwiseDissolve(f'{work_gdb}\\t_cells', f'{work_gdb}\\t_cells_diss', 'drought')
    inter = f'{work_gdb}\\t_intersect'
    arcpy.analysis.PairwiseIntersect([f'{work_gdb}\\t_counties', f'{work_gdb}\\t_cells_diss'], inter)
    arcpy.management.CalculateGeometryAttributes(inter, [['AREA_KM2', 'AREA']], area_unit='SQUARE_KILOMETERS')
    fields = [f.name for f in arcpy.ListFields(inter)]
    for need in ('GEOID', 'drought', 'AREA_KM2'):
        if need not in fields:
            raise KeyError(f'field {need} missing after intersect (fields: {fields})')
    t = pd.DataFrame(arcpy.da.TableToNumPyArray(inter, ['GEOID', 'drought', 'AREA_KM2']))
    pv = t.pivot_table(index='GEOID', columns='drought', values='AREA_KM2', aggfunc='sum').fillna(0)
    return 100 * (pv[1] if 1 in pv.columns else 0) / pv.sum(axis=1)


def main(config='config.json'):
    try:
        import arcpy
    except ImportError:
        sys.exit('This test needs ArcPy: run it with the ArcGIS Pro Python environment.')
    cfg = load_config(config)
    out = ROOT / cfg['folders']['outputs']
    run_cfg = next(r for r in cfg['runs'] if r['dataset'] == 'SMAP' and r['layer'] == 'sm_rootzone')
    D, area = cfg['drought'], cfg['study_area']
    R = dt.run(out, dataset='SMAP', layer='sm_rootzone', state=area['state'], counties=area['counties'],
               years=tuple(run_cfg['years']), months=cfg['months'], baseline=tuple(run_cfg['baseline']),
               cache_dir=ROOT / cfg['folders']['cache'], ee_project=cfg['earth_engine_project'], **D)

    test_dir = out / 'arcgis_test'
    test_dir.mkdir(parents=True, exist_ok=True)
    gdb = test_dir / 'test.gdb'
    if not arcpy.Exists(str(gdb)):
        arcpy.management.CreateFileGDB(str(test_dir), 'test.gdb')

    ds, pct, aoi = R['data'], R['pct'], R['aoi']
    lat, lon = ds.latitude.values, ds.longitude.values
    hy, hx = abs(np.diff(lat).mean()) / 2, abs(np.diff(lon).mean()) / 2
    times = list(pd.to_datetime(ds.time.values).strftime('%Y-%m'))
    summary, detail = [], []
    for mo in cfg['arcgis_test']['months']:
        if mo not in times:
            raise ValueError(f'test month {mo} is not in the data ({times[0]} to {times[-1]})')
        p = pct.values[times.index(mo)]
        rows = [(box(lon[j] - hx, lat[i] - hy, lon[j] + hx, lat[i] + hy).segmentize(0.01),
                 int(p[i, j] <= D['percentile']))
                for i in range(len(lat)) for j in range(len(lon)) if np.isfinite(p[i, j])]
        cells = gpd.GeoDataFrame({'drought': np.array([r[1] for r in rows], dtype='int32')},
                                 geometry=[r[0] for r in rows], crs=4326)
        pro = pro_county_drought(cells, aoi, str(gdb), test_dir / 'scratch.gpkg')
        tool = R['county'].query('month == @mo').set_index('GEOID')['pct_area_drought']
        cmp = pd.DataFrame({'month': mo, 'NAME': aoi.set_index('GEOID')['NAME'],
                            'tool_pct': tool, 'arcgis_pct': pro})
        if cmp[['tool_pct', 'arcgis_pct']].isna().any().any():
            raise RuntimeError(f'{mo}: county join failed for {cmp[cmp.isna().any(axis=1)].index.tolist()}')
        cmp['diff_pp'] = cmp['tool_pct'] - cmp['arcgis_pct']
        detail.append(cmp)
        summary.append({'month': mo, 'counties': len(cmp), 'mean_tool_pct': cmp['tool_pct'].mean(),
                        'mean_arcgis_pct': cmp['arcgis_pct'].mean(),
                        'mean_abs_diff_pp': cmp['diff_pp'].abs().mean(),
                        'max_abs_diff_pp': cmp['diff_pp'].abs().max()})
        print(f'{mo}: max |difference| {cmp.diff_pp.abs().max():.4f} pp')

    S = pd.DataFrame(summary).round(4)
    S.to_csv(out / 'tables' / 'test_vs_arcgis_summary.csv', index=False)
    pd.concat(detail).round(4).to_csv(out / 'tables' / 'test_vs_arcgis_counties.csv')
    print(S.to_string(index=False))
    ok = bool(S['max_abs_diff_pp'].max() < TOLERANCE_PP)
    print('PASS' if ok else f'FAIL: a county differs by more than {TOLERANCE_PP} percentage points')
    return ok


if __name__ == '__main__':
    sys.exit(0 if main() else 1)
