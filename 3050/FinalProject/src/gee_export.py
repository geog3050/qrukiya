"""
SEES 3050 - tables for the Google Earth Engine drought viewer (gee_app/drought_viewer.js)
=======================================================================================
export_gee_tables() writes one CSV per dataset with one row per county:
  GEOID, NAME, geometry (county outline as WKT, simplified) and, for every layer and month,
  c_<DL>_<YYYYMM>  county drought class code (-1 none, 0-4 = D0-D4)
  p_<DL>_<YYYYMM>  % of county area at or below the drought percentile (rounded)
where <DL> = dataset letter + layer letter: SR SMAP root zone, SS SMAP surface, ER/ES ERA5-Land.
The CSVs are uploaded once as Earth Engine table assets (see gee_app/README.md).

Author: Quazi Umme Rukiya (qrukiya), University of Iowa - SEES 3050 Geospatial Programming, Fall 2026.
"""
from pathlib import Path

import pandas as pd
import shapely.wkt

import drought_tool as dt

CODES = {('SMAP', 'sm_rootzone'): 'SR', ('SMAP', 'sm_surface'): 'SS',
         ('ERA5-Land', 'sm_rootzone'): 'ER', ('ERA5-Land', 'sm_surface'): 'ES'}
CLASS_CODE = {'None': -1, 'D0': 0, 'D1': 1, 'D2': 2, 'D3': 3, 'D4': 4}


def export_gee_tables(results, out_dir, simplify_m=300):
    """Write gee/iowa_drought_<dataset>.csv for the viewer; returns {dataset: path}."""
    out = Path(out_dir) / 'gee'
    out.mkdir(parents=True, exist_ok=True)
    aoi = results[0]['aoi'][['GEOID', 'NAME', 'geometry']].copy()
    shapes = aoi.to_crs(dt.AREA_CRS).simplify(simplify_m).to_crs(4326)
    base = pd.DataFrame({'GEOID': aoi['GEOID'].values, 'NAME': aoi['NAME'].values,
                         'geometry': [shapely.wkt.dumps(g, rounding_precision=5) for g in shapes]})
    paths = {}
    for ds in sorted({r['params']['dataset'] for r in results}):
        cols = []
        for r in [x for x in results if x['params']['dataset'] == ds]:
            code = CODES[(ds, r['params']['layer'])]
            c = r['county'].copy()
            key = c['month'].str.replace('-', '')
            c['cls'] = c['county_class'].map(CLASS_CODE)
            if c['cls'].isna().any():
                raise ValueError(f'unexpected county_class values in {r["tag"]}')
            cls = c.assign(k='c_' + code + '_' + key).pivot(index='GEOID', columns='k', values='cls')
            pct = c.assign(k='p_' + code + '_' + key).pivot(index='GEOID', columns='k', values='pct_area_drought')
            cols += [cls.astype(int), pct.round(0).astype(int)]
        wide = pd.concat(cols, axis=1).reset_index()
        table = base.merge(wide, on='GEOID', how='left')
        if table.drop(columns=['NAME', 'geometry']).isna().any().any():
            raise RuntimeError(f'{ds}: some counties have no values for some months')
        f = out / f"iowa_drought_{ds.replace('-', '')}.csv"
        table.to_csv(f, index=False)
        paths[ds] = f
    return paths
