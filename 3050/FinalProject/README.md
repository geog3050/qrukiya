# Automated soil-moisture drought monitoring in Iowa using satellite (SMAP L4) and reanalysis-based (ERA5-Land) soil moisture products

SEES 3050 Geospatial Programming, Fall 2026, Final Project
Quazi Umme Rukiya (qrukiya), University of Iowa

The workflow turns satellite (SMAP L4) and reanalysis (ERA5-Land) soil moisture into county drought maps
using US Drought Monitor (USDM) percentile categories, and checks the result against the USDM and against
ArcGIS Pro tools. It runs for Iowa by default and for any US state or list of counties by changing
`config.json`.

Web viewer (Google Earth Engine): https://marc-457923.projects.earthengine.app/view/iowa-drought-monitoring

## Questions

1. **Timing and extent:** when and where is Iowa in agricultural drought (soil moisture ≤ 20th percentile),
   per county and month, April–October 2015–2026?
2. **Severity:** how much of each county is in each USDM class (D0–D4), and which classes can the
   11-year SMAP record resolve?
3. **Agreement:** how well do SMAP and ERA5-Land drought (root zone and surface) match the USDM, and does
   soil moisture lead the USDM?

## Folder layout
| Folder / file | What it contains |
|---|---|
| **Main** | |
| `run_pipeline.py` | Runs the whole workflow from `config.json` |
| `config.json` | All settings: study area, years, thresholds, folders, runs |
| `requirements.txt` | Python packages |
| **`src/`** – code | |
| `drought_tool.py` | Data access, percentiles, USDM classes, county statistics, maps, `publish()` |
| `validation.py` | Data check, snapshot map, baseline check, USDM validation, class figures |
| `gee_export.py` | County tables for the Earth Engine viewer |
| **`tests/`** | |
| `test_vs_arcgis.py` | County areas recomputed with ArcGIS Pro tools and compared |
| **`toolbox/`** | |
| `SEES3050_Drought.pyt` | ArcGIS Pro toolbox: *Run Drought Analysis*, *Show Drought Month* |
| **`gee_app/`** – web viewer (optional) | |
| `drought_viewer.js` | Earth Engine app with dataset, layer, year and month dropdowns |
| `README.md` | How to upload the tables and publish the app |
| **`docs/`** | |
| **`Code_Collection/`** – development notebooks | Early Colab and ArcGIS Pro notebooks; superseded by `run_pipeline.py` |
| `workflow_diagram.png`, `make_workflow.py` | Workflow diagram and the script that draws it |
| **`data/cache/`** – inputs, kept separate from outputs | |
| `SMAP_IA/` | SMAP L4 monthly means + valid 3-hourly counts, one NetCDF per month |
| `ERA5-Land_IA/` | ERA5-Land monthly soil moisture, one NetCDF per year |
| `usdm/` | USDM weekly county statistics, one file per year |
| `counties_IA.gpkg` | Census county boundaries |
| **`outputs/`** | Everything the code produces: tables, figures, GeoPackages, logs |
## Data

| Dataset | Source | Access in the code | Resolution | Period used |
|---|---|---|---|---|
| SMAP L4 soil moisture, V8 (`sm_surface` 0–5 cm, `sm_rootzone` 0–100 cm) | NASA NSIDC, `NASA/SMAP/SPL4SMGP/008` | Google Earth Engine, monthly means computed on the server | 3-hourly, ~10.6 km as served by Earth Engine (native 9 km EASE-Grid 2.0) | 2015–2026, Apr–Oct |
| ERA5-Land soil moisture, layers 1–3 | ECMWF / Copernicus, `ECMWF/ERA5_LAND/MONTHLY_AGGR` | Google Earth Engine | monthly, 0.1° | 1990–2025 baseline, 2000–2025 analysed, Apr–Oct |
| US Drought Monitor county statistics | National Drought Mitigation Center, usdmdataservices.unl.edu | REST API (`CountyStatistics`) | weekly, county | 2000–2025 |
| County boundaries | US Census cartographic boundaries 2022 (1:500k) | downloaded once | vector | — |

All inputs used for the report are already in `data/cache` (about 8 MB), so the workflow reruns
**without an Earth Engine account**. Earth Engine is contacted only when a month is missing from the cache
(for example a new month, a different state, or a deleted cache).

## Installation

ArcGIS Pro 3.x users (needed for the toolbox and the ArcGIS test):

1. ArcGIS Pro → Project → Package Manager → Environment Manager → clone `arcgispro-py3` (e.g. `sees3050-py3`)
   and activate it; restart ArcGIS Pro.
2. Start → ArcGIS → Python Command Prompt, then `pip install -r requirements.txt`.

Without ArcGIS Pro, any Python 3.10+ works for `run_pipeline.py`: `pip install -r requirements.txt`.

Only for new data: an Earth Engine account and Cloud project (set `earth_engine_project` in `config.json`);
the first download opens a browser sign-in.

## How to run

From the `FinalProject` folder:

```
python run_pipeline.py                 
python tests/test_vs_arcgis.py         
```

ArcGIS Pro toolbox: Catalog → Toolboxes → Add Toolbox → `toolbox/SEES3050_Drought.pyt`.
Tool 1 runs the analysis with dropdown parameters and adds a time-enabled county layer to the map;
tool 2 maps one year and month with USDM colours.

To run another area, change `study_area` in `config.json` (e.g. `{"state": "NE", "counties": null}` or
`{"state": "IA", "counties": ["Johnson", "Linn"]}`).

## Parameters (`config.json`)

| Setting | Default | Meaning |
|---|---|---|
| `months` | 4–10 | analysis months (growing season; frozen soil makes winter SMAP unreliable) |
| `drought.percentile` | 20 | drought = percentile ≤ 20 (USDM D1 and worse) |
| `drought.severe` | 10 | severe drought = percentile ≤ 10 (USDM D2 and worse) |
| `drought.county_area_pct` | 25 | a county is "in drought" when ≥ 25 % of its area is |
| `drought.pool_months` | 1 | ± months pooled into each month's baseline sample |
| `drought.smooth_months` | 1 | running-mean window before percentiles (1 = off) |
| `drought.min_valid_frac` | 0.75 | a SMAP monthly mean needs ≥ 75 % of its 3-hourly values (days × 8) |
| `runs[].baseline` | SMAP 2015–2025, ERA5-Land 1990–2025 | percentile baseline years |
| `usdm.lags` | −3 to +3 | months tested for lead/lag against the USDM |

## Workflow

![Workflow diagram](docs/workflow_diagram.png)

## Method summary

1. **Monthly means** of 3-hourly SMAP L4 per pixel (Earth Engine `mean` and `count`), masked where fewer than
   75 % of values are valid. ERA5-Land root zone = thickness-weighted mean of layers 1–3 (7, 21, 72 cm).
2. **Percentiles:** each value minus that calendar month's baseline mean (anomaly), ranked against the
   baseline anomalies of the same month ± 1 month (Weibull position r / (N + 1); months outside the
   baseline are ranked as one extra value, (r + 1) / (N + 2)).
3. **USDM classes:** D0 ≤ 30, D1 ≤ 20, D2 ≤ 10, D3 ≤ 5, D4 ≤ 2 percentile.
4. **County statistics:** pixel footprints intersected with counties in NAD83 / CONUS Albers (EPSG:5070,
   equal area); % of county area in each class, area-weighted mean percentile; county class = worst class
   covering ≥ 25 % of the county. Maps in NAD83 / UTM (zone of the study area; EPSG:26915 for Iowa).
5. **Validation:** Spearman ρ, Cohen's κ, POD, FAR, CSI and bias against USDM county % area (D1+, D2+);
   lag correlation −3 to +3 months; baseline-length check with ERA5-Land (2015–2025 vs 1990–2025).

## Main functions

| Function | Input → output |
|---|---|
| `drought_tool.run()` | settings → county table, study-area series, GeoPackage, maps |
| `drought_tool.get_monthly()` | dataset, area, years, months → monthly xarray Dataset (cached) |
| `drought_tool.percentiles()` | monthly DataArray, baseline, pooling → percentiles |
| `drought_tool.usdm_class()` | percentiles → class codes D0–D4 |
| `drought_tool.build_pieces()` | grid + counties → pixel × county pieces with areas (EPSG:5070) |
| `drought_tool.county_table()` | percentiles + pieces → county and study-area statistics |
| `drought_tool.longest_run()` | county table → longest run of drought months per county |
| `drought_tool.make_maps()` | pixel classes + county results → 3-panel map (PNG) |
| `validation.data_inventory()` | run result → valid cells, value ranges, valid counts, missing months |
| `validation.baseline_check()` | ERA5-Land run → agreement between short and long baselines |
| `validation.usdm_validation()` | runs + USDM → metrics, best lag, figures |
| `gee_export.export_gee_tables()` | run results → county tables for the Earth Engine viewer |
| `drought_tool.publish()` | run result → ArcGIS Online hosted layer (optional, ArcGIS API for Python) |

## Checks and tests

- Settings are checked before a run (`check_inputs`): dataset, layer, state, years, months, thresholds.
- County file: required fields (`GEOID`, `NAME`) and coordinate system; every county must receive pixels
  (join check); counties with < 90 % valid area are listed in the log.
- Data: share of missing pixel-months, unavailable months, baseline coverage and valid 3-hourly counts are
  reported for every run (`run.log` in each output folder).
- USDM: expected columns are checked; unusable weekly rows are counted.
- **Test:** `tests/test_vs_arcgis.py` recomputes county % area in drought for four months with ArcGIS Pro
  (Project, Repair Geometry, Pairwise Dissolve, Pairwise Intersect, Calculate Geometry).
  Result: 99 counties × 4 months, maximum difference 0.0005 percentage points → PASS
  (`outputs/tables/test_vs_arcgis_summary.csv`).

## Results

Numbers below come from `outputs/summary.json` (full run of `run_pipeline.py`).

### Data check (SMAP L4, April–October 2015–2026)

84 months, no missing months, no missing pixel-months; at least 1,715 valid root-zone cells inside Iowa in
every month; 2,760 pixel × county pieces covering 145,738 km² (county total 145,745 km²).

![SMAP snapshot](outputs/figures/smap_snapshot_2023-07.png)

### 1. Drought timing and extent

![SMAP drought maps, June 2023](outputs/smap_rootzone_IA/maps/drought_maps_2023-06.png)

![Share of Iowa in drought](outputs/smap_rootzone_IA/maps/drought_area_timeseries.png)

### 2. Severity (all USDM classes)

The 11-year SMAP baseline reaches the 2.86th percentile at most, so D0–D3 can occur but D4 (≤ 2nd) cannot.
ERA5-Land with a 1990–2025 baseline reaches the 0.92nd percentile and resolves D3–D4 (July 2012 below).

![SMAP class areas](outputs/figures/class_area_smap_rootzone_IA.png)

![ERA5-Land drought maps, July 2012](outputs/era5land_rootzone_IA/maps/drought_maps_2012-07.png)

**Baseline-length check** (ERA5-Land, 2015–2025 months ranked against 2015–2025 vs 1990–2025):

| Layer | r (% area) | Cohen's κ | POD | FAR | Mean area, short / long baseline |
|---|---|---|---|---|---|
| Root zone | 0.966 | 0.802 | 0.750 | 0.039 | 18.3 % / 23.5 % |
| Surface | 0.970 | 0.816 | 0.768 | 0.043 | 17.8 % / 22.1 % |

![Baseline check](outputs/figures/baseline_check_timeseries.png)

### 3. Agreement with the US Drought Monitor (county-months, 2015–2025, D1+)

| Product | Layer | Spearman ρ | κ | POD | FAR | CSI | Best lag |
|---|---|---|---|---|---|---|---|
| SMAP L4 | Root zone | **0.665** | **0.587** | 0.632 | **0.260** | **0.517** | +1 month |
| SMAP L4 | Surface | 0.564 | 0.491 | 0.564 | 0.340 | 0.437 | +1 month |
| ERA5-Land | Root zone | 0.582 | 0.525 | 0.664 | 0.369 | 0.478 | +1 month |
| ERA5-Land | Surface | 0.435 | 0.378 | 0.525 | 0.461 | 0.362 | +1 month |

Severe drought (D2+) agrees less (SMAP root zone κ 0.411). Soil moisture leads the USDM by about one month in
every case (positive lag = soil moisture first).

![USDM comparison](outputs/figures/usdm_vs_products_statewide.png)

![Lag correlation](outputs/figures/usdm_lag_correlation.png)

![County agreement](outputs/figures/usdm_county_spearman.png)

### Test against ArcGIS Pro

| Month | Counties | Mean % in drought (tool / ArcGIS) | Max difference |
|---|---|---|---|
| 2019-07 | 99 | 0.00 / 0.00 | 0.0000 pp |
| 2021-06 | 99 | 67.30 / 67.30 | 0.0004 pp |
| 2023-06 | 99 | 87.94 / 87.94 | 0.0004 pp |
| 2026-05 | 99 | 30.40 / 30.40 | 0.0005 pp |

## Outputs (in `outputs/`)

- `<dataset>_<layer>_<state>/`: `county_monthly_drought.csv`, `aoi_monthly_drought_area.csv`,
  `county_longest_run.csv`, `drought_*.gpkg` (county drought by month, pixel classes, longest run),
  maps, `run_parameters.json`, `run.log`
- `tables/`: data inventory, baseline check, USDM metrics and lags, class areas, ArcGIS test
- `figures/`: SMAP snapshot, baseline check, USDM comparison, lag correlation, county agreement, class areas
- `gee/`: county tables for the Earth Engine viewer (see `gee_app/README.md`)
- `summary.json`: key numbers used in the report

## Libraries

earthengine-api, numpy, pandas, xarray, netCDF4, geopandas (shapely, pyogrio, pyproj), matplotlib,
requests; ArcPy and the ArcGIS API for Python (`arcgis`) for the toolbox, the test and publishing.
