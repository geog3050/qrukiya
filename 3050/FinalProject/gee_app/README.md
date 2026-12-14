# Earth Engine drought viewer (optional extension)

An interactive Google Earth Engine app that shows the county results of `run_pipeline.py`.
Users choose **dataset** (SMAP L4 / ERA5-Land), **soil layer** (root zone / surface), **year**, **month** and
**what to show** (county drought class in USDM colours, or % of the county in drought), and click a county
to see its drought over time.

## Inputs

`run_pipeline.py` writes two tables (step 6, `src/gee_export.py`):

- `outputs/gee/iowa_drought_SMAP.csv`
- `outputs/gee/iowa_drought_ERA5Land.csv`

One row per county: `GEOID`, `NAME`, `geometry` (county outline as WKT) and, for each layer and month,
`c_<code>_<YYYYMM>` (class: −1 none, 0–4 = D0–D4) and `p_<code>_<YYYYMM>` (% area ≤ 20th percentile);
code = SR / SS (SMAP root zone / surface), ER / ES (ERA5-Land).

## Set up (once)

1. Open the Earth Engine Code Editor (code.earthengine.google.com) with the Cloud project used in `config.json`.
2. **Assets → NEW → CSV file (.csv)**, choose `iowa_drought_SMAP.csv`, asset name `iowa_drought_SMAP`,
   under advanced options set **Primary geometry column** to `geometry`, then **Upload**. Repeat for `iowa_drought_ERA5Land.csv`
   (asset name `iowa_drought_ERA5Land`). Uploads finish in the Tasks tab after a minute or two.
3. **Scripts → NEW → File**, paste `drought_viewer.js`, and check `ASSET_ROOT` at the top
   (default `projects/marc-457923/assets/`). Click **Run**.

## Publish as an app

1. Share both assets: click each asset → **Share** → tick **Anyone can read**.
2. In the Code Editor: **Apps → NEW APP**, choose the script, give it a name, and **Publish**.
   The app gets a public link that works without an Earth Engine account.

## Update

After a new pipeline run (for example a new month), upload the new CSVs over the old assets
(same names) and the app shows the new data; the script does not change.
