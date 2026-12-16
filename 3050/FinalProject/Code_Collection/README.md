# Development notebooks

These six notebooks document the development of the Iowa soil moisture drought workflow. The Colab notebooks retain the original Google Drive layout. Notebook 05 is an early ArcGIS Pro interface. The [final Python pipeline](../run_pipeline.py) and [ArcGIS Pro toolbox](../toolbox/SEES3050_Drought.pyt) are the entry points for the submitted project.

| Notebook | Step |
|---|---|
| `01_setup_and_smap_access_test.ipynb` | Environment setup and SMAP L4 access test |
| `02_smap_monthly_gee.ipynb` | SMAP monthly means and valid counts from Earth Engine |
| `03_percentiles_county_maps.ipynb` | Percentiles, drought classes, county statistics and maps |
| `03b_era5land_baseline_check.ipynb` | Comparison of short and long ERA5-Land baselines |
| `04_usdm_validation.ipynb` | Agreement with the U.S. Drought Monitor |
| `05_drought_tool_ArcGISPro.ipynb` | Early ArcGIS Pro version of the tool |
