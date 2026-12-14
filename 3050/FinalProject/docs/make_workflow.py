"""Draws docs/workflow_diagram.png for the drought pipeline."""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

plt.rcParams['font.family'] = 'Liberation Serif'   # same metrics as Times New Roman

NAVY = 'black'
fig, ax = plt.subplots(figsize=(17, 20.5))
ax.set_xlim(0, 100); ax.set_ylim(-1, 122); ax.axis('off')


def box(x, y, w, h, title, body='', fc='white', ec='black', lw=2.0, ls='-', tsize=14, bsize=12.3, top=None):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='square,pad=0',
                                fc=fc, ec=ec, lw=lw, ls=ls))
    ty = y + h - 1.6 if top is None else top
    ax.text(x + w / 2, ty, title, ha='center', va='top', fontsize=tsize, weight='bold', color=NAVY)
    if body:
        ax.text(x + w / 2, ty - 2.1, body, ha='center', va='top', fontsize=bsize, color='black', linespacing=1.45)


def stage(y, h, title):
    ax.add_patch(FancyBboxPatch((1.5, y), 71, h, boxstyle='square,pad=0', fc='white', ec='black', lw=3.0))
    ax.text(3, y + h - 1.2, title, ha='left', va='top', fontsize=17, weight='bold', color=NAVY)


def arrow(x1, y1, x2, y2, ls='-'):
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle='-|>', color=NAVY, lw=2.0, ls=ls, mutation_scale=18))


# ---- inputs
ax.text(37, 121.3, 'Inputs', ha='center', va='top', fontsize=17, weight='bold', color=NAVY)
ins = [('SMAP L4 V8', 'Earth Engine\nsm_surface,\nsm_rootzone'),
       ('ERA5-Land', 'Earth Engine\nmonthly, soil\nlayers 1–3'),
       ('Census counties', 'cb_2022 500k\nGEOID, NAME'),
       ('USDM', 'county statistics\nAPI, weekly\n% area D0–D4'),
       ('config.json', 'area, years,\nmonths, thresholds,\nfolders')]
w, gap = 13.0, 1.5
for i, (t, b) in enumerate(ins):
    x = 1.5 + i * (w + gap)
    box(x, 107, w, 11.5, t, b, fc='white', tsize=13.5, bsize=11.8)
for i in (0, 1, 2, 4):
    xc = 1.5 + i * (w + gap) + w / 2
    arrow(xc, 107, xc, 103.2)
xu = 1.5 + 3 * (w + gap) + w / 2   # USDM goes to step 4
ax.plot([xu, xu], [107, 104.5], color='black', lw=2.0)
ax.plot([xu, 74], [104.5, 104.5], color='black', lw=2.0, ls=(0, (4, 3)))
ax.plot([74, 74], [104.5, 33], color='black', lw=2.0, ls=(0, (4, 3)))
arrow(74, 33, 72.6, 33, ls=(0, (4, 3)))
ax.text(74.6, 70, 'USDM', rotation=90, ha='left', va='center', fontsize=12, color=NAVY)

# ---- 1 monthly data
stage(86, 17, '1. Monthly soil moisture (each dataset and layer)')
s1 = [('Request', 'get_monthly\nmonthly mean + count of\nvalid 3-hourly values'),
      ('Quality mask', 'keep pixel-month if\n≥ 75% valid (days × 8);\nERA5 root = 7/21/72 cm'),
      ('Cache', 'NetCDF per month/year\nin data/cache;\nonly missing months fetched')]
for i, (t, b) in enumerate(s1):
    x = 3 + i * 23
    box(x, 87.5, 21, 11, t, b)
    if i: arrow(x - 2, 93, x, 93)

# ---- 2 percentiles
stage(64, 19.5, '2. Percentiles and drought classes (each pixel)')
s2 = [('Anomaly', 'minus calendar-month\nbaseline mean'),
      ('Rank', 'pool ± 1 month;\nWeibull r/(N+1);\noutside baseline\n(r+1)/(N+2)'),
      ('USDM class', 'usdm_class\nD0 ≤ 30, D1 ≤ 20,\nD2 ≤ 10, D3 ≤ 5,\nD4 ≤ 2'),
      ('Baseline check', 'baseline_check\nERA5 2015–2025\nvs 1990–2025')]
for i, (t, b) in enumerate(s2):
    x = 3 + i * 17.3
    box(x, 65.5, 15.6, 13.5, t, b, ls='--' if i == 3 else '-', bsize=12)
    if i: arrow(x - 1.7, 72, x, 72, ls=(0, (4, 3)) if i == 3 else '-')
ax.text(3, 63.3, 'Baselines: SMAP 2015–2025, ERA5-Land 1990–2025', fontsize=12, style='italic', color='black', va='top')

# ---- 3 county statistics
stage(39.5, 21.5, '3. County statistics and maps')
s3 = [('Overlay', 'build_pieces\npixel footprints ×\ncounties, areas in\nEPSG:5070'),
      ('County table', 'county_table\n% area ≤ 20th / ≤ 10th,\npct_D0-D4, class =\nworst class ≥ 25%'),
      ('Duration', 'longest_run\nlongest run of\ndrought months'),
      ('Maps', 'make_maps,\nmake_timeseries\nNAD83 / UTM 15N')]
for i, (t, b) in enumerate(s3):
    x = 3 + i * 17.3
    box(x, 41, 15.6, 14, t, b, bsize=12)
    if i: arrow(x - 1.7, 48, x, 48)

# ---- 4 validation
stage(19, 17.5, '4. Validation and test')
s4 = [('USDM agreement', 'usdm_validation\nSpearman, kappa, POD,\nFAR, CSI, bias;\nlag −3 to +3 months'),
      ('Data check', 'data_inventory,\nsnapshot_map,\nclass_area_figure'),
      ('ArcGIS Pro test', 'test_vs_arcgis\nProject, Repair, Dissolve,\nIntersect; pass if every\ncounty within 0.5 pp')]
for i, (t, b) in enumerate(s4):
    x = 3 + i * 23
    box(x, 20.5, 21, 11.7, t, b, bsize=12)

# ---- 5 share
stage(0, 16, '5. Tools for users')
s5 = [('ArcGIS Pro toolbox', 'Run Drought Analysis,\nShow Drought Month'),
      ('Web tables', 'export_gee_tables\nclass and % area\nper county-month'),
      ('Earth Engine app', 'dataset, layer, year,\nmonth; click county\nfor time series')]
for i, (t, b) in enumerate(s5):
    x = 3 + i * 23
    box(x, 1.3, 21, 10.6, t, b, bsize=12)
arrow(47, 6.6, 49, 6.6)

for y1, y2 in [(86, 83.5), (64, 61), (39.5, 36.5), (19, 16)]:
    arrow(37, y1, 37, y2)

# ---- outputs
ax.text(88, 121.3, 'Outputs', ha='center', va='top', fontsize=17, weight='bold', color=NAVY)
outs = [(86, 17, 'Monthly grids', 'data/cache/*.nc\nSMAP 2015–2026\nERA5-Land 1990–2025'),
        (64, 19.5, 'Pixel classes', 'percentile and D0–D4\nper pixel-month\n(GeoPackage layer)'),
        (39.5, 21.5, 'County results', 'county_monthly_drought.csv\naoi_monthly_drought_area.csv\ncounty_longest_run.csv\ndrought_*.gpkg\nmaps, time series'),
        (19, 17.5, 'Validation', 'usdm_validation_metrics.csv\nusdm_lag_correlation.csv\ntest_vs_arcgis_*.csv\nfigures/, summary.json'),
        (0, 16, 'Shared', 'file geodatabase\noutputs/gee/*.csv\nweb app link')]
for y, h, t, b in outs:
    box(77, y + 1, 21.5, h - 2, t, b, fc='white', ec='black', lw=3.0, bsize=12)
    arrow(72.6, y + h / 2, 77, y + h / 2)

fig.savefig('workflow_diagram.png', dpi=115, bbox_inches='tight', facecolor='white')
