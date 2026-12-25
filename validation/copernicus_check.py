"""Spot check of the Copernicus GLO-30 conversion to NZVD2016 (step 1, s01_prepare.copernicus): H_NZVD2016 = H_EGM2008 + N_EGM2008 - N_NZGeoid2016,
then bilinear to the 30 m NZTM grid (cop30_nzvd2016.tif).
Writes to outputs/validation/a_lidcop/:
  A3a_geoid_separation_native.tif   N_EGM2008 - N_NZGeoid2016 (m) on the native Copernicus grid (EPSG:4326, 1"), as added by step 1;
  A3b_cop_nzvd2016_native.tif       raw Copernicus + A3a, native grid (before the bilinear to 30 m);
  A3c_spot_checks.gpkg              check points: raw Copernicus, step-1 separation, PROJ separation (independent code, same LINZ/NGA grids),
                                    native NZVD2016, cop30_nzvd2016.tif, LiDAR 2024/2021 (30 m) and differences.
Run from the repository root: py -3 validation/copernicus_check.py"""
import os, sys, numpy as np, pandas as pd, geopandas as gpd, rasterio, pyproj, yaml
from rasterio.merge import merge
from scipy import ndimage
sys.path.insert(0, os.getcwd())
cfg = yaml.safe_load(open("config.yaml", encoding="utf-8")); RAW = cfg["paths"]["raw"]; W = f"{cfg['paths']['work']}/grid30"; V = f"{cfg['paths']['out']}/validation/a_lidcop"
srcs = [rasterio.open(f"{RAW}/copernicus/Copernicus_DSM_COG_10_{t}_DEM.tif") for t in cfg["copernicus"]["tiles"]]; mos, mtr = merge(srcs); crs = srcs[0].crs
mos = mos[0].astype(np.float64); h, w = mos.shape
LON, LAT = np.meshgrid(mtr.c + (np.arange(w) + .5) * mtr.a, mtr.f + (np.arange(h) + .5) * mtr.e)
def samp(p):   # as step 1
    with rasterio.open(p) as g:
        arr = g.read(1).astype(np.float64); t = g.transform
        return ndimage.map_coordinates(arr, [(LAT - t.f) / t.e - .5, (LON - t.c) / t.a - .5], order=1, mode="nearest")
SEP = samp(f"{RAW}/proj/us_nga_egm08_25.tif") - samp(f"{RAW}/proj/nz_linz_nzgeoid2016.tif"); del LON, LAT
prof = dict(driver="GTiff", height=h, width=w, count=1, dtype="float32", crs=crs, transform=mtr, nodata=np.nan, compress="deflate", tiled=True)
for nm, a in (("A3a_geoid_separation_native", SEP), ("A3b_cop_nzvd2016_native", mos + SEP)):
    with rasterio.open(f"{V}/{nm}.tif", "w", **prof) as d: d.write(a.astype(np.float32), 1)
print("separation (m): min %.3f  median %.3f  max %.3f" % (SEP.min(), np.median(SEP), SEP.max()), flush=True)

# check points: a 5 km grid over the study area (land only) + a few named places
a = cfg["study_area"]; xs, ys = np.meshgrid(np.arange(a["xmin"] + 2500, a["xmax"], 5000), np.arange(a["ymin"] + 2500, a["ymax"], 5000))
P = pd.DataFrame(dict(name="grid", X=xs.ravel().astype(float), Y=ys.ravel().astype(float)))
named = {"Hamilton (Garden Place)": (175.2793, -37.7870), "Cambridge": (175.47, -37.89), "Huntly": (175.1580, -37.5590), "Morrinsville": (175.5290, -37.6570),
         "Ngatea": (175.4960, -37.2750), "Kopuatai bog": (175.55, -37.45), "Torehape": (175.47, -37.33), "Te Aroha": (175.7080, -37.5420)}
tr = pyproj.Transformer.from_crs(4326, 2193, always_xy=True)
for k, (lo, la) in named.items(): x, y = tr.transform(lo, la); P.loc[len(P)] = (k, x, y)
lon, lat = pyproj.Transformer.from_crs(2193, 4326, always_xy=True).transform(P.X.values, P.Y.values); P["lon"], P["lat"] = lon, lat
def pt(path, xs_, ys_):
    with rasterio.open(path) as d:
        v = np.array([s[0] for s in d.sample(zip(xs_, ys_))], dtype=float)
        if d.nodata is not None and np.isfinite(d.nodata): v[v == d.nodata] = np.nan
        return v
P["cop_raw_egm08"] = pt(f"{RAW}/copernicus/Copernicus_DSM_COG_10_S38_00_E175_00_DEM.tif", lon, lat)
for t in cfg["copernicus"]["tiles"]:   # each point from the tile that holds it
    with rasterio.open(f"{RAW}/copernicus/Copernicus_DSM_COG_10_{t}_DEM.tif") as d:
        b = d.bounds; m_ = (lon >= b.left) & (lon < b.right) & (lat > b.bottom) & (lat <= b.top)
        if m_.any(): P.loc[m_, "cop_raw_egm08"] = [s[0] for s in d.sample(zip(lon[m_], lat[m_]))]
P["sep_step1"] = pt(f"{V}/A3a_geoid_separation_native.tif", lon, lat)
# independent: PROJ vertical transformation EGM2008 height -> NZVD2016 height with the same grids (PROJ data in data/raw/proj)
pyproj.datadir.append_data_dir(os.path.abspath(f"{RAW}/proj"))
T3 = pyproj.Transformer.from_crs("EPSG:4326+3855", "EPSG:4167+7839", always_xy=True, only_best=True)
_, _, z = T3.transform(lon, lat, np.zeros_like(lon)); P["sep_proj"] = z
assert np.nanmin(np.abs(P.sep_proj)) > 0.05, "PROJ did not find the geoid grids (separation ~0)"
P["sep_step1_minus_proj_mm"] = (P.sep_step1 - P.sep_proj) * 1000
P["cop_nzvd_native"] = pt(f"{V}/A3b_cop_nzvd2016_native.tif", lon, lat)
P["cop30_nzvd2016"] = pt(f"{W}/cop30_nzvd2016.tif", P.X.values, P.Y.values)
P["cop30_minus_native"] = P.cop30_nzvd2016 - P.cop_nzvd_native
for yr in ("2024", "2021"): P[f"lidar{yr}_30m"] = pt(f"{W}/dem30_waikato_{yr}.tif", P.X.values, P.Y.values); P[f"lidar{yr}_minus_cop30"] = P[f"lidar{yr}_30m"] - P.cop30_nzvd2016
P = P[np.isfinite(P.cop_raw_egm08) & (P.cop_raw_egm08 > 0.5)]   # land
gpd.GeoDataFrame(P.round(4), geometry=gpd.points_from_xy(P.X, P.Y), crs=2193).to_file(f"{V}/A3c_spot_checks.gpkg")
d = P.sep_step1_minus_proj_mm.abs()
print(f"{len(P)} land points; step-1 vs PROJ separation: max |diff| {d.max():.1f} mm, median {d.median():.1f} mm")
print("cop30 - native (bilinear to 30 m), m: median %.3f, 5-95%% %.2f to %.2f" % (P.cop30_minus_native.median(), *P.cop30_minus_native.quantile([.05, .95])))
for yr in ("2024", "2021"):
    q = P[f"lidar{yr}_minus_cop30"].dropna(); print(f"LiDAR {yr} - cop30 (m): n {len(q)}, median {q.median():.2f}, 25-75% {q.quantile(.25):.2f} to {q.quantile(.75):.2f}")
print(P[P.name != "grid"][["name", "cop_raw_egm08", "sep_step1", "sep_proj", "cop30_nzvd2016", "lidar2024_30m", "lidar2021_30m"]].round(3).to_string(index=False))
