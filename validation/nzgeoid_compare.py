"""Compares the pipeline's NZGeoid2016 grid (data/raw/proj/nz_linz_nzgeoid2016.tif, PROJ-data copy) with LINZ's own release
(github.com/linz/New-Zealand-Quasigeoid-2016-various-formats, NZGeoid2016.gtx, in data/raw/linz_github_nzgeoid2016/):
(1) node by node (same lat/lon), (2) at the spot-check points (outputs/validation/a_lidcop/A3c_spot_checks.gpkg) with the step-1 bilinear sampler.
Run from the repository root: py -3 validation/nzgeoid_compare.py"""
import numpy as np, rasterio, geopandas as gpd
from scipy import ndimage
A, B = "data/raw/proj/nz_linz_nzgeoid2016.tif", "data/raw/linz_github_nzgeoid2016/NZGeoid2016.gtx"
for p in (A, B):
    with rasterio.open(p) as d: print(p, d.shape, d.crs, d.transform.c, d.transform.f, d.transform.a, d.transform.e, d.nodata)
with rasterio.open(A) as a, rasterio.open(B) as b:
    xa, ya = a.transform.c + (np.arange(a.width) + .5) * a.transform.a, a.transform.f + (np.arange(a.height) + .5) * a.transform.e
    xb, yb = b.transform.c + (np.arange(b.width) + .5) * b.transform.a, b.transform.f + (np.arange(b.height) + .5) * b.transform.e
    xb = np.where(xb > 180, xb - 360, xb) if xa.max() <= 180 else xb
    A_, B_ = a.read(1).astype(float), b.read(1).astype(float)
    for arr, nd in ((A_, a.nodata), (B_, b.nodata)):
        if nd is not None: arr[arr == nd] = np.nan
    ia = {round(v, 6): i for i, v in enumerate(xa)}; ja = {round(v, 6): j for j, v in enumerate(ya)}
    ci = [(i, ia[round(v, 6)]) for i, v in enumerate(xb) if round(v, 6) in ia]; rj = [(j, ja[round(v, 6)]) for j, v in enumerate(yb) if round(v, 6) in ja]
    print("common nodes:", len(rj), "rows x", len(ci), "cols")
    D = B_[np.ix_([r[0] for r in rj], [c[0] for c in ci])] - A_[np.ix_([r[1] for r in rj], [c[1] for c in ci])]
    ok = np.isfinite(D); print("node difference LINZ - pipeline (mm): n %d, max |d| %.3f, mean %.3f" % (ok.sum(), np.abs(D[ok]).max() * 1000, D[ok].mean() * 1000))
    # Waikato study box nodes
    sb = [k for k, (r, _) in enumerate(rj) if -38.3 <= yb[r] <= -36.9]; sc = [k for k, (c, _) in enumerate(ci) if 174.6 <= xb[c] <= 176.0]
    Dw = D[np.ix_(sb, sc)]; print("  Waikato box: n %d, max |d| %.3f mm; N range %.3f to %.3f m" % (np.isfinite(Dw).sum(), np.nanmax(np.abs(Dw)) * 1000,
          np.nanmin(B_[np.ix_([rj[k][0] for k in sb], [ci[k][0] for k in sc])]), np.nanmax(B_[np.ix_([rj[k][0] for k in sb], [ci[k][0] for k in sc])])))
    # spot-check points, bilinear as step 1
    P = gpd.read_file("outputs/validation/a_lidcop/A3c_spot_checks.gpkg")
    def s(arr, t, lon, lat):
        lon = lon + 360 if t.c > 180 or (t.c + arr.shape[1] * t.a) > 360 and lon.min() < 0 and t.c >= 0 else lon
        return ndimage.map_coordinates(np.nan_to_num(arr), [(lat - t.f) / t.e - .5, (lon - t.c) / t.a - .5], order=1, mode="nearest")
    na, nb_ = s(A_, a.transform, P.lon.values, P.lat.values), s(B_, b.transform, P.lon.values, P.lat.values)
    d = (nb_ - na) * 1000; print("spot points (%d): LINZ - pipeline, max |d| %.3f mm" % (len(P), np.abs(d).max()))
    for k in ("Hamilton (Garden Place)", "Huntly", "Kopuatai bog", "Torehape", "Te Aroha"):
        i = int(np.flatnonzero(P.name.values == k)[0]); print(f"  {k:24s} N_LINZ {nb_[i]:.4f} m  N_pipeline {na[i]:.4f} m")
