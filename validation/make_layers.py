"""Validation layers for Table 2 and Figure 3 (paper v126): one raster or vector layer per box of the detailed flowcharts
(validation/flowchart_detailed.png), each with the Table 2 values it gives at that stage, from the simplest form (no masks, no reference)
to the final values with all the processing of the paper.

Columns of Table 2: ICESat-2 (Figure 3c), InSAR (3b), LiDAR - Copernicus (3a), repeat LiDAR (3d). Rows: Organic-Soil farmland (OSF),
Torehape. Torehape before the final stage = all cells/segments of the Torehape body on S-map Organic Soils; at the final stage = the
Table 2 definition (repeat-LiDAR site cells, sites_30m.tif, for the three maps; Organic-Soil farmland segments of the body for ICESat-2).

Inputs: outputs of pipeline steps 1-6 (run_all.py). Outputs: outputs/validation/<chain>/*.tif|gpkg, outputs/validation/table2_by_stage.csv|json.
The final stage of each chain is asserted equal to the pipeline's Table 2 value. Run from the repository root: py -3 validation/make_layers.py"""
import json, os, sys, numpy as np, pandas as pd, geopandas as gpd, rasterio, yaml
from rasterio.features import geometry_mask, rasterize
from rasterio.warp import reproject, Resampling
from rasterio.transform import from_origin
sys.path.insert(0, os.getcwd())
from lib.maps import read, ref_adapt, rel, blocks240, block_id, block_boot
from lib.is2 import per_pass, diff_series, fit

cfg = yaml.safe_load(open("config.yaml", encoding="utf-8"))
def _merge(d, u):
    for k, v in u.items(): d[k] = _merge(d.get(k, {}), v) if isinstance(v, dict) else v
    return d
if os.path.exists("config.local.yaml"): _merge(cfg, yaml.safe_load(open("config.local.yaml", encoding="utf-8")))
RAW, WORK, OUT = cfg["paths"]["raw"], cfg["paths"]["work"], cfg["paths"]["out"]; W = f"{WORK}/grid30"; V = f"{OUT}/validation"
for s in ("common", "a_lidcop", "b_insar", "c_icesat2", "d_repeat"): os.makedirs(f"{V}/{s}", exist_ok=True)
T = {k: json.load(open(f"{OUT}/tables/{k}.json")) for k in ("icesat2_rates", "lidcop", "insar", "repeat_lidar", "hexagons")}
m = cfg["masks"]; cap = cfg["maps"]["ref_cap_mm_yr"]; ONLY = sys.argv[1:]   # optional: chains to run (a b c d)
ROWS = []


def wr(p, a, tf, res=30.0, dtype="float32", nodata=np.nan):
    t = from_origin(tf.c, tf.f, res, res)
    with rasterio.open(p, "w", driver="GTiff", height=a.shape[0], width=a.shape[1], count=1, dtype=dtype, crs="EPSG:2193", transform=t, nodata=nodata,
                       compress="deflate", tiled=True, BIGTIFF="IF_SAFER") as d: d.write(a.astype(dtype), 1)


def med(a, mk):
    v = a[mk & np.isfinite(a)]; return (round(float(np.median(v)), 1), int(v.size)) if v.size else (None, 0)


def row(chain, box, layer, stage, osf, th, note=""):
    ROWS.append(dict(chain=chain, box=box, layer=layer, stage=stage, OSF=osf[0], OSF_n=osf[1], Torehape=th[0], Torehape_n=th[1], note=note))
    print(f"{box:4s} OSF {osf[0]!s:>7} (n {osf[1]:>8})  Torehape {th[0]!s:>7} (n {th[1]:>7})  {stage}", flush=True)


def eq(a, b, what):
    assert a == b, f"{what}: {a} != {b}"; print("   = pipeline", what, b, flush=True)


# ---------------------------------------------------------------- common masks (step 1 rasters; FARM/OSF/MSF as steps 4-5)
slope, tf = read(f"{W}/slope_deg.tif"); farmf = read(f"{W}/farmfrac.tif")[0]; sh = slope.shape
org = read(f"{W}/organic.tif")[0].astype(bool); near = read(f"{W}/near_organic.tif")[0].astype(bool)
FARM = (farmf >= m["farmland_fraction_min"]) & (slope < m["slope_max_deg"]); OSF, MSF = FARM & org, FARM & ~near
bod = gpd.read_file(f"{RAW}/soils/Waikato_peat_bodies_stats.gpkg").to_crs(2193); tor = bod[bod["name"] == "Torehape"][["name", "km2", "geometry"]]
TB = ~geometry_mask(tor.geometry, sh, tf); THc = TB & org   # Torehape before the final stage: all cells of the body on Organic Soils
SITE = read(f"{WORK}/repeat/sites_30m.tif")[0] == 1           # Torehape, Table 2: repeat-LiDAR site cells (step 4)
code = np.zeros(sh, np.uint8); code[FARM] = 1; code[OSF] = 2; code[MSF] = 3
wr(f"{V}/common/M6_farmland_cells_30m.tif", code, tf, dtype="uint8", nodata=0)   # 1 farmland in the 500 m buffer, 2 OSF, 3 MSF (reference)
tor.to_file(f"{V}/common/M9_torehape_body.gpkg")
G = cfg["maps"]["block_bootstrap_km"] * 1000; O = cfg["grids"]["square_origin"]; nb = cfg["maps"]["n_block_boot"]; BID = block_id(sh, tf, G, O)
from shapely.geometry import box
a = cfg["study_area"]
gpd.GeoDataFrame(dict(square=[f"{i}_{j}" for i in range(10) for j in range(11)]), crs=2193,
                 geometry=[box(O[0] + i * G, O[1] + j * G, O[0] + (i + 1) * G, O[1] + (j + 1) * G) for i in range(10) for j in range(11)]).to_file(f"{V}/common/M11_squares_10km.gpkg")


def map_chain(ch, X, Xname, rel_pipe, M240_pipe, tab_osf, tab_ci, tab_th, boxes, refmask):
    """Stages shared by the two 30 m maps: raw (all Organic-Soil cells) -> farmland -> regional reference -> local reference (final) -> 240 m."""
    b1, b2, b3, b4, b5, b6 = boxes
    Xc = np.where(np.isfinite(X) & (np.abs(X) < cap), X, np.nan)
    row(ch, b1, Xname, "raw rate, all cells on Organic Soils, no reference", med(Xc, org), med(Xc, THc))
    row(ch, b2, Xname, "farmland cells only (WorldCover >= 90%, slope < 3 deg)", med(Xc, OSF), med(Xc, THc & FARM))
    rg = float(np.median(Xc[refmask & np.isfinite(Xc)]))
    wr(f"{V}/{ch}/{b3}_rel_regional_30m.tif", np.where(FARM & np.isfinite(Xc), Xc - rg, np.nan), tf)
    row(ch, b3, f"{b3}_rel_regional_30m.tif", f"minus one regional reference (median of all MSF cells, {rg:+.1f} mm/yr)", med(Xc - rg, OSF), med(Xc - rg, THc & FARM))
    relx, ref = rel(X, FARM, refmask, cfg); wr(f"{V}/{ch}/{b4}_local_reference_30m.tif", ref, tf)
    assert np.allclose(relx, rel_pipe, equal_nan=True, atol=1e-3), "relative layer differs from the pipeline"
    o, t_ = med(relx, OSF), med(relx, SITE)
    row(ch, b5, "pipeline 30 m relative layer", "minus local MSF reference (+-3 km, widened to 6/10 km) = Table 2", o, t_)
    oc = OSF & np.isfinite(relx); ci = block_boot(relx[oc], BID[oc], nb)
    eq(o[0], tab_osf, f"{ch} OSF"); eq(ci, tab_ci, f"{ch} OSF 95% CI"); eq(t_[0], tab_th, f"{ch} Torehape")
    wr(f"{V}/{ch}/{b5}_rel_OSF_and_site_30m.tif", np.where(OSF | SITE, relx, np.nan), tf)
    M = blocks240(relx, cfg); assert np.allclose(M, M240_pipe, equal_nan=True, atol=1e-3)
    M30 = np.full(sh, np.nan, np.float32); M30[:M.shape[0] * 8, :M.shape[1] * 8] = np.repeat(np.repeat(M, 8, 0), 8, 1)
    row(ch, b6, "pipeline 240 m map (Figure 3)", "240 m medians, sampled at the same 30 m cells (map value; not used in Table 2)", med(M30, OSF), med(M30, SITE))
    return relx


# ---------------------------------------------------------------- (a) LiDAR - Copernicus (step 4)
if not ONLY or "a" in ONLY:
    from steps.s04_dem_rates import lidar_copernicus
    C, src, _ = lidar_copernicus(cfg); wr(f"{V}/a_lidcop/A4_pair_used_30m.tif", src, tf, dtype="uint8", nodata=0)   # 2: 2024 LiDAR, 1: 2021 LiDAR
    lc = T["lidcop"]["Organic-Soil farmland"]
    map_chain("a_lidcop", C, "lidcop_rate.tif", read(f"{W}/lidcop_rel.tif")[0], read(f"{OUT}/maps/lidcop_rel_240m.tif")[0], lc["median_rel"], lc["median_rel_CI"],
              T["repeat_lidar"]["same campaign"]["Torehape"]["LiDAR - Copernicus median"], ("A5", "A5b", "A6", "A7", "A8", "A9"), MSF)

# ---------------------------------------------------------------- (b) InSAR (step 5)
if not ONLY or "b" in ONLY:
    D = f"{WORK}/insar"; par = dict(l.split(":")[0:2] for l in open(f"{D}/EQA.dem_par") if ":" in l); w_, h_ = int(par["width"]), int(par["nlines"])
    lat0, lon0, dlat, dlon = (float(par[k].split()[0]) for k in ("corner_lat", "corner_lon", "post_lat", "post_lon"))
    rd = lambda f: np.fromfile(f"{D}/{f}", dtype=np.float32).reshape(h_, w_); t4 = from_origin(lon0 - dlon / 2, lat0 - dlat / 2, dlon, -dlat)
    def to30(x):
        g = np.full(sh, np.nan, np.float32)
        reproject(x, g, src_transform=t4, src_crs="EPSG:4326", dst_transform=tf, dst_crs="EPSG:2193", resampling=Resampling.bilinear, src_nodata=np.nan, dst_nodata=np.nan); return g
    vel, U = rd("vel"), rd("U.geo")
    for nm, x in (("B1_los_velocity", vel), ("B2_up_component", U)):
        with rasterio.open(f"{V}/b_insar/{nm}_native.tif", "w", driver="GTiff", height=h_, width=w_, count=1, dtype="float32", crs="EPSG:4326", transform=t4, nodata=np.nan, compress="deflate") as o_: o_.write(x, 1)
    L30 = to30(np.where(np.isfinite(vel / U), vel, np.nan).astype(np.float32)); wr(f"{V}/b_insar/B1_los_velocity_30m.tif", L30, tf)
    row("b_insar", "B1", "B1_los_velocity_30m.tif", "line-of-sight velocity, all cells on Organic Soils (not vertical)", med(L30, org), med(L30, THc))
    up = read(f"{W}/insar_up.tif")[0]; ins = T["insar"]
    map_chain("b_insar", up, "insar_up.tif", read(f"{W}/insar_rel.tif")[0], read(f"{OUT}/maps/insar_rel_240m.tif")[0], ins["classes (median of 30 m farmland cells)"]["Organic-Soil farmland"],
              ins["Organic-Soil farmland 95% CI (10 km block bootstrap)"], ins["repeat LiDAR sites (median of 30 m farmland cells)"]["Torehape"], ("B4", "B4b", "B5", "B6", "B7", "B8"), MSF)

# ---------------------------------------------------------------- (c) ICESat-2 (steps 2, 3, 6)
if not ONLY or "c" in ONLY:
    q = cfg["icesat2"]["screening"]; ms = cfg["icesat2"]["rates"]["min_segments_per_pass"]
    df = pd.read_parquet(f"{WORK}/segments.parquet"); df = df[df.X.between(a["xmin"], a["xmax"], inclusive="left") & df.Y.between(a["ymin"], a["ymax"], inclusive="left")].copy()
    u24 = df.L2024.notna(); df["L"] = np.where(u24, df.L2024, df.L2021); df["S"] = np.where(u24, df.S2024, df.S2021); df["col"] = np.where(u24, "2024", "2021"); df["r"] = df.H - df.L
    j = gpd.sjoin(gpd.GeoDataFrame(df[["X"]], geometry=gpd.points_from_xy(df.X, df.Y), crs=2193), tor[["name", "geometry"]], how="left", predicate="within"); j = j[~j.index.duplicated()]
    df["torehape"] = j["name"].notna().values
    # stage of each segment, in the order of step 3 (classify)
    st = np.full(len(df), "kept", object); hasL = df.L.notna().values; st[~hasL] = "no LiDAR height"
    s2 = hasL & ~(df.S < q["terrain_slope_max_deg"]).values; st[s2] = "LiDAR slope >= 2 deg"
    k1 = hasL & ~s2; d1 = df[k1]; dev = (d1.r - d1.groupby(["pass", "col"]).r.transform("median")).abs() > q["residual_max_m"]
    idx = np.flatnonzero(k1); st[idx[dev.values]] = "residual > 0.5 m from its pass median"
    farm = (df.wc_solid & df.wc.isin((30, 40))).values; built = (df.wc_solid & (df.wc == 50)).values; wet = (df.wc == 90).values
    st[(st == "kept") & ~(farm | built | wet)] = "not pure farmland, built-up or wetland"
    CLS = pd.read_parquet(f"{WORK}/segments_classified.parquet", columns=["X", "Y", "t", "pass", "land", "order", "body", "near_peat"])
    eq(int((st == "kept").sum()), len(CLS), "segments kept by step 3")
    df["stage"] = st; K = df[st == "kept"].copy(); K[["land", "order", "body"]] = CLS[["land", "order", "body"]].values   # same rows, same order (asserted below)
    assert np.allclose(K.X.values, CLS.X.values) and np.allclose(K.t.values, CLS.t.values)
    F = K[K.land == "farmland"]; ORG = F[F.order == "Organic"]; MIN = F[(F.order != "Organic") & (F.order != "not mapped") & ~F.near_peat]; THO = ORG[ORG.body == "Torehape"]
    role = pd.Series("other", index=df.index); role[K.index] = np.where(K.land != "farmland", K.land, "farmland, other")
    role[MIN.index] = "MSF (reference)"; role[ORG.index] = "OSF"; role[THO.index] = "OSF, Torehape"
    df["role"] = role.values
    def ols(d):   # segment-level least squares: one constant per DEM and a trend (mm/yr), no per-pass medians
        A = np.column_stack([pd.get_dummies(d.col).astype(float).values, d.t.values - 2021.5]); b = np.linalg.lstsq(A, d.r.values, rcond=None)[0]; return round(float(b[-1]) * 1000, 1), len(d)
    P0 = df[hasL & df.peat.values]
    row("c_icesat2", "C1", "C1_segments.gpkg (all)", "segment residuals (ICESat-2 - LiDAR), all segments on Organic Soils, no screening; segment trend", ols(P0), ols(P0[P0.torehape]))
    row("c_icesat2", "C2", "C1_segments.gpkg (stage = kept, role OSF)", "screened OSF segments (slope, 0.5 m outlier, pure farmland); segment trend", ols(ORG), ols(THO))
    fA, fT = fit(per_pass(ORG, ms), n_boot=0, seasonal=False), fit(per_pass(THO, ms), n_boot=0, seasonal=False)
    row("c_icesat2", "C3", "C3_pass_footprints.gpkg (OSF median)", "per-pass medians of OSF; trend (absolute, no reference, no annual cycle)", (fA["rate"], fA["passes"]), (fT["rate"], fT["passes"]))
    SO, ST = diff_series(ORG, MIN, ms), diff_series(THO, MIN, ms)
    fA, fT = fit(SO, n_boot=0, seasonal=False), fit(ST, n_boot=0, seasonal=False)
    row("c_icesat2", "C4", "C3_pass_footprints.gpkg (OSF - MSF)", "per-pass OSF minus MSF on the same pass and DEM; trend without annual cycle", (fA["rate"], fA["passes"]), (fT["rate"], fT["passes"]))
    fA, fT = fit(SO, n_boot=0), fit(ST, n_boot=0)
    row("c_icesat2", "C5", "C3_pass_footprints.gpkg (OSF - MSF)", "with annual sinusoid = Table 2 (rate; SE in note)", (fA["rate"], fA["passes"]), (fT["rate"], fT["passes"]),
        note=f"SE {fA['se']:.1f} / {fT['se']:.1f}")
    I3 = T["icesat2_rates"]; eq((fA["rate"], fA["se"]), (I3["relative to mineral-soil farmland"]["Organic-Soil farmland"]["rate"], I3["relative to mineral-soil farmland"]["Organic-Soil farmland"]["se"]), "ICESat-2 OSF rate, SE")
    eq((fT["rate"], fT["se"]), (I3["Torehape Organic-Soil farmland"]["2018-2026"]["rate"], I3["Torehape Organic-Soil farmland"]["2018-2026"]["se"]), "ICESat-2 Torehape rate, SE")
    # per-pass footprints (convex hull of the pass's OSF and MSF segments) with the per-pass values; and the series as CSV
    rows = []
    for (ps, cl), g in pd.concat([ORG.assign(k="OSF"), MIN.assign(k="MSF")]).groupby(["pass", "col"]):
        o_, n_ = g[g.k == "OSF"], g[g.k == "MSF"]; t_ = THO[(THO["pass"] == ps) & (THO.col == cl)]
        rows.append(dict(pass_=ps, dem=cl, t=round(float(g.t.mean()), 4), n_OSF=len(o_), med_OSF_m=float(o_.r.median()) if len(o_) else None, n_MSF=len(n_), med_MSF_m=float(n_.r.median()) if len(n_) else None,
                         n_Torehape=len(t_), med_Torehape_m=float(t_.r.median()) if len(t_) else None,
                         geometry=__import__("shapely").geometry.MultiPoint(np.column_stack([g.X.values, g.Y.values])).convex_hull))
    PF = gpd.GeoDataFrame(rows, crs=2193)
    PF["OSF_minus_MSF_m"] = np.where((PF.n_OSF >= ms) & (PF.n_MSF >= ms), PF.med_OSF_m - PF.med_MSF_m, np.nan)
    PF["Torehape_minus_MSF_m"] = np.where((PF.n_Torehape >= ms) & (PF.n_MSF >= ms), PF.med_Torehape_m - PF.med_MSF_m, np.nan)
    PF.to_file(f"{V}/c_icesat2/C3_pass_footprints.gpkg"); PF.drop(columns="geometry").to_csv(f"{V}/c_icesat2/C3_pass_series.csv", index=False)
    # hexagons (step 6; Figure 3c): all hexagons of the grid with the reason for no value; map values at OSF/Torehape
    from steps.s06_compare import hex_grid
    hx = hex_grid(cfg); hid = rasterize([(g, int(k)) for g, k in zip(hx.geometry, hx.hid)], out_shape=sh, transform=tf, fill=-1, dtype="int32"); inn = hid >= 0
    hx["farm_share"] = (np.bincount(hid[inn & FARM], minlength=len(hx)) / np.maximum(np.bincount(hid[inn], minlength=len(hx)), 1))[hx.hid.values]
    H3 = gpd.read_file(f"{OUT}/maps/hex_3km.gpkg"); hx = hx.merge(pd.DataFrame(H3.drop(columns="geometry"))[["hid", "rate", "se", "n_pass", "organic_frac"]], on="hid", how="left")
    hx["status"] = np.where(hx.rate.notna(), "rate", np.where(~(hx.x.between(a["xmin"], a["xmax"]) & hx.y.between(a["ymin"], a["ymax"])), "centre outside study area",
                            np.where(hx.farm_share < cfg["hexagons"]["min_farm_share"], "farmland < 25%", "fewer than 8 passes")))
    hx.to_file(f"{V}/c_icesat2/C6_hexagons_all.gpkg")
    HV = hid >= 0; hr = np.full(sh, np.nan, np.float32); mp = dict(zip(hx.hid, hx.rate)); hr[HV] = pd.Series(hid[HV]).map(mp).values
    row("c_icesat2", "C7", "hex_3km.gpkg (Figure 3c)", "3 km hexagon rates, sampled at the 30 m OSF / repeat-site cells (map value; not used in Table 2)", med(hr, OSF), med(hr, SITE))
    # the segment layer (all step 2 segments in the study rectangle, with stage and role)
    keep_cols = ["X", "Y", "t", "pass", "col", "H", "L", "S", "r", "wc", "peat", "near_peat", "torehape", "stage", "role"]
    gpd.GeoDataFrame(df[keep_cols], geometry=gpd.points_from_xy(df.X, df.Y), crs=2193).to_file(f"{V}/c_icesat2/C1_segments.gpkg", driver="GPKG")
    print("wrote segments", len(df), flush=True)

# ---------------------------------------------------------------- (d) repeat LiDAR (step 4)
if not ONLY or "d" in ONLY:
    rl = cfg["repeat_lidar"]; R4 = f"{WORK}/repeat"
    dh = read(f"{R4}/repeat_dh_30m.tif")[0]; rate = read(f"{R4}/repeat_rate_30m.tif")[0]; t1 = read(f"{R4}/capture_earlier_30m.tif")[0]; t2 = read(f"{R4}/capture_later_30m.tif")[0]
    assert dh.shape == sh; dt = t2 - t1; wr(f"{V}/d_repeat/D4_interval_years_30m.tif", dt, tf)
    # D1: 10 m differences (the input of the 30 m medians), as lib/repeat.diff_grid
    if not os.path.exists(f"{V}/d_repeat/D1_dh_10m.tif"):
        import lib.repeat as LR
        src = open(LR.__file__, encoding="utf-8").read().replace("    return med.astype(np.float32), from_origin(a[\"xmin\"], a[\"ymax\"], RES, RES)",
                                                                   "    return med.astype(np.float32), from_origin(a[\"xmin\"], a[\"ymax\"], RES, RES), D, tf8")
        ns = {}; exec(compile(src, LR.__file__, "exec"), ns)
        med30, _, D10, tf10 = ns["diff_grid"](cfg, *cfg["lidar"]["repeat_pair"], cfg["lidar"]["resolutions_m"]["repeat"], rl["cell_m"])
        assert np.allclose(med30, dh, equal_nan=True), "10 m differences do not give repeat_dh_30m.tif"; wr(f"{V}/d_repeat/D1_dh_10m.tif", D10, tf10, res=10.0); del D10
    dtc = rl["interval_collection_yr"]; r0 = dh / dtc * 1000
    wr(f"{V}/d_repeat/D2_rate_collection_interval_30m.tif", r0, tf)
    row("d_repeat", "D2", "D2_rate_collection_interval_30m.tif", f"30 m median dh / one interval ({dtc} yr), all cells on Organic Soils", (None, 0), med(np.where(np.abs(dh) < 1, r0, np.nan), THc))
    row("d_repeat", "D5", "repeat_rate_30m.tif", "dh / interval from capture dates (cells without dates: collection interval)", (None, 0), med(np.where(np.abs(dh) < 1, rate, np.nan), THc))
    with rasterio.open(f"{RAW}/worldcover/ESA_WorldCover_10m_2021_v200_S39E174_Map.tif") as w:
        win = rasterio.windows.from_bounds(175.2, -37.6, 175.8, -37.0, w.transform).round_offsets().round_lengths(); s_ = w.read(1, window=win); wt = w.window_transform(win)
    fa = np.zeros(sh, np.float32)
    reproject(np.isin(s_, m["worldcover_farmland"]).astype(np.float32), fa, src_transform=wt, src_crs="EPSG:4326", dst_transform=tf, dst_crs="EPSG:2193", resampling=Resampling.average)
    og = gpd.read_file(f"{RAW}/soils/smap_organic_waikato.shp").to_crs(2193)
    peat = ~geometry_mask(og.geometry, sh, tf); nr = ~geometry_mask(og.geometry.buffer(m["buffer_m"]), sh, tf)
    ok = np.isfinite(dh) & (fa > rl["farm_fraction_min"]) & (slope < m["slope_max_deg"]) & (np.abs(dh) < 1) & np.isfinite(dt) & (dt > 4); MINr = ok & ~nr
    FL = {"Feb 2015": t1 < 2016, "Dec 2017": (t1 > 2017.5) & (t1 < rl["flight_split_yr"]), "Mar 2018": t1 >= rl["flight_split_yr"]}
    fl = np.zeros(sh, np.uint8)
    for i, c in enumerate(FL.values(), 1): fl[ok & c] = i
    wr(f"{V}/d_repeat/D6_flight_of_valid_cells_30m.tif", fl, tf, dtype="uint8", nodata=0)   # 1 Feb 2015, 2 Dec 2017, 3 Mar 2018 (valid farmland cells)
    wr(f"{V}/d_repeat/D7_msf_reference_cells_30m.tif", np.where(MINr, fl, 0), tf, dtype="uint8", nodata=0)
    tm = ok & peat & TB & (fl > 0)
    eq(int(tm.sum()), int(SITE.sum()), "repeat-site cells (sites_30m.tif)")
    row("d_repeat", "D6", "D6_flight_of_valid_cells_30m.tif", "valid farmland cells (WorldCover > 90%, slope < 3 deg, |dh| < 1 m, dated, interval > 4 yr); absolute", (None, 0), med(rate, tm))
    rg = float(np.median(rate[MINr & (fl > 0)]))
    row("d_repeat", "D7", "D7_msf_reference_cells_30m.tif", f"minus one reference: median of MSF of all flights pooled ({rg:+.1f} mm/yr)", (None, 0), med(rate - rg, tm))
    rref = np.full(sh, np.nan, np.float32)
    for i, (f_, c) in enumerate(FL.items(), 1): rref[c] = float(np.median(rate[MINr & c]))
    wr(f"{V}/d_repeat/D8_flight_reference_30m.tif", np.where(ok, rref, np.nan), tf)
    rr = np.where(ok & np.isfinite(rref), rate - rref, np.nan); wr(f"{V}/d_repeat/D9_rel_same_flight_30m.tif", rr, tf)
    o_ = med(rr, SITE); row("d_repeat", "D9", "D9_rel_same_flight_30m.tif", "minus MSF of the cell's own flight = Table 2", (None, 0), o_)
    eq(o_[0], T["repeat_lidar"]["same campaign"]["Torehape"]["rate"], "repeat LiDAR Torehape")
    M = blocks240(rr, cfg); assert np.allclose(M, read(f"{OUT}/maps/repeat_rel_240m.tif")[0], equal_nan=True, atol=1e-3)
    M30 = np.full(sh, np.nan, np.float32); M30[:M.shape[0] * 8, :M.shape[1] * 8] = np.repeat(np.repeat(M, 8, 0), 8, 1)
    row("d_repeat", "D11", "repeat_rel_240m.tif (Figure 3d)", "240 m medians, sampled at the same 30 m cells (map value; not used in Table 2)", (None, 0), med(M30, SITE))

# ---------------------------------------------------------------- table
p = f"{V}/table2_by_stage.csv"; new = pd.DataFrame(ROWS)
if ONLY and os.path.exists(p):
    old = pd.read_csv(p); new = pd.concat([old[~old.chain.isin(new.chain.unique())], new])
new = new.sort_values(["chain"], kind="stable"); new.to_csv(p, index=False, encoding="utf-8-sig")
json.dump(new.to_dict("records"), open(p.replace(".csv", ".json"), "w"), indent=1, default=str); print("wrote", p)
