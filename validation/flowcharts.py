"""Flowcharts of Table 2 and Figure 3 (paper v126): (1) Methods version, one column per Table 2 column / Figure 3 panel;
(2) detailed version for validation: each box is one layer of outputs/waikato_validation.qgz (box ID = layer prefix), with the Table 2 values
at that stage (outputs/validation/table2_by_stage.csv, from validation/make_layers.py).
Run from the repository root: py -3 validation/flowcharts.py"""
import re, textwrap, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

V = "outputs/validation"; INK, INK2 = "#1d1d1d", "#5a5a5a"
COL = {"a": "#b8742a", "b": "#2f6f9f", "c": "#2e7d4f", "d": "#7b4a8c", "m": "#6b6b6b"}
BANNED = re.compile(r"read|fit", re.I)
plt.rcParams.update({"font.family": "DejaVu Sans"})


def lines(text, width):
    out = []
    for para in text.split("\n"): out += textwrap.wrap(para, width) or [""]
    return out


def draw(ax, x, y, w, boxes, c, fs, lh, width, gap):
    """Boxes top-down from y; each box: (title, body, kind, value). Returns the bottom y."""
    prev = None
    for title, body, kind, val in boxes:
        L = lines(body, width); nv = 1 if val else 0; h = (1.5 + 0.9 * len(L) + nv * 1.0) * lh + 0.35 * lh
        fc = {"final": "#fbf3d5", "figure": "#eef2f7", "input": "#f5f5f2"}.get(kind, "white")
        ax.add_patch(FancyBboxPatch((x, y - h), w, h, boxstyle="round,pad=0,rounding_size=0.6", fc=fc, ec=c, lw=2.0 if kind in ("final", "figure") else 1.0))
        ax.text(x + 0.8, y - 0.45 * lh, title, ha="left", va="top", fontsize=fs, fontweight="bold", color=c)
        ax.text(x + 0.8, y - 1.5 * lh, "\n".join(L), ha="left", va="top", fontsize=fs * 0.92, color=INK, linespacing=1.18)
        if val: ax.text(x + 0.8, y - (1.5 + 0.9 * len(L)) * lh - 0.1 * lh, val, ha="left", va="top", fontsize=fs * 0.92, color=INK, fontweight="bold", family="DejaVu Sans Mono")
        if prev is not None: ax.add_patch(FancyArrowPatch((x + w / 2, prev), (x + w / 2, y), arrowstyle="-|>", mutation_scale=9, color=INK2, lw=0.9))
        prev = y - h; y = prev - gap
    return prev


def figure(cols, top, fname, W_, H_, fs, lh, width, title, foot):
    allt = title + foot + "".join(t + b + (v or "") for _, _, bx in cols for t, b, k, v in bx) + "".join(h for h, _, _ in cols)
    bad = BANNED.findall(allt); assert not bad, f"banned words: {bad}"
    fig = plt.figure(figsize=(W_, H_)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 100 * H_ / W_); ax.axis("off")
    Y = 100 * H_ / W_; ax.text(1.5, Y - 1.2, title, ha="left", va="top", fontsize=fs * 1.35, fontweight="bold", color=INK)
    y0 = Y - 4.2
    if top:
        th, tb, tv = top; L = lines(tb, int(width * 4.1)); h = (1.3 + len(L)) * lh + 0.5 * lh
        ax.add_patch(FancyBboxPatch((1.5, y0 - h), 97, h, boxstyle="round,pad=0,rounding_size=0.6", fc="#f5f5f2", ec=COL["m"], lw=1.0))
        ax.text(2.3, y0 - 0.45 * lh, th, ha="left", va="top", fontsize=fs, fontweight="bold", color=COL["m"])
        ax.text(2.3, y0 - 1.5 * lh, "\n".join(L), ha="left", va="top", fontsize=fs * 0.92, color=INK, linespacing=1.18); y0 -= h + 2.2
    w = 23.2; bottoms = []
    for i, (head, c, bx) in enumerate(cols):
        x = 1.5 + i * (w + 1.4); ax.text(x + w / 2, y0, head, ha="center", va="top", fontsize=fs * 1.1, fontweight="bold", color=c)
        bottoms.append(draw(ax, x, y0 - 2.2 * lh - 0.6, w, bx, c, fs, lh, width, 1.6))
    ax.text(1.5, min(bottoms) - 1.2, foot, ha="left", va="top", fontsize=fs * 0.85, color=INK2, wrap=True)
    for e in ("png", "pdf"): fig.savefig(f"{fname}.{e}", dpi=300 if e == "png" else None, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig); print("wrote", fname)


# ---------------------------------------------------------------- (1) Methods version
U = "mm/yr"
MSFD = "Farmland cell: WorldCover farmland ≥ 90% and slope < 3°. OSF: farmland on S-map Organic Soils. MSF (reference): farmland more than 500 m outside Organic Soils."
A = [("1  LiDAR DEMs", "LINZ 1 m DEMs, Waikato 2021 and 2024; block means on the 30 m grid (NZTM 2000, NZVD2016)", "input", None),
     ("2  Copernicus GLO-30", "2011–15 (nominal 2013.0); EGM2008 to NZVD2016; bilinear to the 30 m grid", "input", None),
     ("3  Rate", "(LiDAR − Copernicus) / interval; 2024 LiDAR where present (11.2 yr), else 2021 (8.2 yr)", "", None),
     ("4  Local reference", "Farmland cells minus the mean of MSF within ±3 km (±6 or ±10 km where fewer than 30 cells)", "", None),
     ("Table 2", "OSF: median of cells; 95% CI from 10 km block bootstrap (300 resamples). Torehape: median of the repeat-LiDAR site cells", "final", None),
     ("Figure 3a", "Median of each 8 × 8 block of 30 m cells (240 m), at least 25% valid", "figure", None)]
B = [("1  Interferograms", "LiCSAR, Sentinel-1 track 73 descending, Jul 2018 – Jun 2022", "input", None),
     ("2  LiCSBAS", "Steps 1–13; line-of-sight velocity; no phase-bias correction; no noise mask", "", None),
     ("3  Vertical rate", "Line-of-sight velocity / up component of the look vector; bilinear to the 30 m grid", "", None),
     ("4  Local reference", "Farmland cells minus the mean of MSF within ±3 km (as LiDAR − Copernicus)", "", None),
     ("Table 2", "OSF: median of cells; 95% CI from 10 km block bootstrap. Torehape: median of the repeat-LiDAR site cells", "final", None),
     ("Figure 3b", "240 m medians (as Figure 3a)", "figure", None)]
C = [("1  Segments", "ATL06-SR (SlideRule), 20 m segments every 10 m, Oct 2018 – Sep 2026; heights to NZVD2016", "input", None),
     ("2  Residuals", "ICESat-2 − LiDAR (2024, else 2021); LiDAR slope < 2°; within 0.5 m of the median of the pass", "", None),
     ("3  Land classes", "Pure farmland (WorldCover 3 × 3 window); S-map soil order; OSF and MSF segments", "", None),
     ("4  Per-pass differences", "Median OSF − median MSF on the same pass and DEM (≥ 10 segments each)", "", None),
     ("Table 2", "Least-squares trend with one constant per DEM and an annual sinusoid (≥ 8 passes); rate ± SE. Torehape: OSF segments of the Torehape body", "final", None),
     ("Figure 3c", "3 km hexagons: farmland segments minus MSF within ±10 km on the same passes; regional annual cycle removed; trend", "figure", None)]
D = [("1  Height differences", "LiDAR DEMs Huntly 2015–19 and Waikato 2024; 10 m differences; median of each 30 m cell", "input", None),
     ("2  Rate", "Capture date of each cell from the GPS time of the laser returns; Δh / interval", "", None),
     ("3  Valid cells", "Farmland cells with |Δh| < 1 m and interval > 4 yr", "", None),
     ("4  Same-flight reference", "Each cell minus the median of MSF of its own flight of the earlier survey (Feb 2015, Dec 2017, Mar 2018)", "", None),
     ("Table 2", "Torehape: median of the OSF cells of the Torehape body; no ICESat-2 data", "final", None),
     ("Figure 3d", "240 m medians (as Figure 3a)", "figure", None)]
CM = [("a  LiDAR − Copernicus", COL["a"], A), ("b  InSAR", COL["b"], B), ("c  ICESat-2", COL["c"], C), ("d  Repeat LiDAR", COL["d"], D)]
figure(CM, ("Land classes (all methods)", MSFD, None), f"{V}/flowchart_methods", 13.0, 8.0, 8.6, 1.33, 40,
       "Construction of Table 2 and Figure 3", "Column order of Table 2: ICESat-2 (Figure 3c), InSAR (3b), LiDAR − Copernicus (3a), repeat LiDAR (3d). Rates in mm/yr, relative to MSF.")

# ---------------------------------------------------------------- (2) detailed version (validation)
S = pd.read_csv(f"{V}/table2_by_stage.csv", encoding="utf-8-sig"); S = S.set_index("box")
def vv(b):
    if b not in S.index: return None
    r = S.loc[b]; f = lambda x: "  –  " if pd.isna(x) else f"{x:+.1f}".replace("-", "−")
    return f"OSF {f(r.OSF)} | Torehape {f(r.Torehape)}" + (f"  ({r.note})" if isinstance(r.note, str) and r.note else "")
def X(b, title, body, kind=""): return (f"{b}  {title}", body, kind, vv(b))
A2 = [X("A1", "LiDAR DEMs, 30 m", "dem30_waikato_2021.tif, dem30_waikato_2024.tif\nstep 1: block means of LINZ 1 m tiles", "input"),
      X("A3", "Copernicus, NZVD2016", "cop30_nzvd2016.tif\nstep 1: EGM2008 → NZVD2016; bilinear to 30 m", "input"),
      X("A4", "LiDAR pair used", "A4_pair_used_30m.tif (2 = 2024, 1 = 2021)"),
      X("A5", "Rate, raw", "lidcop_rate.tif — all cells on Organic Soils (M2), |rate| < 400; no reference"),
      X("A5b", "Rate, farmland cells", "lidcop_rate.tif within M6 = 2 (OSF); no reference"),
      X("A6", "One regional reference", "A6_rel_regional_30m.tif — minus median of all MSF cells (M6 = 3)"),
      X("A7", "Local reference", "A7_local_reference_30m.tif — mean of MSF within ±3 km (±6, ±10 km where < 30 cells)"),
      X("A8", "Relative rate = Table 2", "lidcop_rel.tif; A8_rel_OSF_and_site_30m.tif — median of OSF cells; Torehape: M10 cells; CI: M11 squares", "final"),
      X("A9", "Figure 3a, 240 m", "lidcop_rel_240m.tif — values at the same 30 m cells", "figure")]
B2 = [X("B1", "Line-of-sight velocity", "B1_los_velocity_native.tif, B1_los_velocity_30m.tif\nLiCSBAS steps 1–13 (vel)", "input"),
      X("B2", "Up component", "B2_up_component_native.tif (U.geo)", "input"),
      X("B3", "Vertical rate, native", "vel_up.tif (EPSG:4326) — vel / U"),
      X("B4", "Vertical rate, 30 m", "insar_up.tif — bilinear; all cells on Organic Soils; no reference"),
      X("B4b", "Farmland cells", "insar_up.tif within M6 = 2 (OSF); no reference"),
      X("B5", "One regional reference", "B5_rel_regional_30m.tif — minus median of all MSF cells"),
      X("B6", "Local reference", "B6_local_reference_30m.tif — as A7"),
      X("B7", "Relative rate = Table 2", "insar_rel.tif; B7_rel_OSF_and_site_30m.tif — as A8", "final"),
      X("B8", "Figure 3b, 240 m", "insar_rel_240m.tif — values at the same 30 m cells", "figure")]
C2 = [X("C1", "Segments, all", "C1_segments.gpkg (step 2) — residual H − L; segments on Organic Soils; trend of segments, no screening", "input"),
      X("C2", "Screened OSF segments", "C1_segments.gpkg: stage = kept, role = OSF — slope < 2°, 0.5 m outlier test, pure farmland"),
      X("C3", "Per-pass medians, absolute", "C3_pass_footprints.gpkg, C3_pass_series.csv: med_OSF_m — trend, no reference, no annual term"),
      X("C4", "Per-pass OSF − MSF", "C3_pass_footprints.gpkg: OSF_minus_MSF_m — trend without annual term"),
      X("C5", "With annual sinusoid = Table 2", "C3_pass_series.csv — one constant per DEM; rate ± SE; Torehape: Torehape_minus_MSF_m", "final"),
      X("C6", "Hexagon grid", "C6_hexagons_all.gpkg — status: rate, farmland < 25%, < 8 passes, outside"),
      X("C7", "Figure 3c, hexagons", "hex_3km.gpkg (rate) — values at the 30 m OSF / M10 cells", "figure")]
D2 = [X("D1", "10 m differences", "D1_dh_10m.tif — 2024 minus Huntly 2015–19 (1 m tiles decimated to 10 m)", "input"),
      X("D2", "30 m Δh, one interval", "repeat_dh_30m.tif; D2_rate_collection_interval_30m.tif — Δh / 7.24 yr; |Δh| < 1 m; Torehape body cells on Organic Soils"),
      X("D3", "Capture dates", "capture_earlier_30m.tif, capture_later_30m.tif — GPS time of laser returns", "input"),
      X("D5", "Rate, dated", "D4_interval_years_30m.tif; repeat_rate_30m.tif — Δh / own interval"),
      X("D6", "Valid farmland cells", "D6_flight_of_valid_cells_30m.tif (1 Feb 2015, 2 Dec 2017, 3 Mar 2018); absolute"),
      X("D7", "One pooled reference", "D7_msf_reference_cells_30m.tif — minus median MSF of all flights"),
      X("D9", "Same-flight reference = Table 2", "D8_flight_reference_30m.tif; D9_rel_same_flight_30m.tif — median at M10 cells", "final"),
      X("D11", "Figure 3d, 240 m", "repeat_rel_240m.tif — values at the same 30 m cells", "figure")]
MT = ("Common layers (group M)", "M1 smap_organic_waikato.shp · M2 organic.tif · M3 near_organic.tif (500 m buffer) · M4 farmfrac.tif · M5 slope_deg.tif · "
      "M6 M6_farmland_cells_30m.tif (1 farmland in buffer, 2 OSF, 3 MSF) · M9 M9_torehape_body.gpkg · M10 sites_30m.tif (Torehape repeat-site cells, Table 2 Torehape row for maps) · "
      "M11 M11_squares_10km.gpkg (block bootstrap). Values: median (maps) or trend (ICESat-2), mm/yr; Torehape before the final stage = all cells/segments of the body on Organic Soils.", None)
CD = [("a  LiDAR − Copernicus (Fig 3a)", COL["a"], A2), ("b  InSAR (Fig 3b)", COL["b"], B2), ("c  ICESat-2 (Fig 3c)", COL["c"], C2), ("d  Repeat LiDAR (Fig 3d)", COL["d"], D2)]
figure(CD, MT, f"{V}/flowchart_detailed", 15.0, 11.6, 8.0, 1.12, 50, "Table 2 and Figure 3: layers of the validation project (outputs/waikato_validation.qgz)",
       "Each box = a layer of the validation project (box ID = layer prefix). Bold line = Table 2 values at that stage. Final stages are asserted equal to the pipeline (validation/make_layers.py).")
