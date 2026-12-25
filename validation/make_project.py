"""Builds outputs/waikato_validation.qgz: one layer per box of the detailed flowchart (validation/flowcharts.py), named by box ID with the
Table 2 values at that stage (outputs/validation/table2_by_stage.csv). Groups: M common, a LiDAR - Copernicus, b InSAR, c ICESat-2,
d repeat LiDAR. All layers start hidden except the Organic Soils outlines and hillshade.
Run from the repository root: C:\\OSGeo4W\\bin\\python-qgis-ltr.bat validation/make_project.py"""
import csv, os
from qgis.core import (QgsApplication, QgsProject, QgsVectorLayer, QgsRasterLayer, QgsFillSymbol, QgsMarkerSymbol, QgsSingleBandGrayRenderer,
                       QgsContrastEnhancement, QgsColorRampShader, QgsRasterShader, QgsSingleBandPseudoColorRenderer, QgsGraduatedSymbolRenderer,
                       QgsRendererRange, QgsCoordinateReferenceSystem, QgsCategorizedSymbolRenderer, QgsRendererCategory, QgsPalettedRasterRenderer)
from qgis.PyQt.QtGui import QColor

R = os.path.abspath("."); OUT = f"{R}/outputs"; V = f"{OUT}/validation"; W = f"{R}/data/work"; G30 = f"{W}/grid30"; M = f"{OUT}/maps"
BREAKS = [(-1e9, -40, "#08306b", "≤ −40"), (-40, -30, "#1f5aa6", "−40 to −30"), (-30, -20, "#2a78d6", "−30 to −20"), (-20, -10, "#6fa6e8", "−20 to −10"),
          (-10, -5, "#b5d2f4", "−10 to −5"), (-5, 5, "#efeee9", "−5 to +5"), (5, 10, "#f5c4c3", "+5 to +10"), (10, 20, "#e8807f", "+10 to +20"), (20, 1e9, "#b22b2b", "> +20")]
VAL = {r["box"]: r for r in csv.DictReader(open(f"{V}/table2_by_stage.csv", encoding="utf-8-sig"))}
app = QgsApplication([], False); app.initQgis(); P = QgsProject.instance(); P.setCrs(QgsCoordinateReferenceSystem("EPSG:2193")); root = P.layerTreeRoot()
GROUPS = {}


def nm(box, title):
    r = VAL.get(box)
    if not r: return f"{box} {title}"
    f = lambda x: "–" if x in ("", None) else f"{float(x):+.1f}".replace("-", "−")
    return f"{box} {title} | OSF {f(r['OSF'])}, Torehape {f(r['Torehape'])}"


def add(L, group, visible=False):
    assert L.isValid(), L.source()
    P.addMapLayer(L, False); g = GROUPS.get(group) or GROUPS.setdefault(group, root.addGroup(group)); node = g.addLayer(L); node.setItemVisibilityChecked(visible); return L


def rate(box, title, path, group, rng=None):
    L = QgsRasterLayer(path, nm(box, title)); fcn = QgsColorRampShader(); fcn.setColorRampType(QgsColorRampShader.Discrete)
    fcn.setColorRampItemList([QgsColorRampShader.ColorRampItem(hi if hi < 1e8 else float("inf"), QColor(c), lab) for lo, hi, c, lab in BREAKS])
    sh = QgsRasterShader(); sh.setRasterShaderFunction(fcn); L.setRenderer(QgsSingleBandPseudoColorRenderer(L.dataProvider(), 1, sh)); return add(L, group)


def ramp(box, title, path, group, lo, hi, c0="#f7fbff", c1="#08306b"):
    L = QgsRasterLayer(path, nm(box, title)); fcn = QgsColorRampShader(lo, hi); fcn.setColorRampType(QgsColorRampShader.Interpolated)
    fcn.setColorRampItemList([QgsColorRampShader.ColorRampItem(lo, QColor(c0), f"{lo:g}"), QgsColorRampShader.ColorRampItem(hi, QColor(c1), f"{hi:g}")])
    sh = QgsRasterShader(); sh.setRasterShaderFunction(fcn); L.setRenderer(QgsSingleBandPseudoColorRenderer(L.dataProvider(), 1, sh)); return add(L, group)


def classes(box, title, path, group, items):
    L = QgsRasterLayer(path, nm(box, title))
    L.setRenderer(QgsPalettedRasterRenderer(L.dataProvider(), 1, [QgsPalettedRasterRenderer.Class(v, QColor(c), lab) for v, c, lab in items])); return add(L, group)


def cat_vec(box, title, path, field, items, group, subset=None, point=False, layer=None):
    L = QgsVectorLayer(path + (f"|layername={layer}" if layer else ""), nm(box, title), "ogr")
    if subset: L.setSubsetString(subset)
    mk = (lambda c: QgsMarkerSymbol.createSimple({"name": "circle", "color": c, "size": "0.9", "outline_style": "no"})) if point else \
         (lambda c: QgsFillSymbol.createSimple({"color": c, "outline_color": "#555555", "outline_width": "0.1"}))
    L.setRenderer(QgsCategorizedSymbolRenderer(field, [QgsRendererCategory(v, mk(c), v) for v, c in items])); return add(L, group)


def grad_vec(box, title, path, expr, group, subset=None, alpha=255):
    L = QgsVectorLayer(path, nm(box, title), "ogr")
    if subset: L.setSubsetString(subset)
    rr = []
    for lo, hi, c, lab in BREAKS:
        q = QColor(c); q.setAlpha(alpha); s = QgsFillSymbol.createSimple({"color": q.name(QColor.HexArgb) if alpha < 255 else c, "outline_color": "#444444", "outline_width": "0.15"}); s.setColor(q)
        rr.append(QgsRendererRange(lo, hi, s, lab))
    L.setRenderer(QgsGraduatedSymbolRenderer(expr, rr)); return add(L, group)


# ---------------------------------------------------------------- M common
GM = "M  Common layers"
o = add(QgsVectorLayer(f"{R}/data/raw/soils/smap_organic_waikato.shp", "M1 S-map Organic Soils", "ogr"), GM, True)
o.renderer().setSymbol(QgsFillSymbol.createSimple({"style": "no", "outline_color": "#000000", "outline_width": "0.3"}))
t = add(QgsVectorLayer(f"{V}/common/M9_torehape_body.gpkg", "M9 Torehape Organic Soil body", "ogr"), GM, True)
t.renderer().setSymbol(QgsFillSymbol.createSimple({"style": "no", "outline_color": "#c2185b", "outline_width": "0.6"}))
sq = add(QgsVectorLayer(f"{V}/common/M11_squares_10km.gpkg", "M11 10 km squares (block bootstrap)", "ogr"), GM)
sq.renderer().setSymbol(QgsFillSymbol.createSimple({"style": "no", "outline_color": "#888888", "outline_width": "0.2", "outline_style": "dash"}))
classes("M10", "Torehape repeat-site cells (Table 2 row, maps)", f"{W}/repeat/sites_30m.tif", GM, [(1, "#c2185b", "Torehape site cell")])
classes("M6", "Farmland cells (1 in 500 m buffer, 2 OSF, 3 MSF)", f"{V}/common/M6_farmland_cells_30m.tif", GM,
        [(1, "#d9d9d9", "farmland, 500 m buffer"), (2, "#8c510a", "OSF"), (3, "#5ab4ac", "MSF (reference)")])
classes("M3", "Organic Soils + 500 m buffer", f"{G30}/near_organic.tif", GM, [(1, "#fdd49e", "within 500 m")])
classes("M2", "Organic Soils, 30 m", f"{G30}/organic.tif", GM, [(1, "#8c510a", "Organic Soils")])
ramp("M4", "WorldCover farmland fraction", f"{G30}/farmfrac.tif", GM, 0, 1, "#ffffff", "#238b45")
ramp("M5", "Slope (Copernicus), degrees", f"{G30}/slope_deg.tif", GM, 0, 10, "#ffffff", "#7f2704")
# ---------------------------------------------------------------- a LiDAR - Copernicus
GA = "a  LiDAR − Copernicus (Figure 3a)"
rate("A9", "Figure 3a, 240 m", f"{M}/lidcop_rel_240m.tif", GA)
rate("A8", "OSF and site cells, relative = Table 2", f"{V}/a_lidcop/A8_rel_OSF_and_site_30m.tif", GA)
rate("A8", "Relative rate, all farmland (lidcop_rel)", f"{G30}/lidcop_rel.tif", GA)
rate("A7", "Local MSF reference", f"{V}/a_lidcop/A7_local_reference_30m.tif", GA)
rate("A6", "Minus one regional reference", f"{V}/a_lidcop/A6_rel_regional_30m.tif", GA)
rate("A5", "Rate, raw (A5b = this layer on M6 = 2)", f"{G30}/lidcop_rate.tif", GA)
classes("A4", "LiDAR pair used", f"{V}/a_lidcop/A4_pair_used_30m.tif", GA, [(1, "#fdae6b", "2021 LiDAR"), (2, "#e6550d", "2024 LiDAR")])
ramp("A3", "Copernicus GLO-30, NZVD2016 (m)", f"{G30}/cop30_nzvd2016.tif", GA, 0, 100, "#000000", "#ffffff")
ramp("A1", "LiDAR 2024, 30 m (m)", f"{G30}/dem30_waikato_2024.tif", GA, 0, 100, "#000000", "#ffffff")
ramp("A1", "LiDAR 2021, 30 m (m)", f"{G30}/dem30_waikato_2021.tif", GA, 0, 100, "#000000", "#ffffff")
# ---------------------------------------------------------------- b InSAR
GB = "b  InSAR (Figure 3b)"
rate("B8", "Figure 3b, 240 m", f"{M}/insar_rel_240m.tif", GB)
rate("B7", "OSF and site cells, relative = Table 2", f"{V}/b_insar/B7_rel_OSF_and_site_30m.tif", GB)
rate("B7", "Relative rate, all farmland (insar_rel)", f"{G30}/insar_rel.tif", GB)
rate("B6", "Local MSF reference", f"{V}/b_insar/B6_local_reference_30m.tif", GB)
rate("B5", "Minus one regional reference", f"{V}/b_insar/B5_rel_regional_30m.tif", GB)
rate("B4", "Vertical rate, 30 m (B4b = this layer on M6 = 2)", f"{G30}/insar_up.tif", GB)
rate("B3", "Vertical rate, native grid (EPSG:4326)", f"{W}/insar/vel_up.tif", GB)
ramp("B2", "Up component of the look vector", f"{V}/b_insar/B2_up_component_native.tif", GB, 0.7, 0.85)
rate("B1", "Line-of-sight velocity, 30 m", f"{V}/b_insar/B1_los_velocity_30m.tif", GB)
rate("B1", "Line-of-sight velocity, native", f"{V}/b_insar/B1_los_velocity_native.tif", GB)
# ---------------------------------------------------------------- c ICESat-2
GC = "c  ICESat-2 (Figure 3c)"
grad_vec("C7", "Figure 3c, 3 km hexagons", f"{M}/hex_3km.gpkg", "rate", GC, '"rate" IS NOT NULL')
cat_vec("C6", "Hexagon grid, status", f"{V}/c_icesat2/C6_hexagons_all.gpkg", "status",
        [("rate", "#9ecae1"), ("farmland < 25%", "#fdd0a2"), ("fewer than 8 passes", "#fc9272"), ("centre outside study area", "#eeeeee")], GC)
grad_vec("C5", "Per-pass Torehape − MSF (cm; C5 = Table 2 trend)", f"{V}/c_icesat2/C3_pass_footprints.gpkg", '"Torehape_minus_MSF_m" * 100', GC, '"Torehape_minus_MSF_m" IS NOT NULL', 90)
grad_vec("C4", "Per-pass OSF − MSF (cm)", f"{V}/c_icesat2/C3_pass_footprints.gpkg", '"OSF_minus_MSF_m" * 100', GC, '"OSF_minus_MSF_m" IS NOT NULL', 90)
grad_vec("C3", "Per-pass OSF median residual (cm)", f"{V}/c_icesat2/C3_pass_footprints.gpkg", '"med_OSF_m" * 100', GC, '"med_OSF_m" IS NOT NULL', 90)
cat_vec("C2", "Screened segments by role", f"{V}/c_icesat2/C1_segments.gpkg", "role",
        [("OSF, Torehape", "#c2185b"), ("OSF", "#8c510a"), ("MSF (reference)", "#01665e"), ("farmland, other", "#bdbdbd"), ("built-up", "#525252"), ("natural wetland", "#6baed6")],
        GC, "\"stage\" = 'kept'", True)
cat_vec("C1", "All segments by screening stage", f"{V}/c_icesat2/C1_segments.gpkg", "stage",
        [("kept", "#1a9850"), ("no LiDAR height", "#bdbdbd"), ("LiDAR slope >= 2 deg", "#fdae61"), ("residual > 0.5 m from its pass median", "#d73027"),
         ("not pure farmland, built-up or wetland", "#abd9e9")], GC, None, True)
# ---------------------------------------------------------------- d repeat LiDAR
GD = "d  Repeat LiDAR (Figure 3d)"
rate("D11", "Figure 3d, 240 m", f"{M}/repeat_rel_240m.tif", GD)
rate("D9", "Relative to MSF of the same flight = Table 2", f"{V}/d_repeat/D9_rel_same_flight_30m.tif", GD)
rate("D8", "MSF reference of each flight", f"{V}/d_repeat/D8_flight_reference_30m.tif", GD)
classes("D7", "MSF reference cells by flight (pooled value in name)", f"{V}/d_repeat/D7_msf_reference_cells_30m.tif", GD,
        [(1, "#1b9e77", "Feb 2015"), (2, "#d95f02", "Dec 2017"), (3, "#7570b3", "Mar 2018")])
classes("D6", "Valid farmland cells by flight", f"{V}/d_repeat/D6_flight_of_valid_cells_30m.tif", GD,
        [(1, "#1b9e77", "Feb 2015"), (2, "#d95f02", "Dec 2017"), (3, "#7570b3", "Mar 2018")])
rate("D5", "Rate from capture dates", f"{W}/repeat/repeat_rate_30m.tif", GD)
ramp("D4", "Interval (years)", f"{V}/d_repeat/D4_interval_years_30m.tif", GD, 5, 10, "#ffffcc", "#253494")
ramp("D3", "Capture date, 2024 survey", f"{W}/repeat/capture_later_30m.tif", GD, 2023.9, 2024.4, "#ffffcc", "#253494")
ramp("D3", "Capture date, earlier survey", f"{W}/repeat/capture_earlier_30m.tif", GD, 2015.0, 2018.3, "#ffffcc", "#253494")
rate("D2", "Δh / 7.24 yr, 30 m", f"{V}/d_repeat/D2_rate_collection_interval_30m.tif", GD)
ramp("D2", "Δh 30 m median (m)", f"{W}/repeat/repeat_dh_30m.tif", GD, -0.5, 0.5, "#b2182b", "#2166ac")
ramp("D1", "Δh 10 m (m)", f"{V}/d_repeat/D1_dh_10m.tif", GD, -0.5, 0.5, "#b2182b", "#2166ac")
# ---------------------------------------------------------------- base
hs = QgsRasterLayer(f"{M}/hillshade_cop30.tif", "Hillshade (Copernicus GLO-30)"); r = QgsSingleBandGrayRenderer(hs.dataProvider(), 1)
ce = QgsContrastEnhancement(hs.dataProvider().dataType(1)); ce.setContrastEnhancementAlgorithm(QgsContrastEnhancement.StretchToMinimumMaximum); ce.setMinimumValue(0); ce.setMaximumValue(255)
r.setContrastEnhancement(ce); hs.setRenderer(r); hs.setOpacity(0.55); add(hs, "Base", True)
for g in GROUPS.values(): g.setExpanded(False)
P.writeEntryBool("Paths", "/Absolute", False)
assert P.write(f"{OUT}/waikato_validation.qgz"); print("wrote", f"{OUT}/waikato_validation.qgz", len(P.mapLayers()), "layers")
