# -*- coding: utf-8 -*-
"""
Exports all thesis maps as PURE MAP FRAMES (without legend, title, north arrow)
for further processing in Affinity Publisher.

- Creates separate layouts "MAP_..." (your FIG_ and template layouts stay unchanged).
- Map frame, extent, graticule (20°) and graticule labels are set exactly,
  so that the images fit the Affinity files precisely.
- Colours/classes: classes.json (+ missing classes below in EXTRA).
- Export: PNG 300 dpi to 04_maps\\arcgis\\exports\\  (NOT to figures\\).

Requires ArcGIS Pro 3.0 or later.

RUN (ArcGIS Pro > View > Python window):
    exec(open(r"<repository folder>\\04_maps\\arcgis\\make_mapframes_for_affinity.py", encoding="utf-8").read())

FIRST RUN: INVENTAR = True  -> lists all layers and fields of the GeoPackage in the log.
           Then check/complete CONFIG below, set INVENTAR = False, and first
           test with NUR = ["Fig_R4_terrain_map"].

NUR (= "only") selects the maps to export; None = all maps.
"""
import arcpy, json, os, traceback, datetime, glob, csv

# ============================================================== SETTINGS
INVENTAR = False          # True: only list layers/fields, build nothing
NUR = ["Fig_R4_cluster_map"]  # None = all maps
BASEMAP = "GEBCO"         # "GEBCO" = own light GEBCO relief + land (no labels/credits)
                          # "Oceans" = Esri basemap as before (label layer is removed)
SBA_VEREINFACHEN = True   # Merge and smooth SBA boundaries for display
SBA_LINIEN = False        # SBA boundaries over richness, ES50 and cluster maps (too busy -> off)
LAND = "#D6D6D6"          # Land colour in all maps
GEBCO_VORBEREITEN = True  # (already done, skipped) coarsen GEBCO to 1' + create 500 m isobath (once, takes time)

# Everything is in the final folder; BASE = folder above 04_maps
BASE = os.path.join(os.path.expanduser("~"), "Documents", "masterthesis_final_version")  # repository folder
DIR = os.path.join(BASE, "04_maps", "arcgis")
DATA = os.path.join(BASE, "02_analysis")
GPKG = os.path.join(DIR, "thesis_maps_input_v2.gpkg")
GEBCO_NC = os.path.join(DATA, "RQ1", "data", "GEBCO_2026.nc")   # only needed if gebco_1min is not in the Default.gdb
EXPORT = os.path.join(DIR, "exports")
LOG = os.path.join(DIR, "mapframes_log.txt")
CLASSES = json.load(open(os.path.join(DIR, "classes.json"), encoding="utf-8"))
# Shapefiles/CSV are searched here if a layer is not in the GeoPackage
SUCHORDNER = [os.path.join(DATA, "RQ2", "data"), os.path.join(DATA, "RQ3", "data"), os.path.join(DATA, "RQ1", "data"),
              os.path.join(DATA, "RQ2"), DIR]
# Keywords in the file name for the automatic search
SUCHWORTE = {"study_area": ["study_area", "studyarea", "study area", "untersuchungsgebiet", "atlantic_polygon"],
             "sba": ["seabedarea", "seabed_area", "sba"]}
SUCH_AUSSCHLUSS = {"sba": ["ebsa"]}   # "ebsa" contains "sba" -> exclude

# Layer and field names. List = candidates, the first one present is used.
# After the INVENTAR run, add the correct name at the front if needed.
CONFIG = {
    "study_area": ["study_area", "studyarea", "study_area_polygon", "atlantic_study_area", "study_polygon"],
    "isobath": ["isobath_500", "contour_500", "isobath500", "iso500"],
    "sba": ["sba", "sba_polygons", "seabed_areas", "atlantic_seabed_areas", "AtlanticSeabedAreas_WGS84"],
    "sba_field": ["sba", "SBA", "name", "Name", "sba_id", "SBA_ID", "id"],
    "es50_layer": ["community_cells", "es50_cells", "cells_es50", "grid100_es50"],
    # ES50 as table (CSV) with cell ID; empty = search automatically (file name contains "es50")
    "es50_csv": [],
    "es50_field": ["es50", "ES50", "es_50"],
    "cells_sba_field": ["sba", "SBA", "sba_name"],     # SBA-Feld in community_cells_h5
    "k4_field": ["cls_k4", "cluster_k4", "k4", "cluster", "cl4"],  # in env_cells
}

# ---- shared geometry/classes (identical to the Affinity files) ----

# Map extent (WGS84, plate carrée) – applies to ALL maps
LON0, LON1 = -92.0, 25.0
LAT0, LAT1 = -62.0, 78.0
GRAT_LON = [-80, -60, -40, -20, 0, 20]
GRAT_LAT = [-60, -40, -20, 0, 20, 40, 60]

# Margins around the map frame in the export (mm): space for graticule labels
ML, MB, MT, MR = 7.0, 5.0, 1.5, 1.5

ASPECT = (LON1 - LON0) / (LAT1 - LAT0)  # Width/height of the map frame


def page_from_frame_h(fh):
    fw = fh * ASPECT
    return fw, fh, fw + ML + MR, fh + MB + MT


def page_from_frame_w(fw):
    fh = fw / ASPECT
    return fw, fh, fw + ML + MR, fh + MB + MT


# Export sizes (mm)
KINDS = {
    "single": page_from_frame_h(165.5),  # Einzelkarte
    "two": page_from_frame_w(68.5),      # per panel of the 2-panel figures
    "six": page_from_frame_w(41.5),      # per panel of the 6-panel figure
}

# Additional classes missing in classes.json (label, HEX)
EXTRA = {
    "cls_sba": [["SBA I", "#486F37"], ["SBA II", "#982F2F"], ["SBA III", "#4E8DE4"],
                ["SBA IV", "#D3AD13"], ["SBA V", "#0B17F9"], ["SBA VI", "#80ACB8"],
                ["SBA VII", "#73E2E7"], ["SBA VIII", "#A6C386"], ["SBA IX", "#D8FBD8"]],   # Original colours from the SBA dataset (field ColCode, Schumacher et al. 2022)
    # Order = cluster number 1..4; check names against Table 3.x
    "cls_k4": [["C1 shallow margin (n = 254)", "#8C510A"], ["C2 abyssal plain (n = 2,457)", "#eda100"],
               ["C3 cold low-oxygen basin (n = 731)", "#e87ba4"], ["C4 rugged ridge and slope (n = 903)", "#1baf7a"]],
    # k = 5 / k = 6 (appendix): C1 = shallow margin brown as in the main run, other colours as before
    "cls_k5": [["C1: 804 m, 4.5 °C (n = 244)", "#8C510A"], ["C2: 3,562 m, 2.6 °C (n = 661)", "#eb6834"],
               ["C3: 3,597 m, 2.5 °C (n = 1,018)", "#1baf7a"], ["C4: 4,229 m, 2.3 °C (n = 1,890)", "#eda100"],
               ["C5: 4,363 m, 0.9 °C (n = 532)", "#e87ba4"]],
    "cls_k6": [["C1: 776 m, 4.5 °C (n = 237)", "#8C510A"], ["C2: 3,547 m, 2.6 °C (n = 645)", "#eb6834"],
               ["C3: 3,560 m, 2.5 °C (n = 985)", "#1baf7a"], ["C4: 4,099 m, 2.3 °C (n = 1,470)", "#eda100"],
               ["C5: 4,377 m, 0.9 °C (n = 503)", "#e87ba4"], ["C6: 4,597 m, 2.3 °C (n = 505)", "#6250d6"]],
    # ES50: obere Klassengrenzen
    "cls_es50": [["< 20", "#440154"], ["20–25", "#414487"], ["25–30", "#2a788e"],
                 ["30–35", "#22a884"], ["35–40", "#7ad151"], ["40–50", "#fde725"]],
    "cls_bathy": [["500–1,000 m", "#deebf7"], ["1,000–2,000 m", "#c6dbef"], ["2,000–3,000 m", "#9ecae1"],
                  ["3,000–4,000 m", "#6baed6"], ["4,000–5,000 m", "#3182bd"], ["5,000–6,000 m", "#08519c"],
                  ["> 6,000 m", "#08306b"]],
}
ES50_BREAKS = [20, 25, 30, 35, 40, 50]

# Lines and areas (as in make_maps_from_template.py)
STYLE = {
    "eez_line": "#555555", "ebsa_line": "#D35400", "ebsa87_fill": "#7FA3C9", "ebsa87_line": "#2F4E6E",
    "eez_fill": "#F1F0EC", "eez_fill_line": "#9A9A9A", "other_ebsa": "#B5B5B5", "sba_line": "#000000",
    "study_line": "#1A1A1A", "isobath": "#4D4D4D", "grat": "#B3B3B3", "excluded": "#D9D9D9",
    "rugged": "#B03A2E", "shallow": "#EFEFEF",
}


WGS84 = arcpy.SpatialReference(4326)
aprx = arcpy.mp.ArcGISProject("CURRENT")
ALLCLS = dict(CLASSES, **EXTRA)


def log(msg):
    line = "%s  %s" % (datetime.datetime.now().strftime("%H:%M:%S"), msg)
    print(line)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


# ================================================================== Inventar
def gpkg_layers():
    arcpy.env.workspace = GPKG
    return [fc.split(".")[-1] for fc in (arcpy.ListFeatureClasses() or [])]


def inventar():
    log("==== INVENTAR %s ====" % GPKG)
    for fc in gpkg_layers():
        p = GPKG + "\\main." + fc
        try:
            n = int(arcpy.management.GetCount(p)[0])
            flds = [f.name for f in arcpy.ListFields(p) if f.type not in ("Geometry", "OID")]
        except Exception:
            n, flds = "?", []
        log("  %-28s n=%-6s Felder: %s" % (fc, n, ", ".join(flds)))
    log("Check CONFIG:")
    lays = gpkg_layers()
    for k in ("study_area", "isobath", "sba", "es50_layer"):
        hit = [c for c in CONFIG[k] if c in lays]
        log("  %-12s -> %s" % (k, hit[0] if hit else "NOT FOUND"))


# ================================================================== Colours/CIM (from make_maps_from_template.py)
def rgb(h, a=100):
    h = h.lstrip("#")
    return [int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16), a]


def cim_color(h, a=100):
    c = arcpy.cim.CreateCIMObjectFromClassName("CIMRGBColor", "V3")
    c.values = rgb(h, a)
    return c


def style_poly(sym, fill, outline=None, width=0.0):
    for sl in sym.symbolLayers:
        t = type(sl).__name__
        if t == "CIMSolidFill":
            sl.enable = fill is not None
            if fill is not None:
                sl.color = cim_color(fill)
        elif t == "CIMSolidStroke":
            sl.enable = outline is not None and width > 0
            if sl.enable:
                sl.color = cim_color(outline)
                sl.width = width


def path_of(layer):
    """GeoPackage layer name or full path (shapefile, gdb feature class)."""
    if os.path.isabs(layer) or arcpy.Exists(layer) and ("\\" in layer or "/" in layer):
        return layer
    return GPKG + "\\main." + layer


def search_files(key, exts=(".shp", ".gpkg")):
    """Searches files with matching keywords in the name (without subfolders _backup...)."""
    hits = []
    for d in SUCHORDNER:
        for root, dirs, files in os.walk(d):
            dirs[:] = [x for x in dirs if not x.startswith(("_", ".")) and x.lower() not in ("exports", "figures")]
            for f in files:
                low = f.lower()
                if low.endswith(exts) and any(w in low for w in SUCHWORTE.get(key, [])) \
                        and not any(x in low for x in SUCH_AUSSCHLUSS.get(key, [])):
                    hits.append(os.path.join(root, f))
    seen, out = set(), []
    for h in hits:
        if h not in seen:
            seen.add(h); out.append(h)
    return out


_found = {}


def find_layer(key):
    if key in _found:
        return _found[key]
    lays = gpkg_layers()
    res = None
    for c in CONFIG.get(key, [key]):
        if (os.path.isabs(c) and arcpy.Exists(c)) or c in lays:
            res = c
            break
    if res is None and key in SUCHWORTE:
        hits = [h for h in search_files(key) if h.lower().endswith(".shp")]
        if hits:
            res = hits[0]
            log("  %s found automatically: %s%s" % (key, res, "  (weitere: %s)" % "; ".join(hits[1:4]) if len(hits) > 1 else ""))
        else:
            log("  %s not found – enter path in CONFIG['%s']" % (key, key))
    _found[key] = res
    return res


def find_field(layer, key):
    names = [f.name for f in arcpy.ListFields(path_of(layer))]
    for c in CONFIG[key]:
        if c in names:
            return c
    low = {n.lower(): n for n in names}
    for c in CONFIG[key]:
        if c.lower() in low:
            return low[c.lower()]
    return None


def add(m, layer, name):
    if layer is None:
        raise RuntimeError("Layer not found – enter path or name in CONFIG (see log).")
    lyr = m.addDataFromPath(path_of(layer))
    lyr.name = name
    return lyr


def simple(lyr, fill=None, outline=None, width=0.0, transparency=0):
    cim = lyr.getDefinition("V3")
    style_poly(cim.renderer.symbol.symbol, fill, outline, width)
    cim.transparency = transparency
    lyr.setDefinition(cim)


def dashed(lyr):
    cim = lyr.getDefinition("V3")
    for sl in cim.renderer.symbol.symbol.symbolLayers:
        if type(sl).__name__ == "CIMSolidStroke":
            d = arcpy.cim.CreateCIMObjectFromClassName("CIMGeometricEffectDashes", "V3")
            d.dashTemplate = [4, 3]
            sl.effects = [d]
    lyr.setDefinition(cim)


def unique(lyr, field, outline=None, width=0.0, cls_key=None):
    """Classes by label values: field value == label in classes.json."""
    sym = lyr.symbology
    sym.updateRenderer("UniqueValueRenderer")
    sym.renderer.fields = [field]
    lyr.symbology = sym
    cim = lyr.getDefinition("V3")
    cim.renderer.useDefaultSymbol = False
    grp = cim.renderer.groups[0]
    grp.heading = ""
    by = {str(c.values[0].fieldValues[0]): c for c in grp.classes}
    new = []
    for label, h in ALLCLS[cls_key or field]:
        c = by.get(label)
        if c is None:
            continue
        c.label = label
        style_poly(c.symbol.symbol, h, outline, width)
        new.append(c)
    grp.classes = new
    lyr.setDefinition(cim)


ROMAN = {"I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "VI": 6, "VII": 7, "VIII": 8, "IX": 9}


def _order(v):
    s = str(v).strip().upper().replace("SBA", "").replace("C", "").strip()
    if s in ROMAN:
        return ROMAN[s]
    try:
        return float(s.split()[0].rstrip(":"))
    except Exception:
        return 999


def unique_ordered(lyr, field, cls_key, outline=None, width=0.0):
    """Classes in order of the values (I..IX, 1..4, C1..C4) -> colours from cls_key."""
    sym = lyr.symbology
    sym.updateRenderer("UniqueValueRenderer")
    sym.renderer.fields = [field]
    lyr.symbology = sym
    cim = lyr.getDefinition("V3")
    cim.renderer.useDefaultSymbol = False
    grp = cim.renderer.groups[0]
    grp.heading = ""
    classes = sorted(grp.classes, key=lambda c: _order(c.values[0].fieldValues[0]))
    cols = ALLCLS[cls_key]
    if len(classes) != len(cols):
        log("  Note: %d values in %s, but %d colours in %s" % (len(classes), field, len(cols), cls_key))
    for c, (label, h) in zip(classes, cols):
        c.label = label
        style_poly(c.symbol.symbol, h, outline, width)
    grp.classes = classes[:len(cols)]
    lyr.setDefinition(cim)


def graduated(lyr, field, breaks, cls_key, outline=None, width=0.0):
    sym = lyr.symbology
    sym.updateRenderer("GraduatedColorsRenderer")
    sym.renderer.classificationField = field
    sym.renderer.breakCount = len(breaks)
    for brk, ub, (label, h) in zip(sym.renderer.classBreaks, breaks, ALLCLS[cls_key]):
        brk.upperBound = ub
        brk.label = label
        brk.symbol.color = {"RGB": rgb(h)}
        if outline:
            brk.symbol.outlineColor = {"RGB": rgb(outline)}
            brk.symbol.outlineWidth = width
        else:
            brk.symbol.outlineWidth = 0
    lyr.symbology = sym


def number_labels(lyr):
    lyr.showLabels = True
    lc = lyr.listLabelClasses()[0]
    lc.expression = "$feature.nr"
    lc.SQLQuery = "nr > 0"
    cim = lyr.getDefinition("V3")
    try:
        ts = cim.labelClasses[0].textSymbol.symbol
        ts.height = 7
        ts.fontFamilyName = "Arial"
        ts.fontStyleName = "Bold"
        halo = arcpy.cim.CreateCIMObjectFromClassName("CIMPolygonSymbol", "V3")
        f = arcpy.cim.CreateCIMObjectFromClassName("CIMSolidFill", "V3")
        f.color = cim_color("#ffffff")
        halo.symbolLayers = [f]
        ts.haloSymbol = halo
        ts.haloSize = 1.2
    except Exception:
        pass
    lyr.setDefinition(cim)


# ================================================================== Maps/background
def new_map(name):
    for old in aprx.listMaps(name):
        aprx.deleteItem(old)
    m = aprx.createMap(name, "MAP")
    m.spatialReference = WGS84
    for l in m.listLayers():
        if l.isBasemapLayer:
            m.removeLayer(l)
    return m


def classify_raster(lyr, uppers, colors, labels=None):
    sym = lyr.symbology
    sym.updateColorizer("RasterClassifyColorizer")
    sym.colorizer.classificationField = "Value"
    sym.colorizer.breakCount = len(uppers)
    for i, (b, ub, h) in enumerate(zip(sym.colorizer.classBreaks, uppers, colors)):
        b.upperBound = ub
        if labels:
            b.label = labels[i]
        b.color = {"RGB": rgb(h)}
    lyr.symbology = sym


def background(m):
    if BASEMAP == "GEBCO":
        try:
            r = m.addDataFromPath(prepare_gebco())
            r.name = "Relief (GEBCO)"
            classify_raster(r, [-4000, -2000, -500, 0, 9000],
                            ["#D2E0ED", "#DCE7F2", "#E7EFF7", "#F2F6FA", LAND])
            land = add(m, "land", "Land")
            simple(land, LAND, "#B5B5B5", 0.3)
            return
        except Exception:
            log("  GEBCO-Hintergrund fehlgeschlagen -> Esri Oceans:\n" + traceback.format_exc())
    try:
        m.addBasemap("Oceans")
        for l in m.listLayers():
            if "Reference" in l.name or "Label" in l.name or "Beschriftung" in l.name:
                l.visible = False
        return
    except Exception:
        log("  Basemap not available -> land layer")
    land = add(m, "land", "Land")
    simple(land, "#E1E1E1", "#BDBDBD", 0.3)


def gdb(name):
    return os.path.join(aprx.defaultGeodatabase, name)


def graticule_fc():
    fc = gdb("thesis_graticule20")
    if arcpy.Exists(fc):
        return fc
    arcpy.management.CreateFeatureclass(aprx.defaultGeodatabase, "thesis_graticule20", "POLYLINE",
                                        spatial_reference=WGS84)
    with arcpy.da.InsertCursor(fc, ["SHAPE@"]) as cur:
        for lon in GRAT_LON:
            cur.insertRow([arcpy.Polyline(arcpy.Array([arcpy.Point(lon, LAT0), arcpy.Point(lon, LAT1)]), WGS84)])
        for lat in GRAT_LAT:
            cur.insertRow([arcpy.Polyline(arcpy.Array([arcpy.Point(LON0, lat), arcpy.Point(LON1, lat)]), WGS84)])
    return fc


def add_graticule(m):
    g = m.addDataFromPath(graticule_fc())
    g.name = "Graticule 20°"
    simple(g, None, STYLE["grat"], 0.25)


def sba_display():
    """SBA for display: merged by SBA, slivers < 2,000 km² removed, smoothed."""
    s = find_layer("sba")
    if s is None:
        return None
    if not SBA_VEREINFACHEN:
        return path_of(s)
    out = gdb("sba_generalized")
    if arcpy.Exists(out):
        return out
    try:
        f = find_field(s, "sba_field")
        d, e = gdb("sba_dissolved"), gdb("sba_eliminated")
        for x in (d, e):
            if arcpy.Exists(x):
                arcpy.management.Delete(x)
        arcpy.management.Dissolve(path_of(s), d, f, multi_part="MULTI_PART")
        arcpy.management.EliminatePolygonPart(d, e, "AREA", "2000 SquareKilometers", "", "ANY")
        arcpy.cartography.SimplifyPolygon(e, out, "POINT_REMOVE", "5 Kilometers", "0 SquareKilometers",
                                          "NO_CHECK", "NO_KEEP")
        log("  SBA vereinfacht -> " + out)
        return out
    except Exception:
        log("  SBA-Vereinfachung fehlgeschlagen -> Original:\n" + traceback.format_exc())
        return path_of(s)


def add_sba_lines(m):
    if not SBA_LINIEN:
        return
    p = sba_display()
    if p is None:
        log("  Note: SBA layer not found -> no SBA boundaries")
        return
    l = m.addDataFromPath(p)
    l.name = "SBA boundary"
    simple(l, None, "#333333", 0.4)


def add_isobath(m):
    iso = find_layer("isobath")
    if iso:
        l = add(m, iso, "500 m isobath")
    elif arcpy.Exists(gdb("isobath_500")):
        l = m.addDataFromPath(gdb("isobath_500"))
        l.name = "500 m isobath"
    else:
        log("  Note: no 500 m isobath (set GEBCO_VORBEREITEN = True)")
        return
    simple(l, None, STYLE["isobath"], 0.3)


def prepare_gebco():
    """Clip GEBCO to the extent once, coarsen to 1', derive the 500 m isobath."""
    out = gdb("gebco_1min")
    if not arcpy.Exists(out):
        log("Preparing GEBCO (once, can take a few minutes) ...")
        arcpy.md.MakeNetCDFRasterLayer(GEBCO_NC, "elevation", "lon", "lat", "gebco_nc")
        with arcpy.EnvManager(extent=arcpy.Extent(LON0, LAT0, LON1, LAT1, spatial_reference=WGS84)):
            arcpy.management.Resample("gebco_nc", out, "0.0166666667", "BILINEAR")
        log("  -> " + out)
    iso = gdb("isobath_500")
    if find_layer("isobath") is None and not arcpy.Exists(iso):
        try:
            arcpy.CheckOutExtension("Spatial")
            arcpy.sa.ContourList(out, iso, [-500])
            log("  -> " + iso)
        except Exception:
            log("  Isobath not created (Spatial Analyst?):\n" + traceback.format_exc())
    return out


# ================================================================== Layout + Export
def make_layout(name, kind, m):
    fw, fh, pw, ph = KINDS[kind]
    for old in aprx.listLayouts(name):
        aprx.deleteItem(old)
    lyt = aprx.createLayout(pw, ph, "MILLIMETER", name)
    mf = lyt.createMapFrame(arcpy.Extent(ML, MB, ML + fw, MB + fh), m, "Karte")
    mf.camera.setExtent(arcpy.Extent(LON0, LAT0, LON1, LAT1, spatial_reference=WGS84))
    # thin grey frame
    try:
        cim = lyt.getDefinition("V3")
        for e in cim.elements:
            if type(e).__name__ == "CIMMapFrame":
                sl = e.graphicFrame.borderSymbol.symbol.symbolLayers[0]
                sl.width = 0.5
                sl.color = cim_color("#4D4D4D")
        lyt.setDefinition(cim)
    except Exception:
        log("  Note: frame style not set")
    labels(lyt, fw, fh)
    return lyt


def _fmt_lon(v):
    return "0°" if v == 0 else "%d°%s" % (abs(v), "W" if v < 0 else "E")


def _fmt_lat(v):
    return "0°" if v == 0 else "%d°%s" % (abs(v), "S" if v < 0 else "N")


def labels(lyt, fw, fh):
    try:
        for lon in GRAT_LON:
            x = ML + (lon - LON0) / (LON1 - LON0) * fw
            t = aprx.createTextElement(lyt, arcpy.Point(x, 0.5), "POINT", _fmt_lon(lon), 7, "Arial", "Regular")
            t.elementPositionX = x - t.elementWidth / 2.0
            t.elementPositionY = MB - 0.8 - t.elementHeight
        for lat in GRAT_LAT:
            y = MB + (lat - LAT0) / (LAT1 - LAT0) * fh
            t = aprx.createTextElement(lyt, arcpy.Point(0.5, y), "POINT", _fmt_lat(lat), 7, "Arial", "Regular")
            t.elementPositionX = ML - 0.8 - t.elementWidth
            t.elementPositionY = y - t.elementHeight / 2.0
    except Exception:
        log("  Note: graticule labels not set -> by hand (Insert > Graticule):\n" + traceback.format_exc())


def export(lyt, name):
    os.makedirs(EXPORT, exist_ok=True)
    out = os.path.join(EXPORT, "MAP_" + name + ".png")
    try:
        lyt.exportToPNG(out, resolution=300)
    except AttributeError:
        f = arcpy.mp.CreateExportFormat("PNG", out)
        f.resolution = 300
        lyt.export(f)
    log("exported: " + out)


def build(name, kind, layers_fn):
    """One map = one map + one layout + one PNG."""
    m = new_map("MAP_" + name)
    if layers_fn is not l_bathy:
        background(m)
    layers_fn(m)
    add_graticule(m)
    lyt = make_layout("MAP_" + name, kind, m)
    export(lyt, name)


# ================================================================== Inhalte
def study_mask():
    """Area OUTSIDE the study area in the map extent (once, no extra licence)."""
    out = gdb("study_mask")
    if arcpy.Exists(out):
        return out
    sa = path_of(find_layer("study_area"))
    geom = None
    with arcpy.da.SearchCursor(sa, ["SHAPE@"], spatial_reference=WGS84) as cur:
        for (g,) in cur:
            geom = g if geom is None else geom.union(g)
    pts = [arcpy.Point(LON0, LAT0), arcpy.Point(LON0, LAT1), arcpy.Point(LON1, LAT1),
           arcpy.Point(LON1, LAT0), arcpy.Point(LON0, LAT0)]
    ext = arcpy.Polygon(arcpy.Array(pts), WGS84)
    arcpy.management.CopyFeatures([ext.difference(geom)], out)
    log("  Mask outside study area -> " + out)
    return out


def l_study(m):
    e = add(m, "eez", "EEZ boundary"); simple(e, None, STYLE["eez_line"], 0.4); dashed(e)
    add_isobath(m)
    k = m.addDataFromPath(study_mask()); k.name = "Outside study area"
    simple(k, "#FFFFFF", None, 0, 40)          # white, 60 % opaque: everything outside becomes pale
    s = add(m, find_layer("study_area"), "Study area"); simple(s, None, "#333333", 0.3)   # thin: the mask already shows the area


def l_ebsa87(m):
    e = add(m, "eez", "National jurisdiction (EEZ)"); simple(e, STYLE["eez_fill"], STYLE["eez_fill_line"], 0.4, 40)
    o = add(m, "ebsa_all", "EBSA (87)"); simple(o, STYLE["ebsa87_fill"], STYLE["ebsa87_line"], 0.5, 20)


def l_sba(m):
    s = find_layer("sba")
    f = find_field(s, "sba_field")
    l = m.addDataFromPath(sba_display())
    l.name = "SBA"
    unique_ordered(l, f, "cls_sba", "#FFFFFF", 0.3)


def l_density(m):
    d = add(m, "record_density_2deg", "Records per 2° cell"); unique(d, "cls_dens")
    e = add(m, "eez", "EEZ boundary"); simple(e, None, STYLE["eez_line"], 0.6); dashed(e)
    b = add(m, "ebsa_all", "EBSA boundary"); simple(b, None, STYLE["ebsa_line"], 0.8)


def l_bathy(m):
    """Bathymetry only in the study area; white outside, land grey."""
    r = prepare_gebco()
    sa = find_layer("study_area")
    clipped = gdb("gebco_study")
    if sa and not arcpy.Exists(clipped):
        try:
            arcpy.CheckOutExtension("Spatial")
            arcpy.sa.ExtractByMask(r, path_of(sa)).save(clipped)
            log("  GEBCO clipped to study area -> " + clipped)
        except Exception:
            log("  Zuschnitt fehlgeschlagen -> ganzes Raster:\n" + traceback.format_exc())
    lyr = m.addDataFromPath(clipped if arcpy.Exists(clipped) else r)
    lyr.name = "Depth"
    try:
        uppers = [-6000, -5000, -4000, -3000, -2000, -1000, -500, 9000]
        cols = [h for _, h in reversed(EXTRA["cls_bathy"])] + [STYLE["shallow"]]
        labs = [l for l, _ in reversed(EXTRA["cls_bathy"])] + ["< 500 m"]
        classify_raster(lyr, uppers, cols, labs)
    except Exception:
        log("  Bathymetry classes not set -> by hand (colours in the instructions):\n" + traceback.format_exc())
    land = add(m, "land", "Land"); simple(land, LAND, "#B5B5B5", 0.3)
    add_isobath(m)


def l_ebsa_cov(m):
    e = add(m, "eez", "EEZ boundary"); simple(e, None, "#9A9A9A", 0.4)
    o = add(m, "ebsa_other", "Other EBSAs"); simple(o, None, STYLE["other_ebsa"], 0.4)
    q = add(m, "ebsa_qualifying", "Share"); unique(q, "cls_cov", "#222222", 0.5); number_labels(q)


def l_rich(m):
    c = add(m, "community_cells", "Observed species per cell"); unique(c, "cls_rich", "#444444", 0.2)
    add_sba_lines(m)


def _read_table(p):
    """CSV with , ; or tab, decimal comma allowed -> (header, rows)."""
    with open(p, encoding="utf-8-sig") as fh:
        txt = fh.read()
    first = txt.splitlines()[0] if txt else ""
    delim = max([";", ",", "\t"], key=first.count)
    rows = list(csv.reader(txt.splitlines(), delimiter=delim))
    return rows[0], rows[1:]


def _num(v):
    v = (v or "").strip().replace(" ", "")
    if v in ("", "NA", "NaN", "nan", "NULL"):
        return None
    if "," in v and "." not in v:
        v = v.replace(",", ".")
    try:
        return float(v)
    except ValueError:
        return None


def es50_from_csv():
    """Copies community_cells to the Default.gdb and writes ES50 from a CSV into it."""
    out = gdb("es50_cells")
    if arcpy.Exists(out):
        return out
    cands = list(CONFIG.get("es50_csv") or [])
    if not cands:
        for d in SUCHORDNER:
            cands += glob.glob(os.path.join(d, "**", "*[eE][sS]50*per*cell*.csv"), recursive=True)
            cands += glob.glob(os.path.join(d, "**", "*[eE][sS]50*.csv"), recursive=True)
        cands = list(dict.fromkeys(cands))
    cells = path_of("community_cells")
    cell_fields = {f.name.lower(): f.name for f in arcpy.ListFields(cells) if f.type not in ("Geometry", "OID")}
    for p in cands:
        try:
            head, rows = _read_table(p)
        except Exception:
            continue
        es = [i for i, h in enumerate(head) if h.strip().lower().replace("_", "") == "es50"]
        ids = [i for i, h in enumerate(head) if h.strip().lower() in cell_fields]
        if not es:
            continue
        if not ids:
            log("  %s has ES50, but no column that occurs in community_cells. "
                "CSV: %s | community_cells: %s" % (p, head, sorted(cell_fields.values())))
            continue
        ie, ii = es[0], ids[0]
        idf = cell_fields[head[ii].strip().lower()]
        vals = {}
        for r in rows:
            if len(r) > max(ie, ii):
                key = r[ii].strip()
                vals[key] = _num(r[ie])
                n = _num(key)
                if n is not None:
                    vals[str(int(n)) if n == int(n) else str(n)] = _num(r[ie])
        arcpy.management.CopyFeatures(cells, out)
        arcpy.management.AddField(out, "es50", "DOUBLE")
        hit = 0
        with arcpy.da.UpdateCursor(out, [idf, "es50"]) as cur:
            for row in cur:
                k = row[0]
                if isinstance(k, float) and k == int(k):
                    k = int(k)
                v = vals.get(str(k).strip())
                row[1] = v
                if v is not None:
                    hit += 1
                cur.updateRow(row)
        log("  ES50 from %s via %s: %d cells with value (expected 170)" % (os.path.basename(p), idf, hit))
        if hit == 0:
            arcpy.management.Delete(out)
            log("  -> no matches, IDs do not match")
            continue
        return out
    return None


def l_es50(m):
    lay = find_layer("es50_layer")
    fld = find_field(lay, "es50_field") if lay else None
    if not fld:
        lay = es50_from_csv()
        fld = "es50" if lay else None
    if not fld:
        raise RuntimeError("ES50 not found – enter CSV path in CONFIG['es50_csv'] (columns: cell ID + ES50).")
    base = add(m, lay, "Cells < 50 records"); simple(base, STYLE["excluded"], "#9A9A9A", 0.2)
    base.definitionQuery = "%s IS NULL" % fld
    c = add(m, lay, "ES50"); c.definitionQuery = "%s IS NOT NULL" % fld
    graduated(c, fld, ES50_BREAKS, "cls_es50", "#444444", 0.2)
    add_sba_lines(m)


def l_cells(m):
    a = add(m, "community_cells", "Excluded"); simple(a, STYLE["excluded"], "#9A9A9A", 0.2)
    u = add(m, "community_cells_h5", "Used (n = 190)")
    f = find_field("community_cells_h5", "cells_sba_field")
    if not f and find_layer("sba"):
        # Assign SBA via the cell centre (once)
        sj = gdb("cells_h5_sba")
        s = find_layer("sba")
        sf = find_field(s, "sba_field")
        if not arcpy.Exists(sj) and sf:
            arcpy.analysis.SpatialJoin(path_of("community_cells_h5"), path_of(s), sj,
                                       "JOIN_ONE_TO_ONE", "KEEP_ALL", match_option="HAVE_THEIR_CENTER_IN")
        if arcpy.Exists(sj):
            m.removeLayer(u)
            u = m.addDataFromPath(sj); u.name = "Used (n = 190)"
            f = sf if sf in [x.name for x in arcpy.ListFields(sj)] else None
    if f:
        unique_ordered(u, f, "cls_sba", "#444444", 0.2)
    else:
        log("  Note: no SBA field in community_cells_h5 -> single colour")
        simple(u, "#2A78D6", "#444444", 0.2)


def l_geo(m):
    p = add(m, "harris_provinces", "Geomorphic province"); unique(p, "cls_prov")
    r = add(m, "harris_rugged", "Rugged features"); simple(r, STYLE["rugged"], None, 0, 25)
    c = add(m, "community_cells_h5", "Community cells (n = 190)"); simple(c, None, "#000000", 0.6)


def l_k4(m):
    f = find_field("env_cells", "k4_field")
    if not f:
        raise RuntimeError("Cluster field (k = 4) not found in env_cells – check CONFIG['k4_field'].")
    # cells removed by the bottom-gap filter: grey outline, no fill (drawn below the clusters)
    ex = os.path.join(DATA, "figures_final", "env_cells_excluded_gap500_1deg.gpkg")
    if os.path.exists(ex):
        x = m.addDataFromPath(ex + "\\main.env_cells_excluded_gap500_1deg")
        x.name = "Not classified (bottom gap > 500 m)"
        simple(x, None, "#8C8C8C", 0.3)
    else:
        log("  Note: " + ex + " not found -> excluded cells not drawn")
    c = add(m, "env_cells", "Environmental class")
    if f in CLASSES:
        unique(c, f)
    else:
        unique_ordered(c, f, "cls_k4")
    add_sba_lines(m)


def l_ter(m):
    t = add(m, "terrain_cells", "Terrain class"); unique(t, "cls_terrain")


def l_env(field):
    def fn(m):
        l = add(m, "env_cells", field); unique(l, field)
    return fn


FIGS = [
    ("Fig_M1_study_area", "single", l_study),
    ("Fig_M2_EBSA_SBA_a", "two", l_ebsa87),
    ("Fig_M2_EBSA_SBA_b", "two", l_sba),
    ("Fig_R1_data_density_map", "single", l_density),
    ("Fig_R_bathymetry", "single", l_bathy),
    ("Fig_R1_EBSA_map", "single", l_ebsa_cov),
    ("Fig_R2_richness_map", "single", l_rich),
    ("Fig_ES50_map", "single", l_es50),
    ("Fig_R3_env_maps_a", "six", l_env("cls_depth")),
    ("Fig_R3_env_maps_b", "six", l_env("cls_temp")),
    ("Fig_R3_env_maps_c", "six", l_env("cls_oxy")),
    ("Fig_R3_env_maps_d", "six", l_env("cls_poc")),
    ("Fig_R3_env_maps_e", "six", l_env("cls_slope")),
    ("Fig_R3_env_maps_f", "six", l_env("cls_relief")),
    ("Fig_R3_cells_map", "single", l_cells),
    ("Fig_R3_geomorph_map", "single", l_geo),
    ("Fig_R4_cluster_map", "single", l_k4),
    ("Fig_R4_terrain_map", "single", l_ter),
    ("Fig_A_cluster_maps_k5_k6_a", "two", l_env("cls_k5")),
    ("Fig_A_cluster_maps_k5_k6_b", "two", l_env("cls_k6")),
]

# ================================================================== Start
if INVENTAR:
    inventar()
else:
    log("==== Start map frames for Affinity ====")
    if GEBCO_VORBEREITEN and (NUR is None or any("bathymetry" in n or "study_area" in n for n in NUR)):
        try:
            prepare_gebco()
        except Exception:
            log("GEBCO-Vorbereitung fehlgeschlagen:\n" + traceback.format_exc())
    ok, bad = [], []
    for name, kind, fn in FIGS:
        if NUR and not any(name.startswith(n) for n in NUR):
            continue
        try:
            log("building " + name)
            build(name, kind, fn)
            ok.append(name)
        except Exception:
            bad.append(name)
            log("ERROR in %s:\n%s" % (name, traceback.format_exc()))
    try:
        aprx.save()
    except Exception:
        pass
    log("Done: %d ok, %d errors %s" % (len(ok), len(bad), bad))
