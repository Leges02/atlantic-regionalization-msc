"""Prepares all layers for the ArcGIS maps in ONE GeoPackage.
Classes, labels and colours are precomputed (fields cls_*),
so that the ArcPy script only has to set unique-value symbology.
Also writes classes.json (class -> colour, order).
"""
import json, os
import numpy as np, pandas as pd, geopandas as gpd
import matplotlib.cm as cm, matplotlib.colors as mc
from shapely.geometry import box, LineString

U = "/mnt/user-data/uploads/masterthesis/"
GPKG_IN = U + "MA_Latex/figures/arcgis_layers.gpkg"
OUT = "/home/claude/maps/arcgis/thesis_maps_input.gpkg"
os.makedirs(os.path.dirname(OUT), exist_ok=True)
if os.path.exists(OUT):
    os.remove(OUT)
EXT = box(-92, -64, 27, 80)
classes = {}  # layer/field -> list of [label, hex]

def hexs(cmap, n, lo=0.08, hi=0.95):
    import matplotlib; c = matplotlib.colormaps[cmap]
    return [mc.to_hex(c(v)) for v in np.linspace(lo, hi, n)]

def fmt(v, dec):
    return f"{v:,.{dec}f}"

def binned(df, col, breaks, cmap, dec=0, key=None, unit="", rev=False):
    labs = [f"{fmt(breaks[i], dec)}–{fmt(breaks[i+1], dec)}{unit}" for i in range(len(breaks) - 1)]
    cols = hexs(cmap, len(labs))
    if rev:
        cols = cols[::-1]
    idx = np.clip(np.searchsorted(breaks, df[col].values, side="right") - 1, 0, len(labs) - 1)
    f = "cls_" + (key or col)
    df[f] = [labs[i] for i in idx]
    classes[f] = [[l, c] for l, c in zip(labs, cols)]
    return df

def write(df, layer):
    df.to_file(OUT, layer=layer, driver="GPKG")
    print("layer", layer, len(df))

# ------------------------------------------------ Umweltvariablen
env = gpd.read_file(GPKG_IN, layer="env_clusters_1deg")
def qbreaks(v, n=8, dec=0):
    b = np.unique(np.round(np.nanquantile(v, np.linspace(0, 1, n + 1)), dec))
    b[0], b[-1] = np.floor(np.nanmin(v) * 10**dec) / 10**dec, np.ceil(np.nanmax(v) * 10**dec) / 10**dec
    return b
env = binned(env, "gebco_mean_bottom_depth_m", qbreaks(env.gebco_mean_bottom_depth_m, 8, -2), "Blues", 0, "depth", " m")
env = binned(env, "temperature_C", qbreaks(env.temperature_C, 8, 1), "RdYlBu_r", 1, "temp", " °C")
env = binned(env, "oxygen_umol_kg", qbreaks(env.oxygen_umol_kg, 8, 0), "viridis", 0, "oxy", "")
env = binned(env, "log10_poc_flux", qbreaks(env.log10_poc_flux, 8, 2), "YlOrBr", 2, "poc", "")
env = binned(env, "log1p_slope", qbreaks(env.log1p_slope, 8, 2), "magma_r", 2, "slope", "")
env = binned(env, "local_relief_mean_m", qbreaks(env.local_relief_mean_m, 8, -1), "magma_r", 0, "relief", " m")
# k5/k6
k = pd.read_csv("/home/claude/maps/k56.csv")
env = env.merge(k[["cell_id", "k5", "k6"]], on="cell_id", how="left")
pal = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#6250d6"]
for kk in ["k5", "k6"]:
    prof = env.groupby(kk)[["gebco_mean_bottom_depth_m", "temperature_C"]].mean().sort_values("gebco_mean_bottom_depth_m")
    lab = {}
    for i, c in enumerate(prof.index):
        d, t = prof.loc[c]
        n = int((env[kk] == c).sum())
        lab[c] = f"C{i+1}: {d:,.0f} m, {t:.1f} °C (n = {n:,})"
    env["cls_" + kk] = env[kk].map(lab)
    classes["cls_" + kk] = [[lab[c], pal[i]] for i, c in enumerate(prof.index)]
write(env, "env_cells")

# ------------------------------------------------ Terrain
ter = gpd.read_file(GPKG_IN, layer="terrain_classes_1deg")
tl = {"T1": "T1 smooth", "T2": "T2 intermediate", "T3": "T3 rugged"}
tc = {"T1": "#d9e6f2", "T2": "#7fa7cf", "T3": "#1f4e8c"}
ter["cls_terrain"] = ter.terrain_class.map(lambda t: f"{tl[t]} ({(ter.terrain_class == t).sum():,} cells)")
classes["cls_terrain"] = [[f"{tl[t]} ({(ter.terrain_class == t).sum():,} cells)", tc[t]] for t in tl]
write(ter, "terrain_cells")

# ------------------------------------------------ Artenzahl
cc = gpd.read_file(GPKG_IN, layer="community_cells")
cc = binned(cc, "richness", np.array([2, 5, 10, 20, 50, 100, 200, 367]), "viridis", 0, "rich")
classes["cls_rich"] = [[l.replace("–367", "–366"), c] for l, c in classes["cls_rich"]]
cc["cls_rich"] = cc.cls_rich.str.replace("–367", "–366")
# Upper limits as "2–4" instead of "2–5" (integers)
fix = {}
for l, c in classes["cls_rich"]:
    a, b = l.split("–")
    b2 = str(int(b.replace(",", "")) - 1) if not l.endswith("366") else b
    fix[l] = f"{a}–{b2}"
cc["cls_rich"] = cc.cls_rich.map(fix)
classes["cls_rich"] = [[fix[l], c] for l, c in classes["cls_rich"]]
write(cc, "community_cells")
write(gpd.read_file(GPKG_IN, layer="community_cells_h5"), "community_cells_h5")

# ------------------------------------------------ Datendichte
dens = gpd.read_file(GPKG_IN, layer="record_density_2deg")
br = np.array([1, 10, 100, 1000, 10000, dens.records.max() + 1])
labs = ["1–9", "10–99", "100–999", "1,000–9,999", f"10,000–{int(dens.records.max()):,}"]
cols = ["#eef3fb", "#c3d1ea", "#8aa5d3", "#5577b3", "#1d3f87"]
idx = np.clip(np.searchsorted(br, dens.records.values, side="right") - 1, 0, 4)
dens["cls_dens"] = [labs[i] for i in idx]
classes["cls_dens"] = [[l, c] for l, c in zip(labs, cols)]
write(dens, "record_density_2deg")

# ------------------------------------------------ EBSA + EEZ
ebsa = gpd.read_file(U + "data/EBSA_Atlantic_2026.shp")
ebsa["geometry"] = ebsa.geometry.make_valid()
master = pd.read_csv(U + "RQ1/results/RQ1/RQ1_FINAL_MASTER_TABLE.csv", sep=";")
q = master[master.deep_abnj_area_km2 > 0].sort_values(["n_records", "deep_abnj_area_km2"], ascending=False).reset_index(drop=True)
q["nr"] = np.arange(1, len(q) + 1)
cov = pd.read_csv(U + "RQ1/results/RQ1/04_spatial_grid_coverage_long.csv", sep=";")
q = q.merge(cov[cov.grid_km == 50][["GLOBAL_ID", "spatial_grid_coverage_pct"]], on="GLOBAL_ID", how="left")
q["cov50"] = q.spatial_grid_coverage_pct.fillna(0)
ebsa = ebsa.merge(q[["GLOBAL_ID", "nr", "n_records", "cov50"]], on="GLOBAL_ID", how="left")
ebsa["qualifying"] = ebsa.nr.notna().astype(int)
ebsa["nr"] = ebsa.nr.fillna(0).astype(int)
cb = np.array([0, 10, 20, 40, 60, 80, 100.01])
cl = ["0–10 %", "10–20 %", "20–40 %", "40–60 %", "60–80 %", "80–100 %"]
cc_ = hexs("YlGnBu", 6, 0.1, 0.95)
ebsa["cls_cov"] = ""
m = ebsa.qualifying == 1
ebsa.loc[m, "cls_cov"] = [cl[i] for i in np.clip(np.searchsorted(cb, ebsa.loc[m, "cov50"], side="right") - 1, 0, 5)]
ebsa.loc[m & (ebsa.n_records == 0), "cls_cov"] = "No eligible records"
classes["cls_cov"] = [[l, c] for l, c in zip(cl, cc_)] + [["No eligible records", "#ffffff"]]
write(ebsa[ebsa.qualifying == 0], "ebsa_other")
write(ebsa[ebsa.qualifying == 1], "ebsa_qualifying")
write(ebsa, "ebsa_all")
eez = gpd.read_file("/home/claude/maps/eez_diss.gpkg")
write(eez, "eez")

# ------------------------------------------------ Harris
H = U + "data/Harris2014/"
parts = []
for n in ["Shelf", "Slope", "Abyss", "Hadal"]:
    g = gpd.read_file(f"/home/claude/maps/harris_{n}.gpkg")[["geometry"]]
    g["province"] = n
    parts.append(g)
base = pd.concat(parts)
base = base.dissolve("province").reset_index()
base["cls_prov"] = base.province
classes["cls_prov"] = [["Shelf", "#d8e7c8"], ["Slope", "#a9c4de"], ["Abyss", "#e9eef4"], ["Hadal", "#2f3e66"]]
write(base, "harris_provinces")
rug_cls = ["Canyons", "Escarpments", "Guyots", "Ridges", "Rift_valleys", "Seamounts",
           "Spreading_ridges", "Terraces", "Trenches", "Troughs"]
rp = []
for n in rug_cls:
    p = f"/home/claude/maps/harris_{n}.gpkg"
    if os.path.exists(p):
        g = gpd.read_file(p)[["geometry"]]
        g["feature"] = n
        rp.append(g)
rug = pd.concat(rp)
rug = gpd.GeoDataFrame(geometry=[rug.union_all()], crs=4326)
rug["cls_rug"] = "Rugged features"
classes["cls_rug"] = [["Rugged features", "#b03a2e"]]
write(rug, "harris_rugged")

# ------------------------------------------------ Graticule (20°)
lines = []
for lon in range(-80, 21, 20):
    lines.append(LineString([(lon, -62), (lon, 78)]))
for lat in range(-60, 71, 20):
    lines.append(LineString([(-90, lat), (25, lat)]))
write(gpd.GeoDataFrame(geometry=lines, crs=4326), "graticule")

json.dump(classes, open("/home/claude/maps/arcgis/classes.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("classes:", list(classes))
