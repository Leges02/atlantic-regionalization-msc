# -*- coding: utf-8 -*-
"""Creates the map legends of the thesis as SVG (mm) for use in Affinity Publisher.

Rules: Arial, titles 8 pt regular, entries 7 pt, unit in the title, classes numbers only,
counts as "n = …", colour boxes 4.5 × 2.9 mm with thin grey outline, black text.
Usage: python make_legends.py <output folder>
"""
import sys, os
from PIL import ImageFont

OUT = sys.argv[1] if len(sys.argv) > 1 else "legends"
os.makedirs(OUT, exist_ok=True)

PT = 0.352778                      # mm je pt
TITLE_PT, ITEM_PT = 8, 7
FONT = "Arial, Helvetica, 'Liberation Sans', sans-serif"
INK = "#1A1A1A"
SW_W, SW_H = 4.5, 2.9              # colour box (mm)
ROW = 3.9                          # Zeilenabstand (mm)
TXT_DX = 6.0                       # text to the right of the box
LINE_W, TXT_DX_LINE = 7.0, 8.5     # longer line samples so that dashes are visible
COL_GAP = 5.0                      # gap between columns of a group
GRP_GAP = 9.0                      # gap between groups
KEY_STROKE = "#8C8C8C"
_f = None
for _p in ("C:/Windows/Fonts/arial.ttf", "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
           "/Library/Fonts/Arial.ttf"):
    if os.path.exists(_p):
        _f = ImageFont.truetype(_p, 1000); break
if _f is None:
    raise SystemExit("Arial (or Liberation Sans) not found – add the path above.")


def tw(text, pt):                  # Textbreite in mm (Arial-Metrik = Liberation Sans)
    return _f.getlength(text) / 1000 * pt * PT


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


# ---------------------------------------------------------------- Bausteine
def fill(label, col, stroke=KEY_STROKE):
    return ("fill", label, col, stroke)


def line(label, col, width_pt=0.6, dash=None):
    return ("line", label, col, width_pt, dash)


def outline(label, col="#1A1A1A", width_pt=0.6):
    return ("outline", label, col, width_pt)


def group(title, items, ncol=1):
    return {"title": title, "items": items, "ncol": ncol}


def render(name, groups, note=""):
    parts, x, max_h = [], 0.0, 0.0
    for g in groups:
        titles = g["title"].split("\n") if g["title"] else []
        y0 = 0.0
        for t in titles:
            y0 += TITLE_PT * PT * 1.25
            if t.strip():
                parts.append(f'<text x="{x:.2f}" y="{y0 - 0.6:.2f}" font-family="{FONT}" font-size="{TITLE_PT * PT:.3f}" '
                             f'fill="{INK}">{esc(t)}</text>')
        if titles:
            y0 += 0.9
        items, ncol = g["items"], g["ncol"]
        per = -(-len(items) // ncol)
        cols = [items[i * per:(i + 1) * per] for i in range(ncol)]
        cx = x
        gw = max([tw(t, TITLE_PT) for t in titles] or [0])
        for col in cols:
            cw = 0.0
            dx = TXT_DX_LINE if any(i[0] == "line" for i in col) else TXT_DX
            for r, it in enumerate(col):
                yy = y0 + r * ROW
                kind, label = it[0], it[1]
                if kind == "fill":
                    parts.append(f'<rect x="{cx:.2f}" y="{yy:.2f}" width="{SW_W}" height="{SW_H}" fill="{it[2]}" '
                                 f'stroke="{it[3]}" stroke-width="{0.25 * PT:.3f}"/>')
                elif kind == "outline":
                    parts.append(f'<rect x="{cx:.2f}" y="{yy:.2f}" width="{SW_W}" height="{SW_H}" fill="none" '
                                 f'stroke="{it[2]}" stroke-width="{it[3] * PT:.3f}"/>')
                else:
                    d = f' stroke-dasharray="{it[4]}"' if it[4] else ""
                    parts.append(f'<line x1="{cx:.2f}" y1="{yy + SW_H / 2:.2f}" x2="{cx + LINE_W:.2f}" '
                                 f'y2="{yy + SW_H / 2:.2f}" stroke="{it[2]}" stroke-width="{it[3] * PT:.3f}"{d}/>')
                parts.append(f'<text x="{cx + dx:.2f}" y="{yy + SW_H - 0.35:.2f}" font-family="{FONT}" '
                             f'font-size="{ITEM_PT * PT:.3f}" fill="{INK}">{esc(label)}</text>')
                cw = max(cw, dx + tw(label, ITEM_PT))
            cx += cw + COL_GAP
            max_h = max(max_h, y0 + len(col) * ROW)
        gw = max(gw, cx - COL_GAP - x)
        x += gw + GRP_GAP
    W, H = x - GRP_GAP + 0.5, max_h + 0.3
    svg = (f'<?xml version="1.0" encoding="UTF-8"?>\n'
           f'<svg xmlns="http://www.w3.org/2000/svg" width="{W:.2f}mm" height="{H:.2f}mm" viewBox="0 0 {W:.2f} {H:.2f}">\n'
           f'<!-- Legend {name}. {note} -->\n<g id="Legend_{name}">\n' + "\n".join(parts) + "\n</g>\n</svg>\n")
    with open(os.path.join(OUT, f"Legend_{name}.svg"), "w", encoding="utf-8") as fh:
        fh.write(svg)
    return name, W, H


# ---------------------------------------------------------------- Colours
SBA = [("SBA I", "#486F37"), ("SBA II", "#982F2F"), ("SBA III", "#4E8DE4"), ("SBA IV", "#D3AD13"),
       ("SBA V", "#0B17F9"), ("SBA VI", "#80ACB8"), ("SBA VII", "#73E2E7"), ("SBA VIII", "#A6C386"),
       ("SBA IX", "#D8FBD8")]
EXCL = "#D9D9D9"
L = []

# Fig. 2.1 study area: no title (the entries speak for themselves)
# one row below the map (three lines need no column of their own)
L.append(render("Fig_M1_study_area", [group(None, [
    line("Study area", "#1A1A1A", 0.6),
    line("EEZ boundary", "#555555", 0.6, "1.2 0.8"),
    line("500 m isobath", "#4D4D4D", 0.35)], ncol=3),
    group(None, [fill("Outside study area", "#EEF1F4", "#9A9A9A")])]))

# Fig. 2.2 (a) EBSA, (b) SBA
L.append(render("Fig_M2_EBSA_SBA_a", [group(None, [
    fill("EBSA (n = 87)", "#7FA3C9", "#2F4E6E"),
    fill("National jurisdiction (EEZ)", "#F1F0EC", "#9A9A9A")])]))
L.append(render("Fig_M2_EBSA_SBA_b", [group("Atlantic Seabed Area", [fill(l, c) for l, c in SBA], ncol=3)],
                "Colours = field ColCode in the SBA dataset (Schumacher et al. 2022)"))

# Bathymetrie
bathy = [("500–1,000", "#deebf7"), ("1,000–2,000", "#c6dbef"), ("2,000–3,000", "#9ecae1"),
         ("3,000–4,000", "#6baed6"), ("4,000–5,000", "#3182bd"), ("5,000–6,000", "#08519c"),
         ("> 6,000", "#08306b"), ("< 500 (excluded)", "#EFEFEF")]
L.append(render("Fig_R_bathymetry", [group("Depth (m)", [fill(l, c) for l, c in bathy], ncol=2),
                                     group(None, [line("500 m isobath", "#4D4D4D", 0.35)])]))

# EBSA-Abdeckung
cov = [("0–10", "#f1faba"), ("10–20", "#bbe4b5"), ("20–40", "#5fc1c0"), ("40–60", "#2195c0"),
       ("60–80", "#2354a3"), ("80–100", "#13266f"), ("No eligible records", "#ffffff")]
L.append(render("Fig_R1_EBSA_map", [
    group("Share of qualifying area in occupied 50-km cells (%)", [fill(l, c) for l, c in cov], ncol=2),
    group("Boundaries", [line("Other EBSAs", "#B5B5B5", 0.6), line("EEZ", "#9A9A9A", 0.6)])]))

# Datendichte
dens = [("1–9", "#c6d3ec"), ("10–99", "#97acd8"), ("100–999", "#6a87c0"), ("1,000–9,999", "#4263a6"),
        ("10,000–87,406", "#1d3f87")]
L.append(render("Fig_R1_data_density_map", [
    group("Records per 2° cell", [fill(l, c) for l, c in dens]),
    group("Boundaries", [line("EBSA", "#D35400", 0.8), line("EEZ", "#555555", 0.6, "1.2 0.8")])]))

# Artenzahl
rich = [("2–4", "#481d6f"), ("5–9", "#3e4a89"), ("10–19", "#2d718e"), ("20–49", "#20938c"),
        ("50–99", "#32b67a"), ("100–199", "#7fd34e"), ("200–366", "#dfe318")]
L.append(render("Fig_R2_richness_map", [group("Observed species per cell", [fill(l, c) for l, c in rich], ncol=2)]))

# ES50
es = [("< 20", "#440154"), ("20–25", "#414487"), ("25–30", "#2a788e"), ("30–35", "#22a884"),
      ("35–40", "#7ad151"), ("40–50", "#fde725")]
L.append(render("Fig_ES50_map", [
    group("ES50 (expected species per 50 records)", [fill(l, c) for l, c in es], ncol=2),
    group(None, [fill("< 50 records", EXCL, "#9A9A9A")])]))

# Gemeinschaftszellen
L.append(render("Fig_R3_cells_map", [
    group("Atlantic Seabed Area of community cell (n = 190)", [fill(l, c) for l, c in SBA], ncol=3),
    group(None, [fill("Excluded by bottom-gap filter", EXCL, "#9A9A9A")])]))

# Geomorphologie
prov = [("Shelf", "#d8e7c8"), ("Slope", "#a9c4de"), ("Abyss", "#e9eef4"), ("Hadal", "#2f3e66")]
L.append(render("Fig_R3_geomorph_map", [
    group("Geomorphic province", [fill(l, c) for l, c in prov]),
    group(None, [fill("Rugged features", "#B03A2E"), outline("Community cells (n = 190)")])]))

# Cluster k = 4
k4 = [("C1 shallow margin (n = 254)", "#8C510A"), ("C2 abyssal plain (n = 2,457)", "#EDA100"),
      ("C3 cold low-oxygen basin (n = 731)", "#E87BA4"), ("C4 rugged ridge and slope (n = 903)", "#1BAF7A")]
L.append(render("Fig_R4_cluster_map", [group("Environmental class", [fill(l, c) for l, c in k4]
                                                 + [outline("Not classified (bottom gap > 500 m)", KEY_STROKE, 0.3)])]))

# Terrain
ter = [("T1 smooth (n = 1,538)", "#FEE391"), ("T2 intermediate (n = 2,004)", "#EC7014"),
       ("T3 rugged (n = 803)", "#8C2D04")]
L.append(render("Fig_R4_terrain_map", [group("Terrain class", [fill(l, c) for l, c in ter])]))

# Appendix k = 5 / k = 6 (C1 brown as in the main run)
k5 = [("C1: 804 m, 4.5 °C (n = 244)", "#8C510A"), ("C2: 3,562 m, 2.6 °C (n = 661)", "#EB6834"),
      ("C3: 3,597 m, 2.5 °C (n = 1,018)", "#1BAF7A"), ("C4: 4,229 m, 2.3 °C (n = 1,890)", "#EDA100"),
      ("C5: 4,363 m, 0.9 °C (n = 532)", "#E87BA4")]
k6 = [("C1: 776 m, 4.5 °C (n = 237)", "#8C510A"), ("C2: 3,547 m, 2.6 °C (n = 645)", "#EB6834"),
      ("C3: 3,560 m, 2.5 °C (n = 985)", "#1BAF7A"), ("C4: 4,099 m, 2.3 °C (n = 1,470)", "#EDA100"),
      ("C5: 4,377 m, 0.9 °C (n = 503)", "#E87BA4"), ("C6: 4,597 m, 2.3 °C (n = 505)", "#6250D6")]
L.append(render("Fig_A_cluster_maps_k5_k6_a", [group(None, [fill(l, c) for l, c in k5])]))
L.append(render("Fig_A_cluster_maps_k5_k6_b", [group(None, [fill(l, c) for l, c in k6])]))

# Fig. 3.10 environmental predictors: unit in the title, classes numbers only, two-line titles where needed
env = {
    "a": ("Depth (m)\n ", [("500–3,000", "#c6dbef"), ("3,000–3,400", "#a5cde3"), ("3,400–3,700", "#82bbdb"),
                        ("3,700–3,900", "#5fa6d1"), ("3,900–4,200", "#3f8fc5"), ("4,200–4,400", "#2474b7"),
                        ("4,400–4,800", "#0f58a1"), ("4,800–5,600", "#08306b")]),
    "b": ("Temperature (°C)\n ", [("0.0–1.5", "#4167ad"), ("1.5–2.2", "#76afd2"), ("2.2–2.3", "#bbe1ed"),
                               ("2.3–2.4", "#f0f9db"), ("2.4–2.5", "#fee79b"), ("2.5–2.6", "#fdad60"),
                               ("2.6–2.7", "#ec5c3b"), ("2.7–10.4", "#bd1726")]),
    "c": ("Oxygen\n(µmol kg⁻¹)", [("178–221", "#481d6f"), ("221–234", "#404588"), ("234–242", "#31678e"),
                                  ("242–245", "#25848e"), ("245–248", "#1fa287"), ("248–254", "#44bf70"),
                                  ("254–263", "#8bd646"), ("263–293", "#dfe318")]),
    "d": ("log₁₀ POC flux\n(g C m⁻² d⁻¹)", [("−3.68 to −3.52", "#fffacb"), ("−3.52 to −3.41", "#feeaa1"),
                                          ("−3.41 to −3.31", "#fecf67"), ("−3.31 to −3.25", "#feaa38"),
                                          ("−3.25 to −3.17", "#f3801c"), ("−3.17 to −3.09", "#d85a09"),
                                          ("−3.09 to −3.01", "#ac3d03"), ("−3.01 to −1.55", "#792b05")]),
    "e": ("log(1 + slope)\n(slope in °)", [("0.04–0.27", "#fed89a"), ("0.27–0.36", "#fe9d6c"), ("0.36–0.45", "#f2625d"),
                                          ("0.45–0.55", "#ca3e72"), ("0.55–0.66", "#962c80"), ("0.66–0.79", "#641a80"),
                                          ("0.79–1.02", "#2f1163"), ("1.02–2.20", "#06051a")]),
    "f": ("Relief (m)\n ", [("0–90", "#fed89a"), ("90–130", "#fe9d6c"), ("130–170", "#f2625d"),
                         ("170–210", "#ca3e72"), ("210–270", "#962c80"), ("270–340", "#641a80"),
                         ("340–480", "#2f1163"), ("480–1,280", "#06051a")]),
}
for k, (t, cl) in env.items():
    L.append(render(f"Fig_R3_env_maps_{k}", [group(t, [fill(l, c) for l, c in cl])]))

for n, w, h in L:
    print(f"{n:32s} {w:6.1f} x {h:5.1f} mm")
