"""Panel 1A: treemap of carbon in life and plastics, with a zoom inset on plastics.

Generates the main 1A panel (promoted from demo v2 on 2026-11-15). The previous
treemap generator is archive/make_treemap.2026-11-15-before-inset.py and its output is
backup/1a.plastics-production.2026-11-15-before-inset.svg. demo/make_treemap_inset.py
is the earlier v1 of this layout.

Changes from the v1 demo, from the composite review on 2026-11-15:
  * Every font size is set in printed points at the 160 mm text width (PRINT_SCALE is the
    composite's mm-to-print factor), with three tiers: 7 pt headings, 6 pt names and
    values, 5 pt notes. Nothing prints below 5 pt.
  * The panel is narrower (about 200 mm instead of 258) and as tall as 1B, so the
    composite prints at a larger scale and the two panels share a bottom edge.
  * The zoom uses 1B's style: black outline on the source tile and on the inset, with
    straight connector lines, no filled wedge.
  * The plastics blues are 1B's bottle blues (#2374c5 surface, #1b5998 recycled, #a4caee
    incinerated).
  * Small groups (protists, animals) carry name and value on one external label; the
    inset's 1 Gt key moves to the top right, beside the title; the 2050 block is
    left-aligned under the animals so the inset has no empty corner.

Run: python make_treemap.py  ->  1a.plastics-production.svg and png/1a.plastics-production.png
"""
import csv
import math
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
import plastics_numbers as N  # noqa: E402

OUT = HERE / "1a.plastics-production.svg"
PNG = HERE / "png" / "1a.plastics-production.png"

# ---------------------------------------------------------------- print sizing
PRINT_SCALE = 160.0 / 412.0       # composite width ~412 mm printed at 160 mm
PT = 0.3528 / PRINT_SCALE         # source mm per printed point


def pt(p):
    return round(p * PT, 3)


H1, H2, H3 = pt(7.0), pt(6.0), pt(5.0)  # heading, name/value, note

L = N.LIFE_C
CF = N.CARBON_FRACTION
_rows = {int(r["Year"]): r for r in csv.DictReader(open(N.CSV))}
PROJ_YEAR = 2050
_p = _rows[PROJ_YEAR]
P50 = {"produced": float(_p["Total Produced"]) * CF,
       "recycled": float(_p["Total Recycled"]) * CF,
       "incinerated": float(_p["Total Incinerated"]) * CF}
P50["surface"] = P50["produced"] - P50["recycled"] - P50["incinerated"]
P26 = {"produced": N.PRODUCED_C, "recycled": N.RECYCLED_C,
       "incinerated": N.INCINERATED_C, "surface": N.REMAINING_C}

FONT = "Arial, Helvetica, sans-serif"
G = 0.8
RX = 0.9
COL = {
    "Plants":   ("#7de8a1", "#1f3a29"),
    "Bacteria": ("#c59bed", "#2e2338"),
    "Fungi":    ("#f0c5a6", "#3a2c22"),
    "Archaea":  ("#ecde97", "#7a6210"),
    "Protists": ("#7cd9de", "#1d6f75"),
    "Animals":  ("#f2b3b4", "#c23434"),
}
# 1B bottle blues
SURF, REC, INC = "#2374c5", "#1b5998", "#a4caee"
INK = "#1b5998"
ZOOM = "#000000"
ZW = 0.756                        # zoom outline and connectors, mm: same as 1B's zoom box (~0.8 pt)
LW = 0.46                         # every other line, mm: 0.5 pt at print, the usual journal minimum

# ---------------------------------------------------------------- scales and frame
PANEL_H = 151.08                  # = 1B height, so the bottoms line up
X0, Y0 = 2.0, 8.0                 # room above the treemap for the archaea label
H = PANEL_H - Y0 - 1.0
K = 24.0                          # mm^2 per Gt C
MAG = 5.0                         # inset area magnification (about 2.24x linear)
KI = K * MAG

# Squarified treemap (Bruls et al. 2000) on the W_T x H rectangle. Plants (81% of the
# carbon) is one full-width row; everything else fills a strip of squarified columns:
#     bacteria | archaea over (protists, animals) | plastics over fungi
# The strip goes along the top so plastics sits in the treemap's top-right corner, next
# to the inset (the zoom and the inset title's horizontal link need it there). Squarify
# alone would put the plastics/fungi column before the archaea one; it is moved to the
# right edge for the zoom.
TOTAL = sum(L.values()) + P26["produced"]
W_T = TOTAL * K / H
hP = L["Plants"] * K / W_T
hs = (TOTAL - L["Plants"]) * K / W_T            # strip height
yS = Y0                                         # strip on top, plants below
wB = L["Bacteria"] * K / hs
w2 = (L["Archaea"] + L["Protists"] + L["Animals"]) * K / hs
hAr = L["Archaea"] * K / w2
hRow = hs - hAr
wPr = L["Protists"] * K / hRow
w3 = (L["Fungi"] + P26["produced"]) * K / hs
hPl = P26["produced"] * K / w3
x2, x3 = X0 + wB, X0 + wB + w2

cells = {
    "Plants":   (X0, Y0 + hs, W_T, hP),
    "Bacteria": (X0, yS, wB, hs),
    "Archaea":  (x2, yS, w2, hAr),
    "Protists": (x2, yS + hAr, wPr, hRow),
    "Animals":  (x2 + wPr, yS + hAr, w2 - wPr, hRow),
    "Plastics": (x3, yS, w3, hPl),
    "Fungi":    (x3, yS + hPl, w3, hs - hPl),
}

parts = []
add = parts.append


def rect(x, y, w, h, fill, inset=True, extra=""):
    if inset:
        x, y, w, h = x + G / 2, y + G / 2, w - G, h - G
    add(f'<rect x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}" rx="{RX}" '
        f'fill="{fill}"{extra}/>')
    return x, y, w, h


def text(x, y, s, size, fill, anchor="middle", weight="normal", rotate=False, style=""):
    tr = f' transform="rotate(-90 {x:.2f} {y:.2f})"' if rotate else ""
    st = f' font-style="{style}"' if style else ""
    add(f'<text x="{x:.2f}" y="{y:.2f}" font-family="{FONT}" font-size="{size}" '
        f'font-weight="{weight}" text-anchor="{anchor}" fill="{fill}"{st}{tr}>{s}</text>')


def line(x1, y1, x2, y2, stroke, sw=0.25):
    add(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
        f'stroke="{stroke}" stroke-width="{sw}"/>')


def gt(v):
    return f"{v:.1f}".rstrip("0").rstrip(".") + " Gt"


CAP = 0.716                       # Arial cap height, em

# ---------------------------------------------------------------- treemap
drawn = {}
for n, c in cells.items():
    drawn[n] = rect(*c, SURF if n == "Plastics" else COL[n][0])

x, y, w, h = drawn["Plants"]
text(x + w / 2, y + h / 2 - 1.0, "Plants", H1 * 1.15, COL["Plants"][1], weight="bold")
text(x + w / 2, y + h / 2 + H1 * 1.3, gt(L["Plants"]), H2 * 1.15, COL["Plants"][1])

x, y, w, h = drawn["Bacteria"]
text(x + w / 2, y + h / 2 - 0.6, "Bacteria", H1, COL["Bacteria"][1], weight="bold")
text(x + w / 2, y + h / 2 + H2 * 1.25, gt(L["Bacteria"]), H2, COL["Bacteria"][1])

PT_ = drawn["Plastics"]


def callout(n, xl, y_from, y_to):
    """Vertical leader from a tile edge to a label that ends just left of the leader."""
    line(xl, y_from, xl, y_to, COL[n][1], LW)
    add(f'<text x="{xl - 1.0:.2f}" y="{y_to + H2 * CAP / 2:.2f}" font-family="{FONT}" '
        f'font-size="{H2}" text-anchor="end" fill="{COL[n][1]}">'
        f'<tspan font-weight="bold">{n}</tspan> {gt(L[n])}</text>')


# archaea is on the strip's top edge: leader up, label above the treemap
x, y, w, h = drawn["Archaea"]
callout("Archaea", x + w / 2, y, Y0 - 3.6)

# protists, animals and fungi touch the plants box: leaders down into it, as a
# staircase so each label ends left of its own leader and clears the others
y_edge = Y0 + hs - G / 2
step = H2 * 1.3
for i, n in enumerate(("Protists", "Animals", "Fungi")):
    x, y, w, h = drawn[n]
    callout(n, x + w / 2, y + h, y_edge + 4.5 + i * step)

# 1 Gt key, bottom left of the plants box
ks = math.sqrt(K)
kx, ky = X0 + 4.0, Y0 + H - 4.0 - ks
rect(kx, ky, ks, ks, "#555555", inset=False)
text(kx + ks + 1.8, ky + ks / 2 + H2 * CAP / 2, "= 1 Gt of carbon", H2, "#1f3a29", anchor="start")

# ---------------------------------------------------------------- inset geometry
GAPZ = 17.0                       # room for the zoom label between tile and inset
IX = X0 + W_T + GAPZ
# frame on the same lines as the tiles' top and bottom edges (tiles are inset G/2);
# the zoom outline on the plastics tile sits on the tile edge too, so both strokes
# straddle the same y and the top connector is exactly horizontal
IY = Y0 + G / 2
PAD = 4.0
sideA = math.sqrt(L["Animals"] * KI)
s26 = math.sqrt(P26["produced"] * KI)
s50 = math.sqrt(P50["produced"] * KI)
LABW = 24.0
ROW1_X = PAD + sideA + 11.5                    # block x offset (animals to its left), both rows; wide enough
                                               # for the bold "4.8×" with clearance from the 2050 dashed outline
IW = max(ROW1_X + s26 + 1.6 + LABW, ROW1_X + s50 + 1.4) + PAD
IH = H - G


def block(bx, by, d, side, dashed=False, inside=False):
    wS = d["surface"] * KI / side
    wC = (d["recycled"] + d["incinerated"]) * KI / side
    hRe = d["recycled"] * KI / wC
    hIn = d["incinerated"] * KI / wC
    op = ""                                       # 2050 is marked by its dashed outline only
    s = rect(bx, by, wS - G / 2, side, SURF, inset=False, extra=op)
    cx = bx + wS + G / 2
    rect(cx, by, wC - G / 2, hRe - G / 2, REC, inset=False, extra=op)
    rect(cx, by + hRe + G / 2, wC - G / 2, hIn - G / 2, INC, inset=False, extra=op)
    if dashed:
        add(f'<rect x="{bx - 1.0:.3f}" y="{by - 1.0:.3f}" width="{side + 2.0:.3f}" '
            f'height="{side + 2.0:.3f}" rx="{RX + 0.8}" fill="none" stroke="{INK}" '
            f'stroke-width="{LW}" stroke-dasharray="1.6 1.0"/>')
    sx_ = bx + (wS - G / 2) / 2
    text(sx_, by + side / 2 + H3 * CAP / 2, gt(d["surface"]), H3, "#ffffff", weight="bold")
    text(sx_, by + side - 2.2, "Surface", H3, "#ffffff")
    lx = bx + side + (2.4 if dashed else 1.6)
    if inside:                                    # boxes are wide enough: label inside
        mx = cx + (wC - G / 2) / 2
        for (yy, hh, v, word, ink) in ((by, hRe - G / 2, d["recycled"], "Recycled", "#ffffff"),
                                       (by + hRe + G / 2, hIn - G / 2, d["incinerated"], "Incinerated", INK)):
            yc = yy + hh / 2
            text(mx, yc - 0.3, gt(v), H2, ink, weight="bold")
            text(mx, yc + H3 * 1.15, word, H3, ink)
        return s, lx
    text(lx, by + H2 * CAP + 0.4, gt(d["recycled"]), H2, INK, anchor="start", weight="bold")
    text(lx, by + H2 * CAP + 0.4 + H3 * 1.25, "Recycled", H3, INK, anchor="start")
    yi = max(by + hRe + H2 * CAP + 0.4, by + H2 * CAP + 0.4 + H3 * 1.25 + H2 * 1.4)
    text(lx, yi, gt(d["incinerated"]), H2, INK, anchor="start", weight="bold")
    text(lx, yi + H3 * 1.25, "Incinerated", H3, INK, anchor="start")
    return s, lx


# zoom: black outline on the tile and the frame, straight connectors (as in 1B)
px, py, pw, ph = PT_
line(px + pw, py, IX, IY, ZOOM, ZW)
line(px + pw, py + ph, IX, IY + IH, ZOOM, ZW)
add(f'<rect x="{px:.3f}" y="{py:.3f}" width="{pw:.3f}" height="{ph:.3f}" '
    f'rx="{RX}" fill="none" stroke="{ZOOM}" stroke-width="{ZW}"/>')
zx = (px + pw + IX) / 2
zy = py + ph + 9.0                               # inside the wedge, below the title link
for i, word in enumerate(("Inset", f"{MAG:g}×", "area")):  # short lines: the gap is ~15 mm
    text(zx, zy + i * H3 * 1.15, word, H3, "#333333", style="italic")

add(f'<rect x="{IX:.2f}" y="{IY:.2f}" width="{IW:.2f}" height="{IH:.2f}" rx="0.6" '
    f'fill="#ffffff" stroke="{ZOOM}" stroke-width="{ZW}"/>')

# inset key, top right
kis = math.sqrt(KI)
kix = IX + IW - PAD - kis
kiy = IY + PAD - 0.6
rect(kix, kiy, kis, kis, "#555555", inset=False)
text(kix - 1.4, kiy + kis / 2 + H3 * CAP / 2, "1 Gt =", H3, "#333333", anchor="end")

add('<defs><linearGradient id="zoomA" x1="0" y1="0" x2="1" y2="0">'
    f'<stop offset="0" stop-color="{COL["Animals"][0]}" stop-opacity="0.9"/>'
    f'<stop offset="1" stop-color="{SURF}" stop-opacity="0.25"/></linearGradient></defs>')

SUB = H2 * 1.35                                  # title baseline to subtitle baseline
HEAD_GAP = 4.2                                   # subtitle baseline to block top
bx = IX + ROW1_X


def section(title_y, d, side, subtitle, dashed=False, title=None, animals_label=True):
    """Two-line heading, then animals -> surface comparison and the split block."""
    if title is None:                            # two lines: "Plastics N Gt" over the subtitle
        text(IX + PAD, title_y, f"Plastics {gt(d['produced'])}", H1, INK, anchor="start", weight="bold")
        text(IX + PAD, title_y + SUB, subtitle, H2, INK, anchor="start")
        by = title_y + SUB + HEAD_GAP
    else:                                        # one promoted line
        text(IX + PAD, title_y, title, H1, INK, anchor="start", weight="bold")
        by = title_y + HEAD_GAP + 1.0
    (sx, sy, sw, sh), _ = block(bx, by, d, side, dashed=dashed, inside=dashed)
    ax = IX + PAD
    ay = sy + sh / 2 - sideA / 2
    add(f'<polygon points="{ax + sideA:.2f},{ay:.2f} {sx:.2f},{sy:.2f} {sx:.2f},{sy + sh:.2f} '
        f'{ax + sideA:.2f},{ay + sideA:.2f}" fill="url(#zoomA)"/>')
    rect(ax, ay, sideA, sideA, COL["Animals"][0], inset=False)
    text(ax + sideA / 2, ay + sideA / 2 + H3 * CAP / 2, gt(L["Animals"]), H3,
         COL["Animals"][1], weight="bold")
    if animals_label:                            # named once, in the 2026 row
        text(ax + sideA / 2, ay - 1.8, "Animals", H2, COL["Animals"][1], weight="bold")
    edge = sx - 1.0 if dashed else sx            # 2050: the dashed outline sits 1 mm outside the block
    text((ax + sideA + edge) / 2, ay + sideA / 2 + H3 * CAP / 2,
         f'{d["surface"] / L["Animals"]:.1f}×', H3, "#333333", weight="bold")
    return by


# produced to 2026: title joined to the treemap tile by a horizontal line
t26 = IY + PAD + H1 * CAP
tly = t26 - H1 * CAP / 2
line(px + pw, tly, IX + PAD - 1.2, tly, SURF, LW)
by26 = section(t26, P26, s26, f"Produced by {N.YEAR}")

# projected by 2050, anchored to the bottom of the frame
# the 2050 section hangs off the divider exactly as the 2026 section hangs off the frame
# top (title PAD + cap height below it); leftover space is split evenly above the
# divider and below the 2050 block
head50 = PAD + H1 * CAP + HEAD_GAP + 1.0         # divider -> 2050 block top
gap = (IY + IH - (by26 + s26) - head50 - s50 - 1.0) / 2
ydiv = by26 + s26 + gap
t50 = ydiv + PAD + H1 * CAP
section(t50, P50, s50, None, dashed=True, animals_label=False,
        title=f"{gt(P50['produced'])} projected by {PROJ_YEAR}")

# dotted divider halfway between the 2026 block and the 2050 title
add(f'<line x1="{IX + PAD:.2f}" y1="{ydiv:.2f}" x2="{IX + IW - PAD:.2f}" y2="{ydiv:.2f}" '
    f'stroke="#555555" stroke-width="{LW}" stroke-dasharray="2.0 1.2"/>')

W = IX + IW + 1.0
Ht = PANEL_H
OUT.write_text(f'<?xml version="1.0" encoding="UTF-8"?>\n'
               f'<svg xmlns="http://www.w3.org/2000/svg" width="{W:.2f}mm" height="{Ht:.2f}mm" '
               f'viewBox="0 0 {W:.2f} {Ht:.2f}">\n<rect width="100%" height="100%" fill="#ffffff"/>\n'
               + "\n".join(parts) + "\n</svg>\n")
print(OUT, f"{W:.1f} x {Ht:.1f} mm; tiers {H1}/{H2}/{H3} mm = 7/6/5 pt at print")
if shutil.which("rsvg-convert"):
    subprocess.run(["rsvg-convert", "-d", "300", "-p", "300", "-o", str(PNG), str(OUT)], check=True)
