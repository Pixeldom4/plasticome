"""Demo: panel 1A as one treemap of carbon mass with plastics as a tile, plus a zoom inset.

The treemap holds every group on one scale (K mm^2 per Gt C): plants, bacteria,
fungi, archaea, protists, animals and plastics (all plastic produced to 2026).
The plastics tile opens into an inset drawn at a larger scale (MAG times the
area) that shows what happened to that plastic (surface = landfill,
environment or in use; recycled; incinerated) next to animals at the same
inset scale, and the 2050 projection split the same way.

Numbers from ../plastics_numbers.py (2026) and ../input/product-to-year.csv (2050).

Run: python make_treemap_inset.py  ->  demo.treemap-inset.svg (+ .png if rsvg-convert exists)
"""
import csv
import math
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import plastics_numbers as N  # noqa: E402

OUT = HERE / "demo.treemap-inset.svg"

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
G = 0.8                  # gap between tiles, mm
RX = 0.9                 # corner radius, mm

COL = {  # fill, label ink (same palette as the main 1A panel)
    "Plants":   ("#7de8a1", "#1f3a29"),
    "Bacteria": ("#c59bed", "#2e2338"),
    "Fungi":    ("#f0c5a6", "#3a2c22"),
    "Archaea":  ("#ecde97", "#a8861a"),
    "Protists": ("#7cd9de", "#23868e"),
    "Animals":  ("#f2b3b4", "#d03b3b"),
}
BLUE, BLUE_LT, BLUE_DK, BLUE_PALE = "#2a5fa0", "#7db3e8", "#1b5998", "#d2e3f5"
GREY = "#6b6b6b"

# ---------------------------------------------------------------- scales
K = 27.0                 # mm^2 per Gt C in the treemap
MAG = 5.0                # inset area magnification (about 2.24x linear)
KI = K * MAG

# ---------------------------------------------------------------- treemap layout
X0, Y0, H = 6.0, 8.0, 124.0
TOTAL = sum(L.values()) + P26["produced"]
wP = L["Plants"] * K / H
wR = (TOTAL - L["Plants"]) * K / H
xR = X0 + wP

# right column, top to bottom:
#   row 1: fungi | plastics          (plastics sits top right, next to the inset)
#   protists, archaea, animals as full-width rows, so all three touch the plants box and
#   take a straight leader without crossing another tile
#   bacteria
r1 = L["Fungi"] + P26["produced"]
h1 = r1 * K / wR
wFu = L["Fungi"] * K / h1
hPr = L["Protists"] * K / wR
hAr = L["Archaea"] * K / wR
hAn = L["Animals"] * K / wR
hB = L["Bacteria"] * K / wR

cells = {
    "Plants":   (X0, Y0, wP, H),
    "Fungi":    (xR, Y0, wFu, h1),
    "Plastics": (xR + wFu, Y0, wR - wFu, h1),
    "Protists": (xR, Y0 + h1, wR, hPr),
    "Archaea":  (xR, Y0 + h1 + hPr, wR, hAr),
    "Animals":  (xR, Y0 + h1 + hPr + hAr, wR, hAn),
    "Bacteria": (xR, Y0 + h1 + hPr + hAr + hAn, wR, hB),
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


def line(x1, y1, x2, y2, stroke, sw=0.25, extra=""):
    add(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
        f'stroke="{stroke}" stroke-width="{sw}"{extra}/>')


def gt(v):
    return f"{v:.1f}".rstrip("0").rstrip(".") + " Gt"


# ---------------------------------------------------------------- treemap tiles
drawn = {}
for n, c in cells.items():
    fill = BLUE_LT if n == "Plastics" else COL[n][0]
    drawn[n] = rect(*c, fill)

x, y, w, h = drawn["Plants"]
text(x + w / 2, y + h / 2 - 1.0, "Plants", 10.4, COL["Plants"][1])
text(x + w / 2, y + h / 2 + 10.6, gt(L["Plants"]), 8.0, COL["Plants"][1])

x, y, w, h = drawn["Bacteria"]
text(x + w / 2 - 1.0, y + h / 2, "Bacteria", 8.0, COL["Bacteria"][1], rotate=True)
text(x + w / 2 + 5.2, y + h / 2, gt(L["Bacteria"]), 5.6, COL["Bacteria"][1], rotate=True)

x, y, w, h = drawn["Fungi"]
text(x + w / 2 + 0.4, y + h / 2, "Fungi", 4.4, COL["Fungi"][1], rotate=True)
text(x + w / 2 + 4.6, y + h / 2, gt(L["Fungi"]), 3.2, COL["Fungi"][1], rotate=True)

x, y, w, h = drawn["Plastics"]
PT = (x, y, w, h)

# protists, archaea and animals: "Name N Gt" on a straight leader from the plants box
# (the rows are too thin for a value inside)
lab_end = X0 + wP - 3.0
for n in ("Protists", "Archaea", "Animals"):
    x, y, w, h = drawn[n]
    cy = y + h / 2
    add(f'<text x="{lab_end:.2f}" y="{cy + 1.5:.2f}" font-family="{FONT}" font-size="4.4" '
        f'text-anchor="end" fill="{COL[n][1]}">{n} <tspan font-size="3.4">{gt(L[n])}</tspan></text>')
    line(lab_end + 0.8, cy, x + 1.6, cy, COL[n][1], 0.22)

# main scale key, bottom of the plants box
ks = math.sqrt(K)
kx, ky = X0 + 4.0, Y0 + H - 4.0 - ks
rect(kx, ky, ks, ks, "#676767", inset=False)
text(kx + ks + 2.0, ky + ks / 2 + 1.5, "= 1 Gt of carbon", 4.4, "#1f3a29", anchor="start")

# ---------------------------------------------------------------- inset
IX = X0 + wP + wR + 16.0          # inset frame left edge
IY = Y0
PAD = 5.0
ROWGAP = 11.0
LABW = 22.0                       # room for side labels right of each block
sideA = math.sqrt(L["Animals"] * KI)
s26 = math.sqrt(P26["produced"] * KI)
s50 = math.sqrt(P50["produced"] * KI)
COLW_X = PAD + sideA + 11.0       # x offset where the plastic blocks start
IW = COLW_X + s50 + LABW + PAD - 2.0
IH = H


def block(bx, by, d, side, alpha=1.0, dashed=False):
    """Plastic square split into surface | recycled over incinerated. Returns surface rect."""
    wS = d["surface"] * KI / side
    wC = (d["recycled"] + d["incinerated"]) * KI / side
    hRe = d["recycled"] * KI / wC
    hIn = d["incinerated"] * KI / wC
    op = f' fill-opacity="{alpha}"' if alpha < 1 else ""
    s = rect(bx, by, wS - G / 2, side, BLUE_LT, inset=False, extra=op)
    cx = bx + wS + G / 2
    rect(cx, by, wC - G / 2, hRe - G / 2, BLUE_DK, inset=False, extra=op)
    rect(cx, by + hRe + G / 2, wC - G / 2, hIn - G / 2, BLUE_PALE, inset=False, extra=op)
    if dashed:
        add(f'<rect x="{bx - 1.0:.3f}" y="{by - 1.0:.3f}" width="{side + 2.0:.3f}" '
            f'height="{side + 2.0:.3f}" rx="{RX + 0.8}" fill="none" stroke="{BLUE_DK}" '
            f'stroke-width="0.35" stroke-dasharray="1.6 1.0"/>')
    text(bx + (wS - G / 2) / 2, by + side / 2 + 1.3, gt(d["surface"]), 4.0, BLUE_DK)
    text(bx + (wS - G / 2) / 2, by + side - 2.4, "Surface", 3.0, BLUE_DK)
    lx = bx + side + (2.4 if dashed else 1.6)
    text(lx, by + 3.0, gt(d["recycled"]), 3.4, BLUE, anchor="start")
    text(lx, by + 7.2, "Recycled", 3.4, BLUE, anchor="start")
    text(lx, by + hRe + 3.6, gt(d["incinerated"]), 3.4, BLUE, anchor="start")
    text(lx, by + hRe + 7.8, "Incinerated", 3.4, BLUE, anchor="start")
    return s


# zoom wedge from the treemap tile to the inset frame
px, py, pw, ph = PT
add(f'<polygon points="{px + pw:.2f},{py:.2f} {IX:.2f},{IY:.2f} {IX:.2f},{IY + IH:.2f} '
    f'{px + pw:.2f},{py + ph:.2f}" fill="{BLUE_PALE}" fill-opacity="0.45"/>')
line(px + pw, py, IX, IY, BLUE_LT, 0.25)
line(px + pw, py + ph, IX, IY + IH, BLUE_LT, 0.25)
add(f'<rect x="{px - 0.2:.2f}" y="{py - 0.2:.2f}" width="{pw + 0.4:.2f}" height="{ph + 0.4:.2f}" '
    f'rx="{RX}" fill="none" stroke="{BLUE_DK}" stroke-width="0.45"/>')
# zoom label in the expansion wedge, between the tile and the frame
zx = IX - 7.6                                    # right-hand side of the wedge
zy = py + ph - 4.0                               # above the wedge's lower edge
text(zx, zy - 1.8, "Inset", 3.4, BLUE_DK, style="italic")
text(zx, zy + 2.4, f"{MAG:g}× zoom", 3.4, BLUE_DK, style="italic")

# frame
add(f'<rect x="{IX:.2f}" y="{IY:.2f}" width="{IW:.2f}" height="{IH:.2f}" rx="2.0" '
    f'fill="#f7fafd" stroke="{BLUE_LT}" stroke-width="0.35"/>')

# inset title, top left, joined to the treemap tile by a horizontal line
tty = IY + 7.0                                   # title baseline
tly = tty - 1.7                                  # line at the title's mid-height (inside the tile)
line(px + pw, tly, IX + PAD - 1.4, tly, BLUE_DK, 0.3)
text(IX + PAD, tty, f"Plastics {gt(P26['produced'])}", 5.2, BLUE_DK, anchor="start", weight="bold")

# row 1: 2026, with animals for comparison
bx = IX + COLW_X
by26 = IY + PAD + 13.0
sx, sy, sw, sh = block(bx, by26, P26, s26)
# heading with a bracket down to the 2026 block (as in the main 1A panel)
bx0, bx1, bry = bx, bx + s26, by26 - 2.0
bmid = (bx0 + bx1) / 2
add(f'<path d="M{bx0:.2f},{bry + 1.0:.2f} V{bry:.2f} H{bx1:.2f} V{bry + 1.0:.2f} '
    f'M{bmid:.2f},{bry:.2f} V{bry - 0.9:.2f}" fill="none" stroke="{BLUE}" stroke-width="0.25"/>')
text(bmid, by26 - 4.6, f"Produced to {N.YEAR}", 4.4, BLUE_DK, weight="bold")

ax = IX + PAD
ay = sy + sh / 2 - sideA / 2
add('<defs><linearGradient id="zoomA" x1="0" y1="0" x2="1" y2="0">'
    f'<stop offset="0" stop-color="{COL["Animals"][0]}" stop-opacity="0.85"/>'
    f'<stop offset="1" stop-color="{BLUE_LT}" stop-opacity="0.25"/></linearGradient></defs>')
add(f'<polygon points="{ax + sideA:.2f},{ay:.2f} {sx:.2f},{sy:.2f} {sx:.2f},{sy + sh:.2f} '
    f'{ax + sideA:.2f},{ay + sideA:.2f}" fill="url(#zoomA)"/>')
rect(ax, ay, sideA, sideA, COL["Animals"][0], inset=False)
text(ax + sideA / 2, ay + sideA / 2 + 1.3, gt(L["Animals"]), 3.6, COL["Animals"][1])
text(ax + sideA / 2, ay - 2.0, "Animals", 4.0, COL["Animals"][1])
text((ax + sideA + sx) / 2, ay + sideA / 2 + 1.0,
     f'{P26["surface"] / L["Animals"]:.1f}×', 3.0, GREY, style="italic")

# row 2: 2050 projection, same inset scale
by50 = by26 + s26 + ROWGAP
text(bx, by50 - 4.4, f"Projected production to {PROJ_YEAR}", 4.4, BLUE_DK, anchor="start", weight="bold")
block(bx, by50, P50, s50, alpha=0.75, dashed=True)
text(bx + s50 + 2.4, by50 + s50 - 0.8, f"{gt(P50['produced'])} total", 3.4, BLUE_DK,
     anchor="start", weight="bold")

# inset key and scale note, bottom left of the frame
kis = math.sqrt(KI)
kix, kiy = IX + PAD, IY + IH - PAD - kis - 4.0
rect(kix, kiy, kis, kis, "#676767", inset=False)
text(kix + kis / 2, kiy + kis + 3.6, "= 1 Gt", 3.4, "#333333")

W = IX + IW + 4.0
Ht = Y0 + H + 6.0
OUT.write_text(f'<?xml version="1.0" encoding="UTF-8"?>\n'
               f'<svg xmlns="http://www.w3.org/2000/svg" width="{W:.1f}mm" height="{Ht:.1f}mm" '
               f'viewBox="0 0 {W:.2f} {Ht:.2f}">\n<rect width="100%" height="100%" fill="#ffffff"/>\n'
               + "\n".join(parts) + "\n</svg>\n")
print(OUT, f"{W:.0f} x {Ht:.0f} mm")
print(f"2026 {P26} \n2050 {P50}")
if shutil.which("rsvg-convert"):
    png = OUT.with_suffix(".png")
    subprocess.run(["rsvg-convert", "-d", "300", "-p", "300", "-o", str(png), str(OUT)], check=True)
    print(png)
