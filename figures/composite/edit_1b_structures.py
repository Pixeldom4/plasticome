#!/usr/bin/env python3
"""One-off edit of 1B (2026-11-15): enlarge the chemical structures and stretch the zoom
box to line up with panel 1A's inset frame in the Figure 1 composite.

Edits the ROOT panel, plasticome/figures/intro.enzymatic-solution/1b.enzymatic-solution.svg,
in place. Propagate afterwards: copy the root to petadex-manuscript/figure-svgs/ and rebuild
the composite (build_fig1_composite.py --manuscript does both). The root was synced from
the manuscript copy first (backup in ../intro.enzymatic-solution/backup/).
Only attributes are rewritten (by regex), so Inkscape's formatting and ids are kept.
Refuses to run twice: it checks that the zoom box is still at its original position.

Structures (the visible copy; 1B also holds an off-page copy at a larger scale). All four
get the same factor, so the polymer and the monomers keep their sizes relative to each
other. 1.4 is the most PET can take between the chain and the MHET label.
    PET   g25-7   right-aligned, below its label
    MHET  g22-1   centred under its label
    TPA   g15-4   centred under its label
    EG    g23-1   centred under its label

Box: rect8-3-6 grows 7.4 mm up and down (the same amount, so the contents stay centred),
and the two zoom connectors (path16-9, path18-5) move to its new corners.
"""
import re
import xml.etree.ElementTree as ET
from pathlib import Path

SVG = Path(__file__).resolve().parent.parent / "intro.enzymatic-solution" / "1b.enzymatic-solution.svg"
OX, OY = 9.4498, 12.9151               # viewBox origin: page coords + this = user coords

# 1A inset frame in composite coords is y 21.4 to 162.68 (panel a at y 13, frame at
# Y0 + G/2 = 8.4, height H - G = 141.28); panel b sits at y 13 with this viewBox origin
BOX_Y = 21.4 - 13.0 + OY
BOX_H = 141.28

SCALE = 1.4                            # one factor for all four structures
# id: (page bbox x, y, w, h before), scale, unused
PLAN = {
    "g25-7": ((149.5, 29.2, 33.4, 14.5), SCALE, None),         # PET
    "g22-1": ((145.8, 64.0, 30.8, 11.2), SCALE, None),         # MHET
    "g15-4": ((70.1, 92.7, 24.1, 10.5), SCALE, None),          # TPA
    "g23-1": ((155.5, 94.2, 18.8, 5.2), SCALE, None),          # EG
}
LABEL_CENTRE = {"g22-1": 161.2, "g15-4": 82.4, "g23-1": 164.9}   # centre under its label
TOPS = {"g25-7": 31.4, "g22-1": 63.2, "g15-4": 92.2, "g23-1": 94.0}
PET_RIGHT = 188.6


def mul(m, n):
    a, b, c, d, e, f = m
    a2, b2, c2, d2, e2, f2 = n
    return (a * a2 + c * b2, b * a2 + d * b2, a * c2 + c * d2, b * c2 + d * d2,
            a * e2 + c * f2 + e, b * e2 + d * f2 + f)


def inv(m):
    a, b, c, d, e, f = m
    det = a * d - b * c
    return (d / det, -b / det, -c / det, a / det, (c * f - d * e) / det, (b * e - a * f) / det)


def parse(s):
    m = (1, 0, 0, 1, 0, 0)
    for name, args in re.findall(r"(\w+)\s*\(([^)]*)\)", s or ""):
        v = [float(x) for x in re.split(r"[\s,]+", args.strip()) if x]
        t = {"translate": lambda: (1, 0, 0, 1, v[0], v[1] if len(v) > 1 else 0),
             "scale": lambda: (v[0], 0, 0, v[-1], 0, 0),
             "matrix": lambda: tuple(v)}[name]()
        m = mul(m, t)
    return m


def main():
    text = SVG.read_text()
    box_tag = re.search(r'<rect\b[^>]*?\bid="rect8-3-6"[^>]*?/>', text, re.S).group(0)
    y0 = float(re.search(r'\sy="([\d.]+)"', box_tag).group(1))
    if abs(y0 - 28.672504) > 1e-3:
        raise SystemExit(f"rect8-3-6 y is {y0}, not the original 28.6725: already edited?")

    root = ET.fromstring(text)
    parent = {c: p for p in root.iter() for c in p}
    idx = {e.get("id"): e for e in root.iter()}

    def ctm_of_parent(el):
        chain, p = [], parent.get(el)
        while p is not None and p is not root:
            chain.append(p)
            p = parent.get(p)
        m = (1, 0, 0, 1, 0, 0)
        for g in reversed(chain):
            m = mul(m, parse(g.get("transform")))
        return m

    for gid, ((x, y, w, h), s, _) in PLAN.items():
        if gid == "g25-7":
            nx = PET_RIGHT - w * s
        else:
            nx = LABEL_CENTRE[gid] - w * s / 2
        ny = TOPS[gid]
        # scale about the bbox corner in user coords: X' = s (X - x0) + nx
        S = (s, 0, 0, s, (nx + OX) - s * (x + OX), (ny + OY) - s * (y + OY))
        el = idx[gid]
        P = ctm_of_parent(el)
        T = parse(el.get("transform"))
        new = mul(inv(P), mul(S, mul(P, T)))
        mat = "matrix(" + ",".join(f"{v:.8g}" for v in new) + ")"
        pat = re.compile(rf'(<g\b[^>]*?\bid="{re.escape(gid)}"[^>]*?>)', re.S)
        tag = pat.search(text).group(1)
        if "transform=" in tag:
            tag2 = re.sub(r'transform="[^"]*"', f'transform="{mat}"', tag)
        else:
            tag2 = tag.replace(f'id="{gid}"', f'id="{gid}"\n       transform="{mat}"')
        text = text.replace(tag, tag2)
        print(f"{gid}: x{s:.2f}  -> page bbox {nx:.1f},{ny:.1f} {w * s:.1f}x{h * s:.1f}")

    def set_attr(eid, attr, val):
        nonlocal text
        pat = re.compile(rf'(<\w+\b[^>]*?\bid="{re.escape(eid)}"[^>]*?/?>)', re.S)
        tag = pat.search(text).group(1)
        tag2 = re.sub(rf'(\s){attr}="[^"]*"', rf'\g<1>{attr}="{val}"', tag)
        assert tag2 != tag, (eid, attr)
        text = text.replace(tag, tag2)

    set_attr("rect8-3-6", "y", f"{BOX_Y:.6f}")
    set_attr("rect8-3-6", "height", f"{BOX_H:.6f}")
    set_attr("path16-9", "d", f"M 66.879501,{BOX_Y:.6f} 49.920503,41.227808")
    set_attr("path18-5", "d", f"M 49.479119,49.954877 66.879501,{BOX_Y + BOX_H:.6f}")
    SVG.write_text(text)
    print(f"box y {BOX_Y:.3f}, height {BOX_H}; wrote {SVG}")


if __name__ == "__main__":
    main()
