"""Build demo/1b.enzymatic-solution.mhetase-demo.svg from the 1B root.

Adds the IsMHETase step (MHET -> TPA + EG) next to the second arrow, at the same size as
IsPETase, in red (#dd3c3c) together with the MHET cut line it makes. The flow inside the
zoom box is re-spaced so each enzyme sits beside its own arrow, and the empty space above
the PET chain and below Biomass/Recycling drops to MARGIN mm. The zoom box itself does not
move (it is aligned with panel a's inset in the Figure 1 composite).

Usage: python demo/make_mhetase_demo.py   (from intro.enzymatic-solution/)
"""
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent / "1b.enzymatic-solution.svg"
OUT = HERE / "1b.enzymatic-solution.mhetase-demo.svg"
RED = "#dd3c3c"
X = 132.6806                       # flow column x

# Root geometry (page mm), read off the root on 2026-11-15
BOX_TOP, BOX_BOT = 20.94, 162.97   # zoom box rect8-3-6, inner extent
A_TOP = 33.10                      # top of the PET cut lines
CHAIN_BOT = 47.24
D_BOT = 149.15                     # bottom of the Biomass/Recycling row
ICON_TOP = 57.86                   # IsPETase blob top; blob is 13.31 mm tall
STACK = 13.31 + 5.73               # icon top -> label baseline
LABEL_Y = 76.904037                # IsPETase label baseline
MHET_CUT = (64.991617, 82.741884)  # MHET cut line, top and bottom
PLUS_TOP, PLUS_BOT = 101.43, 108.73
STEM_GAP = 113.02732 - PLUS_BOT    # plus -> stem top
TIP_GAP1 = MHET_CUT[0] - 63.13128  # arrow 1 tip -> MHET cut top
TIP_GAP2 = PLUS_TOP - 95.417117    # arrow 2 tip -> plus top
TAIL_GAP2 = 83.605556 - MHET_CUT[1]

MARGIN = 5.0
ARROW = 20.0                       # both down arrows; >= the enzyme stack (19 mm) so it centres beside them

sA = BOX_TOP + MARGIN - A_TOP                      # PET row
sD = BOX_BOT - MARGIN - D_BOT                      # Biomass / Recycling row and the fork
a1_tip = MHET_CUT[0] - TIP_GAP1                    # MHET row stays where it is
a1_top = a1_tip - ARROW
a2_top = MHET_CUT[1] + TAIL_GAP2
a2_tip = a2_top + ARROW
sC = (a2_tip + TIP_GAP2) - PLUS_TOP                # products row
assert a1_top - (CHAIN_BOT + sA) > 2.5, "arrow 1 runs into the PET chain"

BANDS = {
    sA: "path13-5-5 rect13-9-5 path13-5-3-4 rect13-9-6-8 path13-5-6-2 rect13-9-7-6 "
        "path12-77 path12-5-9 path12-7-9 path12-3-4 path12-5-8-5 path12-7-8-6 g24-5 "
        "path15-1-6-8 path15-1-6-4-9",
    sC: "g30-6 path13-0-9-8 g17-1 rect13-6-2-1 g29-2",
    sD: "text5-5-5-4-3-5 path80-2 path81-6 g19-6 g5-4 path15-1-9-3-1-8-0",
}

s = ROOT.read_text()


def span(i):
    """Start/end of the element with id i, including its children."""
    k = s.find(f'id="{i}"')
    assert k > 0, i
    st = max(s.rfind("<", 0, k), 0)
    while s[st + 1] == "/" or s[st:st + 4] == "<!--":
        st = s.rfind("<", 0, st)
    tag = re.match(r"<([\w:]+)", s[st:]).group(1)
    head_end = s.find(">", k)
    if s[head_end - 1] == "/":
        return st, head_end + 1, tag
    depth, pos = 0, st
    for m in re.finditer(rf"<{tag}\b|</{tag}>", s[st:]):
        depth += -1 if m.group(0).startswith("</") else 1
        if depth == 0:
            return st, st + m.end(), tag
    raise ValueError(i)


def translate(i, dy):
    """Prepend translate(0,dy) to the element's own transform."""
    global s
    st, en, _ = span(i)
    head_end = s.find(">", st)
    head = s[st:head_end]
    if 'transform="' in head:
        head2 = head.replace('transform="', f'transform="translate(0,{dy:.6f}) ', 1)
    else:
        head2 = head.replace(f'id="{i}"', f'id="{i}"\n       transform="translate(0,{dy:.6f})"', 1)
    s = s[:st] + head2 + s[head_end:]


def set_d(i, d):
    global s
    st, en, _ = span(i)
    el = s[st:en]
    s = s[:st] + re.sub(r'\bd="[^"]*"', f'd="{d}"', el, count=1) + s[en:]


for dy, ids in BANDS.items():
    for i in ids.split():
        translate(i, dy)

# arrows and stem
set_d("path15-1-68", f"M {X},{a1_tip:.5f} V {a1_top:.5f}")
set_d("path15-1-9-8", f"M {X},{a2_tip:.5f} V {a2_top:.5f}")
set_d("path15-1-9-3-1-9", f"M {X},{124.83888 + sD:.5f} V {PLUS_BOT + sC + STEM_GAP:.5f}")

# MHET cut line in the MHETase red
st, en, _ = span("path15-1-6-7-3-0")
s = s[:st] + s[st:en].replace("stroke:#ddb23c", f"stroke:{RED}") + s[en:]

# enzymes: each stack (icon + label) centred beside its arrow
pet_top = (a1_top + a1_tip) / 2 - STACK / 2
mh_top = (a2_top + a2_tip) / 2 - STACK / 2
icon_st, icon_en, _ = span("g151-2-1")
label_st, label_en, _ = span("text5-5-5-6-4")
icon, label = s[icon_st:icon_en], s[label_st:label_en]


def stack(icon, label, dy, suffix="", colour=None, word=None):
    icon = re.sub(r'(matrix\(0\.06007009,0,0,0\.06007009,[^,]+,)([^)]+)\)',
                  lambda m: f"{m[1]}{float(m[2]) + dy:.6f})", icon, count=1)
    label = label.replace(f'y="{LABEL_Y}"', f'y="{LABEL_Y + dy:.6f}"')
    if suffix:
        icon = re.sub(r'id="([^"]+)"', rf'id="\1{suffix}"', icon)
        label = re.sub(r'id="([^"]+)"', rf'id="\1{suffix}"', label)
    if colour:
        icon = icon.replace("fill:#ddb23c", f"fill:{colour}").replace("IsPETase icon", "IsMHETase icon")
        label = label.replace("#ddb23c", colour)
    if word:
        label = label.replace("PETase</tspan></text>", f"{word}</tspan></text>")
    return icon, label


pet_icon, pet_label = stack(icon, label, pet_top - ICON_TOP)
mh_icon, mh_label = stack(icon, label, mh_top - ICON_TOP, "-mhetase", RED, "MHETase")
assert "MHETase" in mh_label and RED in mh_icon
# replace the later span first so the earlier offsets stay valid
for (a, b), new in sorted([((icon_st, icon_en), pet_icon + "\n    " + mh_icon),
                           ((label_st, label_en), pet_label + "\n    " + mh_label)], reverse=True):
    s = s[:a] + new + s[b:]

OUT.write_text(s)
print(f"PET row {sA:+.2f}  products {sC:+.2f}  bottom row {sD:+.2f} mm")
print(f"arrow 1 {a1_top:.2f}-{a1_tip:.2f}, IsPETase {pet_top:.2f}-{pet_top + STACK:.2f}")
print(f"arrow 2 {a2_top:.2f}-{a2_tip:.2f}, IsMHETase {mh_top:.2f}-{mh_top + STACK:.2f}")
print(OUT)
