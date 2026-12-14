# Figure composites

## Policy: root to composite

Every figure panel has one root file in plasticome. Changes are made there and then propagated
outward, never the other way.

1. Edit the root panel (by its script, or in Inkscape for hand-drawn panels).
2. Propagate the root to the manuscript copy in `petadex-manuscript/figure-svgs/`.
3. Rebuild the composite from the roots, and export its PNG.

The manuscript copies and the composites are derived files. Do not edit them directly; an edit
made there is lost at the next rebuild. If one was edited by hand, move that edit into the root
first. Back up the root before changing it (the panel folder's `backup/`), and back up the
manuscript files before they are overwritten (`petadex-manuscript/archive/figures-archive/`).

## Figure 1

| Panel | Root | Made by |
|---|---|---|
| a | `../intro.plastics-production/1a.plastics-production.svg` | `make_treemap.py` |
| b | `../intro.enzymatic-solution/1b.enzymatic-solution.svg` | Inkscape; structure sizes and zoom box set by `edit_1b_structures.py` (2026-11-15); PET cuts moved to release one MHET (TPA + one EG) and the MHET row redrawn as hexagon + one bar with one cut (2026-11-15); IsPETase blob rebuilt as one plain filled path, since its nested clip paths did not render outside Inkscape |

`build_fig1_composite.py` builds the composite from the roots:

- `python build_fig1_composite.py` writes `fig1-composite.svg`, `fig1-composite.png` and
  `fig1-text-sizes.tsv` (printed size of every text element at the 160 mm text width) here.
- `python build_fig1_composite.py --manuscript` first copies each root over its manuscript copy,
  then writes `petadex-manuscript/figure-svgs/figure-composites/petadex-figure-1-composite.svg` and
  exports `petadex-manuscript/figures/f1.plastics_intro-260811.png`. It stops without writing
  anything if a manuscript copy differs from its root and is newer than it, since that means the
  copy was edited directly.

The 1B zoom box is placed to line up with panel a's inset frame (top y 21.4 and height 141.28 in
composite units). If panel a's inset or the composite layout changes, re-align the box in the 1B root.

## Figure 2

| Panel | Root | Made by |
|---|---|---|
| a | `../tree/runs/all-sequences/results/figures/mechanism-groups/final/tree-vertical.svg` | `../tree/18b_vertical_demo.py` writes `../tree-vertical/tree-vertical.svg`, copied to `final/`; font stack `Arial, Helvetica, sans-serif` synced in from the manuscript copy (2026-11-15) |
| b | `../search-pipeline/2b.search-pipeline.svg` | Inkscape; seeded 2026-11-15 from the manuscript copy, the newest version at the time |
| c | `petadex-clustering/paper-figures/hierarchical-clustering/2c.hierarchical-clustering.svg` | Inkscape; replaced 2026-11-15 with the manuscript copy (the wider "sources" version); previous file in that folder's `backup/` |

The builder lives in the manuscript: `petadex-manuscript/figure-svgs/figure-composites/build-figure-2-composite.py [--png]`.
It copies each root over its `figure-svgs/` copy (refusing if a copy is newer and different), rebuilds
`petadex-figure-2-composite.svg` from them, and with `--png` exports `figures/f2.petadex-dataset.png`.
Manuscript state before the switch: `petadex-manuscript/archive/figures-archive/figure-2-before-root-sync-261115/`.

2A is inlined as laid out in its root (the structure grid beside the tree comes from
`18b_vertical_demo.py`); the builder only scales it to the page width. `18b_vertical_demo.py`
writes the `Arial, Helvetica, sans-serif` font stack itself (`font_stack`), so a regenerated
`tree-vertical.svg` copied to `final/` matches the current root.

`petadex-manuscript/figure-svgs/figure-composites/check_roots.py` checks that every Figure 1 and 2
manuscript copy matches its root (roots read from the two builders). The palette scripts
(`color-palette/apply-palette.py`, `drylab-palette/apply-drylab-palette.py`) run it first and stop
on a stale or directly edited copy.

## Figure 3 (sample metadata)

Roots: `../metadata/figure3a.svg` ... `figure3d.svg`, from the `figure3_package` delivery (2026-11-15;
matplotlib, generated off this machine). The rest of the delivery is in `../metadata/reference/`.
Builder: `petadex-manuscript/figure-svgs/figure-composites/build-figure-3-composite.py` copies the roots to
`figure-svgs/` (3a_coverage, 3b_map, 3c_profiles, 3d_propagation; refusing on a directly edited copy),
places the panels as in `reference/figure3abcd.svg` and renders `figures/f3.metadata.png`.
Previous state: `petadex-manuscript/archive/figures-archive/figure-3-before-package-update-261115/`.
