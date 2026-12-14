# Figure 3: sample metadata (manuscript Figure 3)

`figure3a.svg` ... `figure3d.svg` are the roots of manuscript Figure 3 panels a-d. They come from the
`figure3_package` delivery of 2026-11-15 (matplotlib; the script that makes them is not on this machine).
Replace them here when a new delivery arrives (back up the old ones in `backup/` first), then run
`petadex-manuscript/figure-svgs/figure-composites/build-figure-3-composite.py`, which copies them into
`petadex-manuscript/figure-svgs/` (as 3a_coverage, 3b_map, 3c_profiles, 3d_propagation) and rebuilds
the composite and `figures/f3.metadata.png`.

`reference/` holds the rest of the delivery: `figure3abcd.svg` (the four-panel composite; the builder
reads the panel positions from it), `figure3abcd.pdf` (fonts embedded) and
`figure3_caption_proposed.md` (proposed caption and review notes). Each panel carries its own a-d letter.
