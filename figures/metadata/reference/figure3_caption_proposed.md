# Figure 3 — proposed caption (draft for the author to edit)

**Figure 3 | Sample metadata of PETadex-Logan sequences.**

**a,** Share of the 291,922,243 PETadex-Logan sequences for which any linked BioSample states each metadata field.
Environment: a linked BioSample is assigned one of 21 environment categories (74%); otherwise the sequence takes the
majority category of its 90% sequence-identity (pid) cluster ("propagated"; 98% in total). Propagation accuracy
is tested in **d**. Temperature and pH are values stated in the BioSample record.

**b,** Locations of the 1,359,126 PETadex BioSamples with stated coordinates, counted per 1° cell (Equal Earth
projection). Right, share of BioSamples per 5° latitude band for PETadex and for all 6,976,832 Logan BioSamples with
stated coordinates. The two latitude profiles closely follow each other (Pearson r = 0.990; 93.4% overlap; largest
difference 2.2 percentage points, at 50–55° N).

**c,** Environmental versus host-associated and other samples. Left, environmental categories account for 15% of
the 4,632,764 categorised PETadex BioSamples but for 80% of the 12,584,345 90% pid clusters (clusters with a
Logan representative and at least two categorised BioSamples, each assigned its majority category; clusters tied
between categories are split equally among them). Right, fold enrichment per category: share of clusters divided by
share of BioSamples (log scale; dashed line, equal shares).

**d,** Accuracy of rules for propagating an environment category to a sequence from its 90% pid cluster. For
1,020,000 sequences with their own category (170,000 per bin), the category was hidden, all of the sequence's own
BioSamples were removed from the cluster, and the category was predicted from the rest of the cluster by majority vote (ties broken by
the most similar labelled sequence; the rule used in **a** and **c**), by the most similar labelled sequence (nearest
neighbour), or by the cluster representative's own category (centroid). Baseline, always predicting the most common
category (soil). Bins give the number of labelled sequences in the cluster before the category was hidden. A rule that
makes no prediction is scored as wrong (see Supplementary Fig. S3d). Error bars, 95% Wilson intervals (smaller than
the markers).

---

## Caption considerations (review, 2026-11-15)

### Already changed in the draft above
- **a:** "for which any linked BioSample states each field". A sequence can link to several BioSamples and counts
  if any of them states the field.
- **"pid":** spelled out as "sequence identity" at first use.
- **d bins:** "number of labelled sequences in the cluster before the category was hidden". The earlier wording
  ("including the held-out one") was confusing.

### Open suggestions (author to decide)
1. **Length.** The caption is about 330 words, at the long end for a four-panel figure. The easiest cut is in d:
   move the tie-break detail ("ties broken by the most similar labelled sequence") and the Wilson-interval note to
   Methods, which saves about 40 words.
2. **b statistics.** r = 0.990 overstates agreement: both latitude profiles share the same strong northern peak,
   so most of the correlation comes from that shape. Lead with "93.4% overlap" and the 2.2-percentage-point maximum
   difference; drop r or move it to the supplement. Keep "closely follow", not "match": the pre-set test for a match
   failed on that 2.2-point gap (50–55° N).
3. **Define "PETadex-Logan sequences".** A reader meets the term here first. Add a short phrase (e.g.
   "Logan-assembled sequences in PETadex") or point to where the text defines it.
4. **c cluster filter.** "Clusters with a Logan representative and at least two categorised BioSamples" is accurate
   but heavy. Either keep it, or write "90% pid clusters (Methods)" and define the filter there.
5. **c interpretation.** The depth control (vault note "Fig 3c Depth Control - Environmental vs Host Diversity") has
   not been run. Keep the caption descriptive ("account for", not "contribute more diversity"), as it is now, and
   keep interpretation in the text until the control is done.
6. **Supplementary links.** The caption cites S3d but not S3c, the robustness checks for c (BioProject cap and
   cluster size). Add "(robustness, Supplementary Fig. S3c)" to c.
7. **Category counts in c.** "9 environmental and 12 host-associated & other categories" helps a reader weigh the
   15% vs 80% split; six words.
8. **Data versions.** Cite the Logan v1.2 accession list and the SRA metadata snapshot of 29 September 2026, in the
   caption or in Methods.

### Related decisions from the figure review (not caption text)
- Inferred temperature and pH are no longer in a. Recommendation: drop them from the figures entirely (including
  Supplementary S3a) and give one or two sentences in Methods/Limitations with the validation result: inferred
  values are no more accurate than a constant guess (temperature error 12.1 °C vs 11.1 °C; pH 1.07 vs 1.02;
  r = 0.25 and 0.30 against stated values).
- Width: the composite is 7.13 in (181 mm). That fits Science (184 mm) but is just over Nature (180 mm) and over
  Cell (174 mm). Check against the target journal.

---

## Numbers behind the caption (for checking; not caption text)

| Panel | Number | Source |
|---|---|---|
| a | 291,922,243 sequences; own 215,131,649 (73.7%); own or propagated 285,420,867 (97.8%); date 72.7%; coordinates 48.4%; isolation source 38.2%; temperature 3.4%; pH 1.3% | `f3a_coverage_corpus_policy.csv` (step 29) |
| a | propagated sequences left unlabelled by a tie: 90,991 (0.03%) | `text_numbers_corpus.csv` |
| b | 1,359,126 PETadex / 6,976,832 Logan BioSamples with coordinates (19.5%); JSD 0.006; max gap 2.16 pp at 50–55° N; Spearman per 1° cell 0.70 | `f3b_background/out/stats.json` |
| b | r = 0.990 (R² 0.980), overlap 93.4% (5° bands); re-verified 2026-11-15 | `f3b_background/out/latband_5deg.csv` |
| c | 15.49% of 4,632,764 BioSamples; 80.32% of 12,584,345 clusters; enrichment env 1.9–18.6×, host 0.003–2.3× ("Gut, unspecified" 2.3× is the only host category above 1) | `f3c_profiles_corpus_policy.csv` |
| d | overall: majority vote 66.8%, nearest neighbour 62.3%, centroid 30.6%, baseline 22.2%; by bin: majority 62.5–72.1%, NN 56.6–66.5%, centroid 16.2–42.2%, baseline 4.1–29.0% | `propagation_rules/out/strict/` |
| d | share of held-out sequences each rule labels: majority 98.7%, NN 93.1%, centroid 51.3% | same (S3d-c) |
| d | environmental vs host accuracy, majority vote 86–90% (S3d-a) | same |

## Files in this package

- `svg/figure3abcd.svg` — the composite; `svg/figure3a.svg` … `svg/figure3d.svg` — single panels.
- `pdf/figure3abcd.pdf` — the composite with fonts embedded (TrueType). Use this as the master: the SVGs name
  Arial but do not embed it, so they render correctly only where Arial is installed.
