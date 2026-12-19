# Screening cancer–testis antigens across humans, dogs and mice

Frozen 19 December 2026 for bioRxiv preparation with [OncoRef v1.67.28](https://github.com/pirl-unc/oncoref/tree/v1.67.28). This is a submission candidate. No submission or external peer review is implied.

[Read the manuscript](oncoref-antigen-preprint.pdf) or [view the Markdown](index.md). The LaTeX source and all figures used by the manuscript are included. Run XeLaTeX twice on `oncoref-antigen-preprint.tex` from this directory with the fonts declared in the source. The [technical report](https://github.com/pirl-unc/oncoref/blob/v1.67.28/docs/antigen-technical-report.md) documents the underlying screen.

## Supplementary tables

- [S1](tables/candidate-surface-topology.csv) gives the surface topology annotations.
- [S2](tables/figure5-sources.csv) records the union of Figure 5 inputs, with one row per cancer code. Blank fields indicate that a measurement was unavailable for that comparison. `n_samples` describes the TMB source. `n_patients` is the denominator for the selected response estimate. The samples need not be the same people.
- [S3](tables/figure5-estimates.csv) reports Spearman correlations and percentile bootstrap limits. Rows marked `matched` use the intersection of panels a and b, further restricted to PD-1 monotherapy for the monotherapy analysis. `all_pairs` restores all input pairs for the stated outcome, including mixed TMB statistics.

## Reproduction

Use the tagged source and its pinned reference assets. Run `python scripts/build_antigen_preprint.py --check` in the repository root to reproduce the working manuscript tables and text. Run `python scripts/build_antigen_preprint.py --compile-pdf` there to regenerate figures and the working PDF. This dated copy uses a dated header and versioned report links. The scripts write to `docs/preprint` and leave this directory unchanged.

To check Figure 5 independently, sort S2 by cancer code. Select the indicated panel and omit missing outcomes. Compute the correlation of average ranks. For each estimate, initialize NumPy’s default random generator with seed 42 and draw 2,000 paired samples of the original size with replacement. Recompute the ranks in each draw and take the 2.5th and 97.5th percentiles. Some categories include subtypes of other categories. These exploratory intervals do not account for dependence across such categories.

The [clinical audit](https://github.com/pirl-unc/oncoref/blob/v1.67.28/docs/curation-audit.md) identifies unresolved source locations. The primary response analysis excludes these records. This snapshot uses the published expression inputs and excludes the withheld UNC NUTM expression source. It contains no controlled reads or per-case expression files.
