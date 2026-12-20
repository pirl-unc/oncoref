# Defining cancer–testis antigens and mapping their expression across cancers

[Read the PDF](oncoref-antigen-preprint.pdf) · [Read the Markdown](index.md) · [View the source code](https://github.com/pirl-unc/oncoref/tree/v1.67.32)

This revision was prepared on 20 December 2026 with OncoRef v1.67.32. It is a draft for submission. The [technical report](https://github.com/pirl-unc/oncoref/blob/v1.67.32/docs/antigen-technical-report.md) documents the expression criteria and the reference data.

## Reading the supplementary tables

| Table | Contents |
| --- | --- |
| [S1](tables/candidate-surface-topology.csv) | Predicted surface topology and accessible domains. |
| [S2](tables/checkpoint-sources.csv) | Source measurements and inclusion flags for Figure S1. The tumor mutational burden sample count and response denominator describe separate cohorts that may overlap. |
| [S3](tables/checkpoint-estimates.csv) | Rank correlations and percentile bootstrap intervals. Matched analyses use the same cancer types for both predictors. |
| [S4](tables/human-candidates.csv) | The 335 qualifying protein groups, their supporting observations and their membership in the published and testis-supported subsets. |
| [S5](tables/definition-coverage.csv) | Specimens above each RNA cutoff by cancer type and protein set. Use the ALL row for pooled totals because cohorts can overlap. |
| [S6](tables/additional-coverage.csv) | Candidate contributions among newly covered specimens. A specimen can express multiple additional candidates. Use the gained column in S5 for distinct specimens. |
| [S7](tables/mouse-tumor-support.csv) | Mouse candidates by model. Human orthologs are listed only when both members qualify as CTAs. |
| [S8](tables/dog-tumor-support.csv) | Canine candidates by spontaneous tumor cohort. |
| [S9](tables/animal-cohorts.csv) | Cohort codes, sources, model types and sample counts for S7 and S8. |

Table S10 in the manuscript gives the classification totals for each species.

For S5 and S6, we compared candidate lists on the 10,796 specimens used in the original population analysis. We counted a source collection and specimen identifier once in the pooled total. We held this set fixed when the UNC NUT carcinoma data became available again. The 89 source cohorts for this analysis differ from the 135 cohorts used to establish tumor enrichment. The original population analysis reports 93 groups including pooled diagnoses.

In S7 and S8, each cohort column counts tumors reaching the protein-specific threshold. Divide by the corresponding sample count in S9 to obtain the observed fraction. A zero means no recorded threshold crossing. Incomplete measurement can contribute to a zero. We excluded cultured lines from these counts.

## Reproduction

Run `shasum -a 256 -c SHA256SUMS` here to verify the files. To typeset the paper, run XeLaTeX twice on `oncoref-antigen-preprint.tex` with Georgia, Helvetica Neue and Menlo available.

From the tagged repository root, run `python scripts/build_antigen_preprint.py --check` with the reference assets available to check the text and tables against the saved summaries. Add `--refresh-cohorts` to recompute the tables from the source matrices. That step requires the original landscape inputs and the cached tumor cohorts and reference files used by the mouse and dog catalog builders. The downloadable tables contain aggregate results. They omit specimen-level matrices and sequencing reads.

Run `python scripts/build_antigen_preprint.py --compile-pdf` to rebuild figures and typeset the working copy under `docs/preprint`. This snapshot links to the tagged technical report and remains separate from that working copy.

To reproduce Figure S1, filter S2 by panel, sort by cancer code and omit missing outcomes. Correlate the average ranks of the two measurements. For each estimate, draw 2,000 paired bootstrap samples using NumPy’s default random generator seeded with 42. Recompute ranks for each draw and report the 2.5th and 97.5th percentiles. Some categories include subtypes of other categories, so these intervals do not account for all dependence. The [clinical audit](https://github.com/pirl-unc/oncoref/blob/v1.67.32/docs/curation-audit.md) lists unresolved sources.
