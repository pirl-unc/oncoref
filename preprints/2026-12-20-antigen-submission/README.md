# Defining cancer–testis antigens and mapping their expression across cancers

[Read the PDF](oncoref-antigen-preprint.pdf) · [Read the Markdown](index.md) · [View the source code](https://github.com/pirl-unc/oncoref/tree/v1.67.34)

This revision was prepared on 20 December 2026 with OncoRef v1.67.34. It is a pre-submission revision addressing reproductive qualification routes, the chordoma *TBXT* lineage sensitivity analysis, clinical endpoint attribution, and bibliography verification. The [technical report](https://github.com/pirl-unc/oncoref/blob/v1.67.34/docs/antigen-technical-report.md) documents the expression criteria and the reference data.

## What counts as a cancer–testis antigen?

An eligible protein group is a cancer–testis antigen (CTA) if it is enriched in both tumors and reproductive or developmental tissues, relative to a common healthy-tissue baseline. The same rule applies within each species. Each species supplies its own baseline and evidence (S12). The default threshold is tenfold in native TPM (330/335 human, 181/194 mouse and 102/102 canine CTAs). Healthy prostate is classified as a male accessory reproductive gland, so prostate-enriched groups clearing non-reproductive limits qualify as reproductive antigens without requiring testis or embryonic expression. Two documented exceptions account for protamine transcript dilution in bulk human testis (3 human CTAs) and droplet single-cell UMI-CPM atlases (2 human CTAs and 13 mouse CTAs, including *Luzp4* in B16-F10 melanoma).

A tumor can express a CTA within its mapped tissue lineage or elsewhere. The assignment describes a protein in a cancer type without assuming cellular origin, and it does not determine membership. Nomination by a publication, evidence from a cell line or an ortholog in another species is insufficient on its own.

## Reading the supplementary tables

| Table | Contents |
| --- | --- |
| [S1](tables/candidate-surface-topology.csv) | Predicted surface topology and accessible domains. |
| [S2](tables/checkpoint-sources.csv) | Source measurements and inclusion flags for Figure S1. The tumor mutational burden sample count and response denominator describe separate cohorts that may overlap. |
| [S3](tables/checkpoint-estimates.csv) | Rank correlations and percentile bootstrap intervals. Matched analyses use the same cancer types for both predictors. |
| [S4](tables/human-candidates.csv) | The 335 human groups, reproductive routes and sources, tenfold tumor evidence, paper links and nomination status. |
| [S5](tables/definition-coverage.csv) | Specimens above each RNA cutoff by cancer type and protein set, including the *TBXT* chordoma lineage sensitivity columns. Use the ALL row for pooled totals because cohorts can overlap. |
| [S6](tables/additional-coverage.csv) | Expression of each of the 82 CTAs outside the nomination set and their contributions to the increase in S5. |
| [S7](tables/mouse-tumor-support.csv) | Mouse candidates by model, with reproductive routes and sources. Human orthologs are listed only when both members qualify as CTAs. |
| [S8](tables/dog-tumor-support.csv) | Canine candidates by spontaneous tumor cohort, with reproductive routes and sources. |
| [S9](tables/animal-cohorts.csv) | Cohort codes, sources, model types and sample counts for S7 and S8. |

Table S10 in the manuscript gives the classification totals for each species.

- [S11](tables/nomination-sources.csv) lists the 11 sources contributing nominations. Many groups appear in multiple sources. A paper link in S4 may refer to other evidence. Absence from the nomination set cannot establish novelty.
- [S12](tables/species-inputs.csv) lists the eight input roles for each species, including every reproductive qualifying route and source ID, native assay units, thresholds, replication rules and limitations recorded in its data policy. The tumor and cell line data have distinct uses.

## Interpreting the human comparison

S4 describes catalog membership. Its activation mode summarizes tumor enrichment at the tenfold threshold across the full set of tumor cohorts. The listed cancer codes record supporting observations. They need not enumerate every contributing cohort.

S5 describes specimens. The columns `lineage_only`, `ectopic_only` and `both` partition the specimens with at least one CTA at the stated RNA percentile. Sum the latter two for any expression outside the mapped lineage under the default tissue map. The sensitivity columns `tbxt_chordoma_ectopic` and `gained_tbxt_chordoma_ectopic` report outside-lineage totals when *TBXT* in chordoma (`SARC_CHOR`) is treated as a lineage match (reducing additional outside-lineage specimens from 51 to 36 at p90 and from 37 to 20 at p95 without changing membership). The `gained` column counts specimens with at least one CTA outside the nomination set at the cutoff and no nominated CTA at that level. The column `gained_without_prostate_groups` drops only prostate-supported groups from the set of 82. It can still include lineage matches in other organs.

S6 gives the number of specimens at or above each cutoff for a protein, how many of those observations fall outside its mapped lineage and how many occur in the specimens counted as gained in S5. The pooled rows include all 82 groups. Cohort rows include groups with at least one observed threshold crossing. Multiple groups can occur in one specimen, so do not sum their counts to estimate the number of distinct tumors.

For S5 and S6, we compared candidate lists on the 10,796 specimens used in the original population analysis. We counted a source collection and specimen identifier once in the pooled total. We held this set fixed when the UNC NUT carcinoma data became available again. The 89 source cohorts for this analysis differ from the 135 cohorts used to establish tumor enrichment. The original population analysis reports 93 groups including pooled diagnoses.

In S7 and S8, each cohort column counts tumors reaching the protein-specific threshold. Divide by the corresponding sample count in S9 to obtain the observed fraction. A zero means no recorded threshold crossing. Incomplete measurement can contribute to a zero. We excluded cultured lines from these counts.

## Reproduction

Run `shasum -a 256 -c SHA256SUMS` here to verify the files. To typeset the paper, run XeLaTeX twice on `oncoref-antigen-preprint.tex` with Georgia, Helvetica Neue and Menlo available.

From the tagged repository root, run `python scripts/build_antigen_preprint.py --check` with the reference assets available to check the text and tables against the saved summaries. Add `--refresh-cohorts` to recompute the tables from the source matrices. That step requires the original landscape inputs and the cached tumor cohorts and reference files used by the mouse and dog catalog builders. The downloadable tables contain aggregate results. They omit specimen-level matrices and sequencing reads.

Run `python scripts/build_antigen_preprint.py --compile-pdf` to rebuild figures and typeset the working copy under `docs/preprint`. This snapshot links to the tagged technical report and remains separate from that working copy.

To reproduce Figure S1, filter S2 by panel, sort by cancer code and omit missing outcomes. Correlate the average ranks of the two measurements. For each estimate, draw 2,000 paired bootstrap samples using NumPy’s default random generator seeded with 42. Recompute ranks for each draw and report the 2.5th and 97.5th percentiles. Some categories include subtypes of other categories, so these intervals do not account for all dependence. The [clinical audit](https://github.com/pirl-unc/oncoref/blob/v1.67.34/docs/curation-audit.md) lists unresolved sources.
