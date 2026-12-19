# UNC NUT carcinoma expression rebuild

**19 December 2026 · OncoRef 1.67.29**

## Superseded source

The published `source-v5.22.10/NUTM_per_sample_tpm.parquet` is not valid linear
TPM. Its 20,061 gene rows and three samples contain 2,163 negative measurements
(minimum -52.3163). The SHA-256 is
`ce4dfab53987f0b9492d74401b149bb240fca222bdec09297d188f5d06445ea7`.
A fresh release download matches the historical source cache exactly.

## Origin and consequences

The historical importer is
[`pirlygenes/scripts/build_nutm_tempus.py` at 6074ce3](https://github.com/pirl-unc/pirlygenes/blob/6074ce368078d22cbfbe06418f9dd206ad3840ec/scripts/build_nutm_tempus.py).
It reads `gene_tpm_cognizant_corrector`, then divides by the column sum and
multiplies by one million. Repeating those operations on the original input
reproduces the release matrix. The original field ranges from -3.6500 to
13.7014; the supplied dictionary calls it "Tempus external normalization
method v2" without defining the inverse transform. Rescaling these numbers
does not establish that they are linear TPM.

This corrupts absolute TPM thresholds and sums of paralog expression. In the
reported CTA analysis, HSFY1/2 meets p95 after its two transformed values are
summed. As a sensitivity check only, both common candidate inverses (`2**x`
and `max(2**x - 1, 0)`) remove that p95 hit. Neither inverse has been adopted
as corrected source data.

NUTM1 is present at the correct gene ID (`ENSG00000184507`). Its observed
ranks in the original supplied vectors are 69.11%, 86.41% and 80.44%. Those
numbers describe this three-sample, approximately 20,000-gene source; they
are not a validated biological conclusion. A monotone transform preserves
single-gene rank, but sample provenance, the measured gene universe, and
corrected versus uncorrected expression still require consideration. Missing
genes must not be padded with zeros to obtain a desired percentile.

The ranking populations are materially different across the plotted sources:

| Source matrix | Gene rows | Rows annotated protein-coding in current canonical gene space |
| --- | ---: | ---: |
| NUTM | 20,061 | 18,912 |
| BRCA_TNBC / GBM (Treehouse) | 34,571 | 19,101 |
| SARC_CHOR | 62,520 | 20,026 |

Consequently, a p90 label does not describe the same gene population across
these cohorts. This is a separate comparison limitation: declare and audit a
common ranking universe before interpreting cross-source percentile coverage.
The source records have three distinct RNA samples/analyses and no duplicated
sample/gene input rows. That rules out those mechanical duplication errors,
but does not establish complete independent diagnostic provenance for every
case or validate the expression scale.

## Related defects found during the audit

- Normalized source reads and release rebuilds silently clipped negative
  values to zero. This hid the scale defect without fixing it. Validation now
  occurs before canonicalization, where duplicate-row sums could also hide it.
- The generic declared-unit converter clipped negatives and converted NaN to
  zero before unit conversion. It now rejects incompatible values and
  preserves missing measurements, including completely unmeasured columns.
  The GDC STAR TPM reader also silently clipped negative and malformed values;
  it now rejects them before aggregation. Missing gene/sample values remain
  missing through GDC source assembly instead of becoming measured zeros.
- Count-to-TPM conversion silently assigned zero expression to rows lacking
  a valid gene length. It now requires finite positive lengths for every row.
- Source staging checked sample counts but not numerical validity, including
  when reusing a previous cache. It now validates all selections before
  copying any matrix into the cache or release directory.

Readers, builders and the proteoform-refresh workflow share the public
`oncoref.expression_engine.validate_nonnegative_expression(values, context=...)`
validator. It raises `ValueError` for negative, infinite or nonnumeric measurements
without modifying the input; missing values remain missing. Successful refresh
audits retain `n_negative_values_clipped=0` for compatibility with historical audit
files. No values are repaired by clipping. Raw and normalized reads both reject
the invalid NUTM source, including attempts to recompute stale protein summaries.

GDC duplicate-gene aggregation uses native `groupby.sum(min_count=1)` for TPM and
a separate first-symbol reduction. Entirely unmeasured groups remain missing,
partial observations sum the measured values, and measured zero remains zero.
This avoids a Python callback for every gene in every sample.

Minimum-value statistics from all 89 locally cached human source matrices
identified NUTM as the only negative-valued matrix. Every numerical column
had parquet minimum statistics. This does not validate uncached sources or
exclude all-positive transformed inputs, sample-label mistakes or other
provenance defects. It also does not retroactively repair derived artifacts.

## Protection for invalid inputs

Readers reject negative measurements in the historical file. The original
registry explicitly marked that source as invalid and withheld its derivatives.

Before 1.27.1 the per-sample reader rejected the source, but artifacts derived from
it were still served: `cancer_reference_expression("NUTM")` and
`cohort_gene_percentiles("NUTM")` returned the invalid summaries without warning.
Every reader now consults the availability manifest's `source_scale_class` for the
cohort's *selected* source, so the guard is driven by registry data and applies to any
source later marked `invalid_legacy_tpm`, not only NUTM:

| Reader | Named invalid cohort | Default or bulk listing |
|---|---|---|
| `cohort_gene_percentiles`, `gene_within_sample_top_fraction`, `proteoform_within_sample_top_fraction` | `ValueError` | cohort omitted from `available_*_cohorts()` |
| `gene_representative_samples`, `proteoform_representative_samples` | `ValueError` | cohort omitted from `available_representative_cohorts()` |
| `cancer_reference_expression` (artifact and `summary_rows`) | `ValueError`, whatever `on_missing` says | cohort omitted with a `UserWarning` |
| `cancer_reference_expression(reference_source="summary_rows_all")` | `ValueError` only if the invalid source is named in `source_cohort` | invalid source omitted with a `UserWarning`; a valid source such as Treehouse is returned |
| `cancer_reference_expression_availability` | describes the source (`available=False`) | still lists it, so the problem stays visible |

A named invalid cohort is never silently dropped as "unavailable", including in a
multi-cohort request. Valid cohorts are unaffected. Regression tests link the
registry's source scale to every derived-artifact reader
(`tests/test_invalid_source_derived_artifacts.py`).

## Replacement and scope

[Source v5.22.17](https://github.com/pirl-unc/oncoref/releases/tag/source-v5.22.17)
replaces the transformed field with gene TPM from the paired reads.
[Bundle v5.23.33](https://github.com/pirl-unc/oncoref/releases/tag/v5.23.33)
replaces the UNC summaries, gene and protein percentiles, within-sample
fractions, representatives, provenance, sample QC and build metadata.
The source matrix SHA-256 is
`2de6d31a1e05d5d4cfb381e26b749453578a5ce51f1a15027fa18e04680fdb50`.
The separate Treehouse source remains available in the all-source view.

### Reconciliation and quantification

The three paired tumor RNA libraries matched three distinct cases in the
delivery inventory. We checked the read checksums, paired read identifiers,
record lengths and completion of every pair. The reads, identity map and local
manifest remain controlled. The released columns use study-specific aliases.

The registered `unc-nutm1` builder used Salmon 1.10.1 with automatic library
inference (ISF and ISR) against the [Ensembl 115](https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/)
GRCh38 cDNA and ncRNA files. The source registry pins the two inputs and
combined reference by SHA-256. Each quantification contained the same
532,617 transcript targets. All had gene assignments. We summed
[transcript TPM](https://salmon.readthedocs.io/en/latest/file_formats.html)
by gene and reconciled the totals independently for every sample.

Of 85,266 input gene rows, 77,653 matched the primary chromosomes directly.
Another 5,139 scaffold rows mapped to known aliases and contributed to the
corresponding gene totals. The remaining 2,474 scaffold rows had no canonical
match, including 175 flagged for high expression. They accounted for 0.78%
of total input TPM across the series. The released matrix retains the
measured canonical sums without redistributing that residual. Every value
is finite and nonnegative. No missing value was filled or negative value clipped.

### What each denominator means

Two samples exceeded the existing 70% zero-expression cutoff. Only one
passed. The reference offers no independent validation set for this series.
A one-sample reference cannot estimate population variability.

| View | UNC samples | Intended use |
|---|---:|---|
| Default percentiles, within-sample fractions and representatives | 1 | QC-passing sample only |
| `reference_source="summary_rows", sample_qc="pass"` | 1 | Recomputed, QC-filtered summary |
| `reference_source="summary_rows", sample_qc="all"` | 3 | Sensitivity analysis |
| `reference_source="summary_rows_all", sample_qc="all"` | 3 | Source-specific summaries with a separate Treehouse row |

### Coverage sensitivity

The replacement analysis uses [Pirlygenes at ca6f88e](https://github.com/pirl-unc/pirlygenes/tree/ca6f88e)
and compares 90 source matrices after clean-TPM normalization and collapsing
identical coding sequences. The shared percentile background contains 34,400
features measured in every sample. The alternate calculation uses each
sample's observed features. For the three UNC tumors, no panel member
reached the shared 90th or 95th percentile. With source-specific cutoffs, one
sample had a hit at the 90th percentile and none at the 95th. NUTM1 itself
did not reach either cutoff under either definition. The calculations retain
zero-hit cohorts and count incomplete panels separately.

These results supersede the UNC expression comparisons from the 13 October
2026 run. The dated 19 December preprint used the earlier screen that
excluded UNC and is unchanged. The source update does not revise its figures.
