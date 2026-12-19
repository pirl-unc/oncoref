# Data Bundle Release History (`DATA_VERSION`)

Chronology of derived expression data bundles (`oncoref.version.DATA_VERSION`).
Code-only library releases reuse the last uploaded bundle; see
`oncoref/version.py` for the bump rules governing `DATA_VERSION` and
`SOURCE_MATRIX_VERSION`.

- **5.23.0**: Made cohort percentile and representative shards dense in the canonical gene-ID space (`oncoref#135` item 6).
- **5.23.3**: First oncoref-owned QC-policy bundle; derived expression artifacts rebuilt from source matrices with `sample_qc="pass"` by default and shipped build/QC metadata.
- **5.23.4**: Added TCGA-STAD and TCGA-UCEC molecular-subtype representative, percentile, within-sample, source-QC, and reference-expression shards.
- **5.23.5**: Added physical source grouping, actual source-sample QC, representative roles, and benchmark-eligibility provenance to representative artifacts.
- **5.23.6**: Canonicalized physical DDLPS/WDLPS TCGA-SARC source identities.
- **5.23.7**: Renamed the generic Treehouse-reprocessed TCGA sample cohort and shards.
- **5.23.8**: Added MBL molecular-subgroup source matrices and derived artifacts.
- **5.23.9**: Split the mixed GSE294016 salivary panel into diagnosis-backed ADCC and ACINIC artifacts and removed nonmatching histologies from both cohorts.
- **5.23.10**: Rebuilt BL and SARC_PEC summaries from the same QC-pass samples used by their percentile, representative, and within-sample artifacts.
- **5.23.11**: Classified the GDC-derived SARC_PLEOLPS Treehouse overlay with the other TCGA-SARC histology cohorts instead of the generic TCGA sample cohort.
- **5.23.12**: Marked the duplicated metaplastic BRCA/BRCA_Basal source vector as a reviewed dual-lineage audit representative rather than ordinary benchmark truth.
- **5.23.13**: Assigned every representative source group to a deterministic, leakage-resistant train, validation, external-validation, or audit-only role.
- **5.23.14**: Added the three-tumor SARC_MMNST source and derived artifacts from checksum-pinned NCBI SRA Gene Feature count analyses for PRJNA1083972.
- **5.23.15**: Added pinned TCGA tumor-attributed and source-separated subtype tumor-reference summaries, including source-level derivation provenance and repaired BeatAML passthrough summaries from QC-pass samples in existing source matrices.
- **5.23.16**: Corrected BeatAML summaries by applying the canonical 16/9/75 clean-TPM transform to the raw source matrices.
- **5.23.17**: Added public IFS/CMN physical sources and rebuilt all cohorts after classifying protocol-sensitive structural ncRNAs in clean TPM's technical compartment; concentration QC evaluates clean rather than raw space.
- **5.23.18**: Added the five-donor direct HCL reference.
- **5.23.19**: Added direct BCC, cSCC, and GBC references and exposed the complete CHOL/GBC BTC union.
- **5.23.20**: Added the 11-patient diagnosis-stage EPN malignant-cell pseudobulk.
- **5.23.21**: Added the 29-donor direct OpenPBTA craniopharyngioma reference.
- **5.23.22**: Added the 32-donor H3 K27-altered DIPG reference and corrected redundant OpenPBTA `PAR_Y` symbol aliases in CRANIO and DIPG source matrices.
- **5.23.23**: Added the nine-donor direct VSCC reference from checksum-pinned NCBI Gene Feature counts and the thirteen-tumor clinical/HPV audit.
- **5.23.24**: Added the 384-tumor direct meningioma reference from the checksum-pinned GSE270638 HTSeq raw-count matrix.
- **5.23.25**: Added a receptor-defined primary `BRCA_TNBC` cohort distinct from PAM50.
- **5.23.26**: Refreshed all 143 cohorts' CTA protein summaries against the current identical-protein registry (including `RBMY1F/RBMY1J`) with registry fingerprints.
- **5.23.27**: Rebuilt protein summaries using approved MANE/canonical representatives.
- **5.23.28**: Rebuilt HL and TGCT after library background and spermatid-program QC (see [cta-release-1.39.0.md](cta-release-1.39.0.md)).
- **5.23.30**: Retained all TGCT libraries with reproductive-program notes only; the 31 other TCGA summary shards remain unchanged from 5.23.29.
- **5.23.31**: Partitioned TCGA-THYM into disjoint WHO thymoma (`THYM`, n=108) and thymic carcinoma (`THYMCA`, n=11) cohorts and upgraded GSE125285 BCC/cSCC to NCBI GRCh38.p13 gene-length-normalized linear RNA-seq TPM (`#737`).
- **5.23.32**: Rebuilt the 8 GEO raw-counts cohorts (`FL`, `MCL`, `MENINGIOMA`, `MPN`, `NEC_MERKEL`, `SARC_CCS`, `SARC_CHON`, `SARC_CHOR`) from `source-v5.22.16` after fixing `ensembl_gene_lengths_kb()` to merged exonic-union gene length (see [cta-release-1.64.0.md](cta-release-1.64.0.md)).
- **5.23.33** replaces the UNC NUT carcinoma expression products from [source v5.22.17](https://github.com/pirl-unc/oncoref/releases/tag/source-v5.22.17). The [rebuild audit](audits/nutm-expression-scale.md) distinguishes the one QC-passing tumor from the three-sample sensitivity analysis.
