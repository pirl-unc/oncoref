# Parallel Mouse (#823) and Dog (#822) In-Vivo / Spontaneous Tumor Expansion Audit

Generated 2026-12-03 using the shipped sequence-anchored protein/gene synonym indexes
(`oncoref/data/species/{mouse,dog}/sequence-synonyms.json.gz`), strict OR/Olfr gDNA QC
(`>= 200` measured OR/Olfr genes, per-library `>= 5 TPM` share `<= 2.5%`), full-transcriptome
TPM normalization (without zero-filling unmapped genes), and frozen species screening policy
`oncoref.species-screening-policy.2026-11-21.1`.

## Summary

| Species | Issue | Baseline Tumors | New Admitted Cohorts / Animals | RA-only -> CTA | Replicated / Single | Ectopic / Mixed / Lineage | Other -> CA-only | Existing CTA Single -> Replicated |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **Mouse** | [#823](https://github.com/pirl-unc/oncoref/issues/823) | 57 (14 cohorts) | **+14 cohorts / +423 mice** | **8 -> 50 (+42)** | 30 / 12 | 32 / 2 / 8 | 30 -> 85 (+55) | 1 (`Plac1`) |
| **Dog** | [#822](https://github.com/pirl-unc/oncoref/issues/822) | 935 (19 cohorts) | **+8 cohorts / +96 dogs** | **118 -> 124 (+6)** | 1 / 5 | 6 / 0 / 0 | 127 -> 164 (+37) | 5 (`CLDN6`, `CATSPERE`, `NEUROG2`, +2) |

## Sequence-Anchored Crosswalk Improvements

- Built deterministic AA21 (`U` selenocysteine-aware) + all-isoform `sequence-synonyms.json.gz` indexes for **mouse** (`mm9` Ensembl 67 + `mm10` Ensembl 102 -> `GRCm39` Ensembl 115 + MGI `MRK_List1`/`MRK_ENSEMBL`/`MGI_EntrezGene`) and **dog** (`CanFam3.1` Ensembl 85 + `ROS_Cfam_1.0` Ensembl 115 + `RefSeq 106` `UU_Cfam_GSD_1.0` -> `CanFam3.1` Ensembl 98 + NCBI `Canis_familiaris.gene_info`).
- On mm9 `GSE150928`, canonical gene mapping rose from **16,212 -> 18,699**, mapped OR/`Olfr` genes rose from **1 -> 1,082** (restoring gDNA QC across all 49 distinct-mouse primary tumors, max OR share `0.0018`), and complete RA-only PEG coverage rose from **172/303 -> 215/303**.
- Fixed silent builder bugs in `scripts/build_mouse_target_catalog.py` and `scripts/build_dog_target_catalog.py`: low-OR-panel cohorts now return `NaN` (failing gDNA QC explicitly instead of passing vacuously as `0.0`), and unmapped genes in symbol-keyed mouse tumor cohorts are no longer zero-filled via `.reindex(..., fill_value=0.0)`.

## Deduplication & QC Holds

- **Dog `GSE179920` excluded (duplicate dogs):** Pre-treatment sample IDs (`003A`, `024A`–`038A`) duplicate dogs already released in `GSE130874` (`LYM_CHOP`).
- **Dog `GSE112474` restricted to 7 concordant primary B-cell lymphomas:** Excluded cell lines (`CL-1`, `CLBL-1`, `GL-1`, `OSW`), lymph node controls, and 9 primary samples with discordant GEO metadata.
- **Dog `NCATS-COP01` OSA verified disjoint:** Cross-checked all 12 `CCB` patient IDs against all 43 `CCB` IDs in released `OSA_CCOGC` (`GSE239948`): **0 overlapping dogs**.
- **Held out for low OR/Olfr panel (`< 200` OR genes measured):** Dog `GSE306810` (`URO_TIS`, 134 OR genes), Mouse `GSE132289` (`HGSOC_ORTHO`, 5 OR genes — author pre-filtered matrix), and Mouse `GSE174540` (`UPS_SARCOMA`, 51 OR genes, 1/3 libraries with 19.6% OR share).

## Output Tables

- [Mouse cohort QC ledger](mouse-cohorts-qc.csv) · [Mouse RA-only -> CTA transitions (42)](mouse-ra-to-cta.csv)
- [Dog cohort QC ledger](dog-cohorts-qc.csv) · [Dog RA-only -> CTA transitions (6)](dog-ra-to-cta.csv)
