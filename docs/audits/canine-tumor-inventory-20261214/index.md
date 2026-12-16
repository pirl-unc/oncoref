# Public Canine Spontaneous Tumor RNA-seq Inventory (#822)

Machine-readable inventory of 53 evaluated public canine tumor RNA-seq cohorts across NCBI GEO/SRA and the NCI Integrated Canine Data Commons (ICDC), audited for histology, independent dog identity, assembly/annotation provenance, linear TPM comparability, and overlap with OncoRef's released canine catalog.

Download the full table: [inventory.csv](inventory.csv).

## Curated Baseline Corrections (PR 1)

Before admitting additional cohorts, forensic auditing of the 14 released canine cohorts identified two data-hygiene defects that are corrected first:

1. **Paired primary + metastasis dog deduplication in `GSE238110` (`OSA_NCI`)**: Three NCI COTC dogs (`0620`, `0621`, `1022`) had both a primary tumor and a metastasis in `GSE238110_RawCountFile_combined.csv.gz` with different sequential library prefixes (`17_0620__Tumor` + `18_0620_Me_T__Skin`, `19_0621__Tumor` + `20_0621_Me_T__Unspecified`, `7_1022_Tumor` + `15_1022_Met_Lung`). Stripping the sequential prefix normalizes `OSA_NCI` to **195 independent dogs** across 198 QC-passing specimens.
2. **Uniform mapped-count depth floor (`>= 2,000,000` reads) across raw-count cohorts**: Enforcing the documented `2,000,000`-count floor inside `_qc_cols()` excludes one low-depth FFPE library in `GSE160124` (`43917_FFPE_od.bam`, `1,752,162` mapped counts), reducing `GLIOMA_G23` from 12 to 11 specimens (baseline total: **14 cohorts, 705 QC-passing specimens**).

## Disposition Summary

| Disposition | Cohorts | Notes |
| --- | ---: | --- |
| `released` | 24 | Active spontaneous patient tumor cohorts (`826` QC-passing specimens; baseline 14 plus 10 added in #822: `PCPG`, `PRAD`, `PTCL`, `BCL`, `NRSTS`, `CMT_2026`, `CMT_CPMV`, `OSA_PM`, `OSA_GR`, `OSA_BON`; `103` canine CTAs) |
| `released_cell_line` | 4 | Pure in-vitro cell-line panels kept strictly separate from patient tumors (`19` models total in `cell-lines.csv`, including `CLBL-1`, `HS_BD/OD/PJ`, `8` MGT lines, `CMT-U27`, `CF41.Mg`, `OSCA.78`, `OSCA.8`, `CMM2`, `CMM12`, `CMM10`) |
| `excluded_in_vitro_only` / `excluded_organoid_only` | 3 | Drug-perturbation cell-line panels (`GSE190374`, `GSE267624`) and urothelial organoids (`GSE306810`) |
| `excluded_duplicate_cohort` | 2 | `GSE93516` (15/15 dogs in `GSE95184`) and `GSE179920` (15/15 pre-treatment dogs in `GSE130874`) |
| `excluded_non_parenchymal` | 2 | `GSE266234` (melanoma stroma) and `GSE135183` (mammary stroma) |
| `excluded_non_linear_matrix` / `excluded_no_expression_matrix` | 6 | Negative centered/z-scored matrices (`GSE110661`, `GSE136197`), CPM-rounded (`GSE299084`), or differential-expression-only deposits (`GSE261387`, `GSE304912`, `GSE302161`) |
| `blocked_provenance` / `deferred_assembly_crosswalk` / `quarantined` | 7 | CanFam4/ROS_Cfam_1.0 cohorts (`GSE318201`, `GSE325901`, `GSE304066`) and prior QC quarantines (`GSE239948`, `GSE208664`, `GSE250310`, `GSE196108`) |
| `inventory_sra_icdc_only` / `released_via_geo` | 5 | NCI ICDC studies mapped to GEO or SRA BAM/FASTQ status (`GLIOMA01`, `UBC02`, `COTC021/022`, `MGT01`, `MEL01`) |
