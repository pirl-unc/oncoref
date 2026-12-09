# Developmental, Placental & Oocyte Reference Atlases

## Managed multi-species developmental & placental sources (`oncoref.developmental`)

`oncoref.developmental` provides SHA-256-pinned, `datacache`-managed developmental,
placental, and oocyte reference atlases across **human (`9606`)**, **dog (`9615`)**, and
**mouse (`10090`)**, alongside non-disjoint biological-origin annotations
(`oncoref.antigen_annotations`) and pediatric-window safety cautions
(`oncoref/data/pediatric-cautions.json`).

All external files are registered in `oncoref/data/developmental-sources.json` (and
auto-registered into `oncoref.reference_data.REFERENCE_SOURCES` as `kind="reference"`),
downloaded and cached through `datacache` (via `oncoref._downloads.fetch_file` /
`reference_data.pinned_path`), and verified by SHA-256 before use.

### Strict dual-unit & canonical PEG rollup policy

- **Full-length RNA-seq (`TPM`):** Native TPM studies and full-length bulk raw-count studies
  converted via `developmental.counts_to_exonic_union_tpm(...)` (backed by each species'
  pinned Ensembl GTF in `oncoref.species_assets`: Ensembl 115 for human/mouse, Ensembl 98
  CanFam3.1 for dog) qualify on the standard `TPM` `RA` track (`reproductive_unit = "TPM"`).
- **3′-end UMI droplet / snRNA / sci-RNA-seq3 (`UMI-CPM`):** UMI counts are **never**
  length-divided. They qualify on a separate cell-supported `UMI-CPM` track (`≥10 × H₀`,
  `≥10%` cells positive, replicated donor/stage support), recorded explicitly in
  `reproductive_unit = "UMI-CPM"` and `reproductive_umi_cpm` without polluting any `*_tpm`
  column.
- **Canonical PEG rollup (`developmental.rollup_to_protein_groups`):** Maps source features
  to canonical Ensembl genes (via Ensembl IDs, symbols, NCBI aliases, and sequence-anchored
  `species_synonyms`), sums split features per canonical gene, and **sums** member genes
  per `entity_id` with explicit `n_members_mapped`, `n_members_expected`, and `peg_complete`.

| Species | `source_id` | Accession | Developmental window | Compartment | Native unit | Status |
|---|---|---|---|---|---|---|
| Human | `petropoulos_E-MTAB-3929` | `E-MTAB-3929` | Preimplantation E3–E7 | `embryo` | `TPM` | Active in policy |
| Human | `tyser_E-MTAB-9388` | `E-MTAB-9388` | Gastrulation CS7 (`n=1`) | `embryo` | `TPM` | Active in policy |
| Human | `yan_GSE36552` | `GSE36552` | Oocyte → blastocyst (4–8 cell ZGA) | `embryo` | `TPM` | Active in policy |
| Human | `xue_GSE44183` | `GSE44183` | Oocyte → morula (4–8 cell ZGA) | `embryo` | `TPM` | Active in policy |
| Human | `xu_GSE157329` | `GSE157329` | CS12–CS16 early organogenesis | `embryo` | `CPM` (`UMI-CPM`) | Active in policy |
| Human | `alghadeer_GSE184749` | `GSE184749` | Fetal tooth epithelium (9–22 wk) | `fetal_tooth` | `CPM` (`UMI-CPM`) | Active in policy + pediatric caution |
| Human | `cao_GSE156793` | `GSE156793` | Mid-gestation fetal (72–129d, 15 organs) | `fetal_multi_organ` | `CPM` (`UMI-CPM`) | Active in policy |
| Human | `gse247382_human_placenta` | `GSE247382` | 1st-tri CVS (`n=124`) + 3rd-tri placenta (`n=43`) | `placenta` | `TPM` | Active in policy |
| Human | `gse89497_human_trophoblast` | `GSE89497` | W8/W24 `CTB`/`STB`/`EVT` Smart-seq2 (`1,374` QC-clean cells) | `placenta` | `TPM` | Active in policy |
| Human | `gse106487_human_spermatogenesis` | `GSE106487` | Adult spermatogenic stages (`3,059` fertile cells, 9 donors; NOA excluded) | `testis` | `TPM` | Active in policy |
| Human | `gse86146_human_fetal_pgc` | `GSE86146` | Fetal primordial germ cells W4–W26 (`2,621` cells, 29 embryos) | `embryo` | `TPM` | Active in policy |
| Human | `gse142585_human_testis_scrna` | `GSE142585` | Adult testis Drop-seq (`13,837` cells, 4 donors) | `testis` | `UMI-CPM` | Active in policy |
| Dog | `gse200470_dog_oocyte` | `GSE200470` | Isolated mature oocytes (`n=4`) | `ovary` | `TPM` | Active in policy |
| Dog | `gse256514_dog_oocyte` | `GSE256514` | Isolated mature oocytes (`n=3`) | `ovary` | `TPM` | Active in policy |
| Dog | `gse347336_dog_prenatal_brain` | `GSE347336` | Prenatal brain E40–E60 (`21` samples, 7 embryos) | `fetal_brain` | `TPM` (exonic-union) | Active in policy |
| Dog | `gse92283_dog_embryonic_gonad` | `GSE92283` | Healthy control embryonic gonads d34–d44 (`20` controls; DSD excluded) | `embryo` | `TPM` | Active in policy |
| Dog | `gse126031_dog_placenta` | `GSE126031` | Healthy mid-gestation & prepartum placenta (`6` placentas; abortion excluded) | `placenta` | `TPM` (exonic-union) | Active in policy |
| Mouse | `gse200470_mouse_oocyte` | `GSE200470` | Isolated mature oocytes (`n=5`) | `ovary` | `TPM` | Active in policy |
| Mouse | `gse152248_mouse_placenta_snrna` | `GSE152248` | E9.5–E14.5 trophoblast nuclei (`16,836` nuclei, 13 lineages) | `placenta` | `UMI-CPM` | Active in policy |
| Mouse | `gse109033_mouse_testis_scrna` | `GSE109033` | Adult mouse spermatogenesis 10x (`4,651` cells, 3 replicates) | `testis` | `UMI-CPM` | Active in policy |
| Mouse | `gse66582_mouse_preimplantation` | `GSE66582` | Preimplantation MII oocyte → ICM (`7` in vivo stages; mESC excluded) | `embryo` | `TPM` | Active in policy |
| Mouse | `emtab6967_mouse_gastrulation` | `E-MTAB-6967` | Gastrulation E6.5–E8.5 10x (`116,312` QC-passed cells, 37 lineages, 36 samples) | `embryo` | `UMI-CPM` | Active in policy |
| Human | `gse213796_human_inner_ear` | `GSE213796` | Primary fetal W7.5/W9.2 + adult vestibular inner ear (`23,792` QC cells, 3 specimens) | `inner_ear` | `UMI-CPM` | Protected safety-niche screen only |
| Human | `gse142653_human_fetal_pituitary` | `GSE142653` | Primary developing pituitary W7–W25 (`4,113` QC cells, 21 embryos, 14 lineages) | `pituitary` | `UMI-CPM` | Protected safety-niche screen only |

> **Protected safety-niche screens & pediatric cautions:** `gse213796_human_inner_ear` and
> `gse142653_human_fetal_pituitary` are registered strictly as `status="managed_safety_niche"`
> (never promoting protected sensory/neuroendocrine niches into `RA`). Empirically confirmed
> inner-ear hair-cell hits (`CCDC195`, `C1orf232`, `CTXND2`, `ADAD1`, `CIMIP4`), brainstem
> pre-Bötzinger respiratory neurons (`DBX1`), and canine cochlear `TECTA` are surfaced via
> `antigen_annotations.sensory_niche_cautions()` (`niche_caution`), while postnatal
> developmental-window cautions (`AMELX`, `AMELY`, canine `LIN28A`/`LIN28B`/`IGF2BP1`) are
> surfaced via `antigen_annotations.pediatric_cautions()` (`pediatric_caution`). See also
> [ncorf-targets.md](ncorf-targets.md) for empirically translated uORFs/ncORFs via `orfdata`.

![OncoRef Data Modalities & Screening Decision Architecture](images/oncoref-data-decision-tree.png)

### Reusable general-purpose API (gene mapping, exonic-union TPM, & full-gene loading)

```python
from oncoref import antigens, developmental

# 1. Inspect full provenance metadata (PMID, DOI, license, unit, caveats)
sources = developmental.developmental_sources(species="all")
pl_sources = developmental.placental_sources(species="all")
germ_sources = developmental.germline_sources(species="all")
meta = developmental.source_metadata("gse106487_human_spermatogenesis")

# 2. Map arbitrary gene IDs, symbols, synonyms, or entity_ids in/out
mapped = developmental.resolve_gene_queries(["PRAME", "ENSG00000164458", "PRR20A"], species="human")

# 3. Load full-gene normalized expression directly from datacache (rolled up to PEG or Ensembl)
expr = developmental.load_source_expression(
    "gse247382_human_placenta", genes=["NY-ESO-1", "PLAC1", "PAGE2"], map_to="entity_id", download=True
)

# 4. Convert any full-length bulk RNA-seq raw count matrix to exonic-union TPM
lengths_bp = developmental.exonic_union_gene_lengths_bp("dog")
# tpm = developmental.counts_to_exonic_union_tpm(raw_counts_df, species="dog")

# 5. Query non-disjoint composite biological-origin sub-categories (G, Dev, Pl, O)
placental_ctas = antigens.table("CTA", species="human", origin="placenta")
core_non_organ_ctas = antigens.table("CTA", species="human", exclude_origin="CTA-O")
```

---

## Historical source assessment (2026-10-26)

Update (2026-10-26): the [uniform quantitative proposal](audits/cta-quantitative-20261026/index.md)
now imports all genes from E-MTAB-9388 as developmental TPM evidence. Brachyury
qualifies quantitatively; the source is one early embryo, so later-fetal and
independent-embryo coverage described below remains outstanding.


Assessment date: 26 October 2026. This is a source and evidence-gap assessment,
not an ingestion-complete developmental atlas. The
[biological membership set](audits/cta-membership-20261026/index.md) now includes
TBXT, AFP, GPC3, CLDN6 and SALL4 through reviewed gene-specific primary evidence,
with adult-expression concerns preserved.

**Brachyury is TBXT (historical symbol T), ENSG00000164458.** The current
reference-bound expression screen places it in Neither / Antibody. It should
be evaluated as a developmental/lineage target with explicit adult-expression
review, rather than assuming that an embryonic label proves adult absence.

## Why brachyury needs additional adult coverage

A primary human study assessed gene expression in 60 and IHC in 56 nucleus
pulposus specimens and reported brachyury in adult cells across age and
degeneration groups. This is a concrete adult compartment often absent from
routine bulk-normal panels. Other studies report age-dependent findings, so
specimen state and antibody specificity must be reconciled rather than reducing
the evidence to a single presence/absence flag.
[Richardson et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28473691/),
[Tang et al., 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5321132/).

Chordoma clinical experience also needs careful interpretation. The randomized
GI-6301 vaccine/radiotherapy trial had one partial response in each arm and did
not establish the proposed benefit. A later single-arm BN-Brachyury/radiotherapy
study reported two partial responses among 26 evaluable patients and missed
its predefined response goal. These observations establish clinical experience,
not general efficacy or tolerability of all TBXT-targeting modalities.
[Randomized phase II study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8100546/),
[Cote et al., 2024](https://acsjournals.onlinelibrary.wiley.com/doi/full/10.1002/cncr.35477).

## Data to add

| Evidence layer | Primary sources | What to retain and why |
|---|---|---|
| Early embryonic lineage | [Tyser human gastrulation atlas](https://www.nature.com/articles/s41586-021-04158-y) | Cell counts and annotations, exact embryo/stage and anatomical lineage. Early axial mesoderm/notochord programs can be missed by later fetal organ sampling. A single-embryo dataset cannot establish population prevalence. |
| Early organogenesis | [Human embryo atlas, 2023](https://www.nature.com/articles/s41556-023-01108-w); [post-gastrulation spatial atlas, 2026](https://doi.org/10.1038/s41586-026-10545-0) | Embryo, stage, dissected region, spatial coordinates and cell-state labels. Spatial context distinguishes lineage-localized expression from a broad whole-embryo signal. Confirm access and licensing for each actual matrix before registration. |
| Multi-organ fetal expression | [Cao et al. fetal atlas](https://pubmed.ncbi.nlm.nih.gov/33184181/) and [DESCARTES data portal](https://descartes.brotmanbaty.org/bbi/human-gene-expression-during-development) | Raw/processed expression and donor-level metadata across 15 organs. Useful for a general developmental nomination source; it does not cover every early transient lineage or every developmental stage. |
| Musculoskeletal development | [Human embryonic skeletal atlas](https://www.nature.com/articles/s41586-024-08189-z) | RNA and spatial evidence for joint/cartilage and related developmental states. Include adult disc/nucleus-pulposus studies separately; fetal skeletal coverage cannot stand in for adult absence. |
| Adult normal and rare cells | Existing pinned HPA/GTEx/cell evidence, plus the adult nucleus-pulposus primary studies above | Donor, age, degeneration/inflammation, precise disc compartment, assay identity and protein controls. Broaden other candidates to their relevant adult residual lineages and regenerative states. |
| Tumor recurrence and lineage | Patient chordoma bulk/single-cell cohorts, including [GSE239531](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE239531), linked to its [primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10824073/) | Malignant-cell assignment, patient denominator, site, treatment status, tumor subtype and assay. Cell-line dependency data are useful but cannot substitute for patient occurrence or normal-cell coverage. |
| Protein and presented antigen | Gene-specific IHC/proteomics and [HLA Ligand Atlas](https://hla-ligand-atlas.org/welcome), with its [primary methods paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8054196/) | Keep gene, isoform/protein, peptide and HLA identities separate. A missing mass-spectrometry observation is detection-limited; normal RNA and protein do not directly quantify peptide presentation. |
| Clinical evidence | Primary trial reports and trial registries | Modality, product, antigen identity, HLA where applicable, tumor response denominators, adverse events and attribution. Separate registration, immune responses, objective tumor response and toxicity findings. |

The existing normal-cell source registry already contains staged **fetal corneal
data from GSE155683**, alongside its adult data. That is a useful stage-aware
ingestion precedent, not general embryonic or fetal coverage. Its fetal rows
must not enter adult-normal exclusions by accident.

## Integration contract

Each downloaded artifact needs an accession/version, public source URL, license,
content hash and immutable source receipt. Keep native counts, normalized values
and their actual units; the current human HPA nTPM thresholds do not transfer
directly to sparse single-cell counts, CP10K, TPM or other species.

Every observation needs an exact gene ID and annotation release, transcript/
protein identity where measured, species, donor/embryo, independent specimen,
anatomy, cell type, assay, developmental stage and physiological state. Record
whether age means post-conception weeks, gestational weeks or another convention;
retain the original label and uncertainty. In-vitro embryo models, organoids,
adult stem cells and mouse atlases must be separate source classes, not human
in-vivo observations.

Summaries must expose the independent donor denominator, per-donor distribution,
detected-cell fractions and technical coverage. Do not treat thousands of cells
from one embryo as thousands of independent donors. Missing cell types, stages,
normal organs or non-detection remain explicit gaps. Maternal, placental and
fetal compartments require distinct labels.

Developmental nomination should be a separate evidence field beside adult
normal-expression results and tumor recurrence. It can nominate TBXT, AFP,
CLDN6 and other independently supported targets for review without silently
overriding their adult findings. In the current policy AFP has a normal-RNA
exclusion and CLDN6 a high-normal-RNA exclusion; a developmental label alone
does not revise those measurements.

## Recommended first implementation

Register and checksum the gastrulation, organogenesis and DESCARTES inputs;
retain their original donor/stage annotations. Build a reference-bound TBXT
case report joining embryonic lineage, adult disc, patient chordoma and clinical
records. Audit gene-specific reagent/isoform identity and measured adult normal
contexts to refine risk and developmental coverage for the biological members. Apply the same source
contract to other developmental nominees. No new developmental classification
cutoff or automatic fetal-expression admission is established by this assessment.
