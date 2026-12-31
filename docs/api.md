# oncoref API Guide

`oncoref` keeps its historical flat top-level imports for compatibility, but new
code should prefer the semantic submodules below. They make the domain boundary
clear and avoid guessing whether a broad name such as `coverage` or `peptides` is
general or specific to cancer-testis antigens (CTAs).

Package boundary: oncoref is the upstream home for empirical base facts and
canonical identifiers that are ready to be reused across the PIRL stack.
pirlygenes owns purpose-specific gene sets and panels; trufflepig owns
per-sample interpretation, QC narration, and rule firing. As a rule of thumb,
source-anchored measurements with denominators, confidence intervals, cohorts,
PMIDs/DOIs, or shared ontology implications belong in oncoref. Opinionated gene
selections and target-to-therapy registries belong in pirlygenes. One-sample
rules belong in trufflepig. When a missing data field, gene universe,
bundle-integrity rule, or source-QC decision affects shared reference artifacts,
the durable fix should live or be exposed here rather than only in a downstream
compatibility layer.

## Guide Map

Read the guide from concepts to operations:

| Layer | Start here |
| --- | --- |
| Species and named datasets | [Species and Datasets](#species-and-datasets) |
| Canonical cancer and gene identities | [Cancer Vocabulary](#cancer-vocabulary), [Gene Identity](#gene-identity) |
| Expression reads, artifacts, and normalization | [Expression And Normalization](#expression-and-normalization) |
| RNA-to-protein calibration | [RNA-to-Protein Calibration](#rna-to-protein-calibration) |
| Clinical and epidemiological reference facts | [ICI Response](#ici-response), [Therapy Benefit and Toxicity](#therapy-benefit-and-toxicity), [Burden, TMB, Fusions, and Signatures](#burden-tmb-fusions-and-signatures) |
| Cancer-testis antigen and panel calculations | [CTA Antigens](#cta-antigens), [Generic Antigen Panels](#generic-antigen-panels) |
| Downloads, caches, and release metadata | [Data Management](#data-management) |
| Historical import paths | [Compatibility Modules](#compatibility-modules) |

Within each section, the intended use and primary modules come first. Detailed
schema, provenance, fallback, and migration contracts follow.

## Species and Datasets

Use `oncoref.human`, `oncoref.dog` (alias `oncoref.canine`), and `oncoref.mouse` for explicit species entry points.
Each exposes named dataset modules and conceptual groups such as `references`,
`expression`, `cancer`, `antigens` and `normalization`.

```python
from oncoref import canine, human_protein_atlas

human_protein_atlas.rna_consensus()
canine.barkbase.source()  # provenance, units and acquisition status
canine.barkbase.read(offline=True)  # verified cache or configured overrides
canine.antigens.coverage()
```

Datasets also have top-level modules: `oncoref.human_protein_atlas`,
`oncoref.barkbase`, `oncoref.bgee_srp009687`, `oncoref.bgee_srp181218`,
`oncoref.pfizer_canine_protein`, `oncoref.pfizer_canine_rna`, `oncoref.doga` and
`oncoref.gse304066`. Species modules reference those exact modules. Pending source
integration remains explicit in `source()` metadata and `read()` errors.

See [Species and data groups](species.md) for source coverage, native-unit
contracts, offline asset configuration and the dynamic compatibility API.

## Cancer Vocabulary

- `oncoref.cancer_ontology` — cancer-type registry, aliases, parent/child tree,
  lineage/family groupings, molecular subtype axes, mismatch repair (MMR) and
  microsatellite instability (MSI) classifier-status semantics, matched normal
  tissues, source-scoped evidence resolution, and display helpers.
- `oncoref.cohorts` — expression/source cohort IDs, computed aggregate cohorts,
  source versions, and mixture-cohort flags.

Use these when asking "what cancer type or cohort does this code mean?"
Prefer the DataFrame-returning query helpers when code will be passed into
other oncoref domains; they keep the result type and columns stable.

### Ontology and category model

The registry separates hierarchy from taxonomic level. `parent_code` is the
tree edge, while `ontology_level` (`grouping`, `type`,
`molecular_subtype`, `evidence_scope`) and `ontology_kind`
(`computed_union`, `source_scope`, `anatomic_type`,
`molecular_status_subtype`, etc.) say what kind of node a row is. Do not infer
semantic level from `mixture_cohort`; that legacy flag only says the reference
cohort/source is pooled or source-scoped. For example `CRC_MSI` is a
`molecular_subtype` under `CRC` but remains a source-scope clinical evidence
row, while `OV` is an anatomical grouping and `FTC` / `PPC` are anatomical
cancer types. Pure clinical fact scopes such as `NET_NONPANCREATIC` and
`NEN_EXTRAPULMONARY_HG` use `ontology_level="evidence_scope"` so they do not
look like groupings with missing children. Differentiation and grade are
orthogonal sparse axes: use `differentiation="NEC"` for native neuroendocrine
lineage labels, or `grade_tier="high"` for normalized high-grade rows, without
treating either one as a parentless cancer type.

### Expression and classification backing

Expression/classification backing is explicit. Use `reference_source`,
`cancer_type_reference_source()`, `cancer_type_reference_code()`, or
`cancer_type_records(reference_source=...)` instead of inferring from
`mixture_cohort` or from whether a code is anatomical or molecular. The enum is
data-driven:

- `own_cohort` — this code has its own separable expression cohort.
- `member_union` — this code is backed by a union of expression-bearing member
  cohorts; reportability is controlled separately by `is_classification_target`.
- `parent` — this code carries an annotation/slice but should be reported at
  its nearest reportable ancestor.
- `none` — pure provenance or unsupported scope; walk up the tree if a coarser
  call is needed.

Classification eligibility and reference availability are separate gates.
`is_classification_target`, `classification_target_codes`, and
`cancer_type_records(classification_target=True)` preserve the reviewed owner
registry policy and additionally require `reference_source` to be `own_cohort`
or `member_union`. A reference can therefore make a reviewed target unavailable,
but adding comparison data cannot promote a validation-only cohort into a
diagnosis. CMN, for example, remains non-classifying even though its microarray
TPM proxy is returnable for marker/rank validation. `COAD_MSI`, `COAD_MSS`,
`READ_MSI`, and `READ_MSS` are `own_cohort` because the TCGA COAD/READ MSI
partitions have separable expression; `CRC_MSI` is a reviewed classification
target backed by a `member_union` over `COAD_MSI ∪ READ_MSI`, not merely an
annotation. A molecular slice falls to `parent` when oncoref has not measured a
separable cohort, as with the current STAD/UCEC molecular subtype rows.

Computed expression pools are also explicit. Use `computed_union_codes()` for
registry rows whose `expression_source="computed"` and
`reference_source_codes("member_union")` for all member-union
references, including source-scope unions such as `CRC_MSI`, `NSCLC`, and
`SGC`. SGC remains a reference-only union because its reviewed
`is_classification_target` policy is false.

Source-scope union membership is all-or-nothing. BTC declares `CHOL ∪ GBC` and
now reports a `member_union` only because both members have selected expression
matrices. Before the direct GSE139682 GBC reference was published, BTC reported
`reference_source="none"` rather than returning CHOL alone as pan-BTC data.

### Category queries

For category-aware downstream code, start with
`cancer_type_category_schema()` and `cancer_type_category_summary()`. The schema
is the compact public vocabulary for `ontology_level`, the observed
`ontology_kind` values, and `reference_source`; the summary reports counts and
example codes for every observed level/kind/reference-source combination. This
is the intended replacement for ad hoc tests like "has children", "is
mixture_cohort", or "does the code name contain MSI".

### Examples

```python
from oncoref import cancer_ontology, cohorts, expression

cancer_ontology.resolve_cancer_type("prostate")
cancer_ontology.cancer_type_tree("CRC")
cancer_ontology.cancer_type_path("COAD_MSI")

# CRC plus anatomical children and molecular leaves.
crc = cancer_ontology.cancer_type_records(under="CRC")
crc["code"].tolist()
crc[["code", "parent_code", "ontology_level", "ontology_kind"]]

# Cross-cutting molecular axes can be intersected with hierarchy or lineage.
msi_crc = cancer_ontology.cancer_type_records(subtype_group="MSI", under="CRC")
epithelial_msi = cancer_ontology.cancer_type_records(
    subtype_group="MSI", lineage_group="Epithelial"
)
source_scope_msi = cancer_ontology.cancer_type_records(
    under="CRC", ontology_level="molecular_subtype", ontology_kind="molecular_source_scope"
)
classification_targets = cancer_ontology.cancer_type_records(classification_target=True)
clinical_fact_scopes = cancer_ontology.cancer_type_records(classification_target=False)
computed_pools = cancer_ontology.computed_union_codes()
member_union_refs = cancer_ontology.reference_source_codes("member_union")
cancer_ontology.cancer_type_category_schema()
cancer_ontology.cancer_type_category_summary()
cancer_ontology.cancer_type_reference_source("CRC_MSI")
cancer_ontology.cancer_type_reference_code("STAD_MSI")

# The MMR/MSI classifier axis keeps positive, negative, and confounder classes
# explicit. STAD_MSI exists as an ontology code, but expression_only=True
# excludes it until split STAD subtype expression shards are built.
cancer_ontology.mmrd_cancer_codes()
cancer_ontology.pmmr_cancer_codes(under="CRC")
cancer_ontology.mmr_confounder_cancer_codes()
cancer_ontology.mmr_hypermutated_confounder_codes()
cancer_ontology.mmrd_cancer_codes(expression_only=True)
cancer_ontology.cancer_mismatch_repair_status("UCEC_POLE")

# COAD_MSI / READ_MSI keep anatomical expression context but resolve evidence
# rows through CRC_MSI when published sources are colorectal-level.
msi_crc[["code", "evidence_source_code", "normal_tissue_code", "hpa_tissues"]]

# Join scalar references for the returned codes.
cancer_ontology.cancer_type_reference_data(msi_crc)

# Ask whether each ontology node has a direct expression reference, a computed
# member-union reference, parent fallback, or no expression backing.
cancer_ontology.expression_reference_coverage(subtype_group="MSI", under="CRC")
cancer_ontology.coverage_for_cancer_type("ASTB")

# Use codes directly with expression accessors.
codes = cancer_ontology.cancer_type_codes(subtype_group="MSI", under="CRC")
expression.cancer_reference_expression(codes)

# Matched normal RNA expression is an explicit HPA read.
cancer_ontology.matched_normal_tissue_expression("COAD", genes=["ENSG00000141510"])

cohorts.cohort_registry_df()
```

### Cohort sample counts

`cohort_registry_df()` describes physical source cohorts. For a non-computed
cohort, `n_samples` is the number of matrix rows before diagnosis or histology
routing, while `n_codes` is the number of canonical cancer codes receiving
samples from that source. Per-code routed counts are available from
`cancer_reference_expression_availability(..., reference_source="summary_rows_all",
sample_qc="all", all_sources=True)`.

For example, `GSE294016_BARTL_2025_SGC` contains 95 physical matrix rows and
feeds two cancer codes. Its released histology-specific references contain 57
ADCC samples and 3 ACINIC samples; the other 35 source rows are different
histologies and are deliberately excluded from those two references.

### Consumer readiness

`expression_reference_coverage()` is the ontology-wide readiness table for
classifier consumers. It distinguishes direct observed-bulk source matrices
from single-cell donor pseudobulks and microarray proxies,
computed member-union references for curated grouping/source-scope codes such as
`NET`, `CRC`, `CRC_MSI`, `NSCLC`, and `SGC`, parent fallback via
`classification_reference_code`, explicit `is_classification_target` eligibility,
matched normal tissue availability,
molecular/fusion-only definitions, canonical gene/proteoform space, data/source
matrix versions, and a conservative `consumer_recommendation`:
`direct_reference`, `computed_reference`, `reference_only`, `parent_reference`,
`molecular_only`, or `unsupported`. SGC is `reference_only`: its histology-member
union remains available for comparison, but the source/therapy grouping is not a
valid final classification label.
`has_direct_expression_reference` remains literal; computed groupings use
`expression_reference_kind="computed_union"` and expose their pooled member codes
in `computed_expression_member_codes`. HCL is a concrete example of the
difference between availability and classification eligibility: its five-donor
T0 malignant-cell pseudobulk is a direct reference with
`expression_reference_kind="single_cell_pseudobulk"`, but the non-comparable
nTPM proxy remains `reference_only` and has no `classification_reference_code`.
EPN follows the same consumer contract: its 11 diagnosis-stage, patient-level
malignant-cell mean-TPM pseudobulks are direct reference-only profiles, not
bulk-TPM-comparable classifier targets.
CRANIO is likewise reference-only: OpenPBTA release v23 contributes 29
independent pediatric primary tumors from its stranded RSEM-TPM matrix, including
20 harmonized adamantinomatous tumors and nine tumors not molecularly classified.
The cohort contains no papillary tumors, so oncoref does not infer CTNNB1, BRAF,
or papillary status and does not treat it as independently classification-ready.
DIPG adds 32 independent initial solid-tumor donors from the OpenPBTA poly-A and
stranded RSEM-TPM matrices. Every included profile has both integrated and
harmonized H3 K28-mutant source diagnoses—the OpenPBTA label corresponding to the
canonical H3 K27-altered entity. Unannotated, H3-wild-type, IDH-mutant,
non-initial, and duplicate-donor profiles remain explicit exclusions; the mixed
library preparation keeps the cohort reference-only.
VSCC contributes nine independent invasive tumors from PRJNA994918. The
checksum-pinned NCBI Gene Feature counts are converted to length-normalized TPM,
and all nine profiles pass QC. The cohort contains primary and recurrent disease
plus one metastatic-site biopsy, so its small mixed-origin reference remains
non-classifying. Sample-level provenance retains all 13 pathology-confirmed study
tumors and only reports HPV status from the publication's direct
hybridization-capture and PCR evidence.
MENINGIOMA contributes 384 public GSE270638 tumor profiles from a
checksum-pinned HTSeq raw-count matrix. Ensembl-release-112 gene lengths convert
the counts to TPM; 379 profiles pass the source-matrix QC policy and feed the
derived reference, while five concentration-QC failures remain visible in the
sample and QC manifests. The larger `n=994` free-text design statement is not
treated as available data because GEO exposes only these 384 samples.
The table intentionally does not
synthesize marker-program or discriminator fallbacks; those remain consumer-layer
choices in packages such as trufflepig.

## Gene Identity

- `oncoref.gene_ids` — canonical ENSG space, alt-haplotype / retired Ensembl ID
  migration, symbol/synonym resolution, and report-facing gene labels.
- `oncoref.genome` — optional (`pip install 'oncoref[genome]'`) pyensembl-backed
  transcript/gene lookup and transcript-to-gene aggregation for source matrices.

### Resolution contract

Use the gene-id helpers before building expression artifacts or joining
downstream gene sets to oncoref references. `canonical_gene_id()` is the primary
any-identifier entry point for the shipped ENSG + symbol/synonym space: it
normalizes versioned or case-varied Ensembl gene IDs, follows retired/alt ENSG
aliases into the canonical space, resolves symbols and synonyms, and returns
`None` for inputs that cannot be mapped to a canonical oncoref gene.
`canonical_gene_symbol()`, `display_gene_name()`, and `short_gene_name()` use
the same resolver so report code does not invent a separate symbol mapping.
`entrez_gene_mappings()` and `resolve_entrez_id()` expose the filtered NCBI
Entrez/GeneID table used by the resolver; it covers live IDs from NCBI dbXrefs
or current symbols plus discontinued IDs redirected through NCBI gene_history.
`gene_identifier_mapping_coverage()` and
`gene_identifier_mapping_summary()` make the shipped ENSG, symbol/synonym, and
Ensembl-alias coverage explicit for migration audits, including non-unique
symbols and missing-symbol rows. They do not claim that RefSeq or UniProt
coverage is complete.

### Examples

```python
from oncoref import canonical_gene_id, canonical_gene_symbol, display_gene_name, gene_ids

canonical_gene_id("GNB2L1")        # previous symbol -> ENSG00000204628
canonical_gene_id("7157")          # Entrez/GeneID -> ENSG00000141510
canonical_gene_symbol("GNB2L1")    # previous symbol -> RACK1
display_gene_name("ENSG00000005955")  # retired Ensembl id -> GGNBP2
gene_ids.gene_identifier_mapping_summary()
```

## ICI Response

- `oncoref.ici_response` — checkpoint-inhibitor response anchors, anti-PD-1
  shortcuts, regimen-aware lookups, extracted objective response rate (ORR)
  estimates, and pooled response summaries.

### Regimen selection

`DEFAULT_ICI_REGIMEN_PRIORITY` is the unpinned regimen priority
(`PD-1`, then `PD-L1`, then `PD-1+CTLA-4`). The older
`REGIMEN_FALLBACK` name remains available in `oncoref.ici` for compatibility.

`selected_ici_regimen(code, inherit=True)` identifies the regimen selected by
`best_available_ici_response(code, inherit=True)`, including source-scoped and
ancestor evidence. Pass the same `inherit` setting to both helpers; audited gaps
and missing values return no regimen. The legacy `cancer_ici_regimen(code)` keeps
its source-scope-only behavior and does not walk ancestors.

### Examples

```python
from oncoref import ici_response

ici_response.apd1_response("SKCM")
ici_response.best_available_ici_response("SARC_ASPS")
ici_response.ici_response_by_regimen("SKCM")
ici_response.ici_response_estimates_df()
ici_response.ici_source_locator_audit_df()
```

### Evidence and source audit

`ici_response_estimates_df()` is the auditable long table behind the compact
ORR anchors. Each row has a stable `estimate_id`; compact
`cancer_ici_response_record(...)` / `apd1_response_df()` rows expose that pointer as
`source_estimate_id`. `ici_source_locator_audit_df()` has exactly one row per
`estimate_id` and records the public source URL, document kind, table/figure/section
locator, match evidence, and audit date.

Use the estimates table for analysis and the locator table to inspect how an
estimate was checked. `source_endpoint_label` and `source_population_label` are
normalized oncoref labels for comparison; they are not represented as verbatim
quotes from the paper.

`source_locator_status` distinguishes:

- `verified`: the endpoint and row-specific numeric evidence matched a source block,
  or the extraction note named the exact table or figure.
- `source_section`: the cited evidence was previously verified and a real public
  results/abstract section is available, but the audit did not recover a more exact
  numeric block.
- `citation_only`: the cited evidence was previously verified, but the public source
  record exposed no usable text block. The locator is intentionally blank.
- `located_unverified`: a block matched, but the estimate remains explicitly
  unverified because its population or value could not be confirmed.
- `not_verified`: no supporting source block was confirmed.
- `not_applicable`: a curator-derived value has no single source location.

These are locator checks, not independent validation of the population, endpoint,
or denominator. The [TMB/ICI/aPD1 audit](curation-audit.md) records source failures
that passed earlier numeric matching and identifies outstanding review work.

`ci_basis` distinguishes source-reported intervals from calculated 95% intervals:
`computed_wilson` for the standard pooled/count-derived interval and
`computed_clopper_pearson` where an evidence row explicitly uses the two-sided exact
binomial interval. It also distinguishes `not_reported`, `source_unavailable`,
`not_verified`, and `not_applicable`. Reported intervals retain source-specific levels
such as 80% or 90% in their extraction notes; they must not be assumed to be uniformly 95%.
`ci_low_status` and `ci_high_status` preserve numeric, `NR`, and `NE` bounds
independently. `value_status` likewise distinguishes numeric, not-reached,
not-estimable, not-reported, and unverified values. There are no remaining legacy
`not_extracted` states in these fields.

`value_basis` controls interpretation and pooling:

- `reported` is a value reported for the named source population.
- `computed_from_counts` is calculated from source-reported response counts.
- `inferred_from_outcomes` is implied by reported outcomes but was not a named
  endpoint; it is excluded from pooling.
- `derived_cross_cohort` combines source cohorts or treatment arms and is excluded
  from pooling.
- `reported_context` preserves an overlapping subgroup or comparator and is excluded
  from pooling.
- `derived_blend` is a curator-modeled value without a single trial estimate and is
  excluded from pooling.

`pooled_ici_response()` prefers direct evidence for the requested metric and regimen
before trying the code's evidence-source fallback; it does not walk ancestors.
The default uses primary rows only (`include_alternates=False`) and selects one
regimen, recorded as `selected_regimen`. Explicit alternate pooling is blocked
when contributors share a citation, NCT identifier, or normalized trial identity.
The source records remain available when `pooling_block_reason` explains a block.
This conservative check does not establish independence or clinical comparability.
Non-poolable value bases are removed before selecting the source. Verification and
primary/alternate filters then apply to that source without silently substituting
a different population. For example, ADCC combination pooling uses its direct
trials, while pinned ADCC anti-PD-1 pooling uses the pan-salivary SGC source.

The non-ACC salivary combination cohort is retained as context for ACINIC, not as
an acinic-cell-specific estimate ([Vos et al.](https://www.nature.com/articles/s41591-023-02518-x)).
Likewise, the pan-salivary pembrolizumab comparator under ADCC remains context,
not an ADCC combination pool input ([KEYNOTE-158](https://pubmed.ncbi.nlm.nih.gov/35777186/)).
These contextual rows retain their reported treatment regimens and values in the
long table but are excluded from pooling.

The audit can be reproduced with:

```bash
python scripts/audit_ici_source_locators.py --write-estimates
```

The script retrieves one public source document at a time and stores compressed
cache entries under `~/.cache/oncoref/ici-source-locator-audit`, keeping the source
corpus out of memory.

### Audited response gaps

Some cancer codes have no defensible *representative* ORR because response is
determined by a stratifying subtype rather than by the entity itself. These carry a
curated row with a blank `orr_pct` and blank `regimen`, and resolve with
`inheritance_kind="direct_missing"` and `has_ici_response_source=True` — the same
audited-gap contract `oncoref.tmb` uses. `source_scope` and `missing_reason` record
why no value exists, and the gap stops the resolver's parent walk, so a code with a
reviewed gap never inherits an ancestor's ORR instead. The gap is reported whether or
not `inherit` is set, and `cancer_ici_response_record(...)` returns the gap record
rather than `None`. The per-regimen views (`fallback=False`) return an empty mapping,
since a gap names no regimen.

Only codes declared in the module's reviewed gap set may carry a blank `orr_pct`; an
undeclared blank still raises, so a data-entry slip cannot be promoted to an
"audited" gap.

```python
from oncoref import ici_response

ici_response.ici_response_source("CRC")["missing_reason"]
# 'response_is_mmr_stratified_not_aggregate'
```

Current gaps, with the reason recorded on each row:

| Code | Why there is no representative ORR | Use instead |
| --- | --- | --- |
| `CRC` | mismatch-repair stratified: MSI-H/dMMR responds, MSS essentially does not | `CRC_MSI` |
| `RCC` | member histologies anchored on separate trials spanning 9.5% to 41.6% | `KIRC`, `KIRP`, `KICH`, `RCC_NCC` |
| `BRCA` | curated anchors are receptor-subtype (TNBC) anchors only | `BRCA_TNBC` |
| `BRCA_Basal` | TNBC trials do not estimate response in PAM50-selected basal-like disease | `BRCA_TNBC` for receptor-defined TNBC only |
| `SARC` | histology-determined, from 0% (LMS, EWS, GIST) to 62% (KS) across curated histologies | per-histology `SARC_*` |
| `UCEC_POLE` | selected case reports and small subgroups do not establish a representative subtype ORR | source-specific evidence in the audit |
| `COAD`, `READ`, `UCEC` | legacy prevalence models are not measured ORRs | molecularly specified cohorts |
| `UCEC_CNH`, `UCEC_CNL`, `LUAD_STK11` | the source population does not isolate the ontology subtype | original source populations |
| `UVM` | the former PD-1 anchor combined PD-1 and PD-L1 agents | regimen-specific evidence in the endpoint table |
| `DIPG`, `MBL` | inferred zero responses were not formal reported ORR endpoints | contextual trial outcomes |

`STAD_MSI` is not an ICI gap: KEYNOTE-059 reports a 57.1% ORR (4/7; 95% CI
18.4–90.1) for its MSI-high gastric/GEJ subgroup, so the subtype has its own
low-confidence anchor instead of inheriting `STAD`'s 11.6% all-comer ORR. Its TMB remains
an audited gap because the curated genomic sources do not report an MSI-stratified
gastric median.

The same gap contract applies to the legacy aPD1 accessors. The removed `COAD`,
`READ`, and `UCEC` models remain non-poolable audit context in the endpoint table.
A code with no curated row
at all still reports `inheritance_kind="missing"` with
`has_ici_response_source=False`, so a reviewed gap stays distinguishable from an
uncurated one on the resolver, record, and CLI surfaces. The scalar value accessor
returns `None` for both. The per-regimen views (`fallback=False`) return `{}` for both,
since neither has a row for any regimen — use `ici_response_source(...)` when that
distinction matters.

## Therapy Benefit and Toxicity

- `oncoref.therapy_evidence` — source-anchored clinical benefit, toxicity, and
  safety-signal facts. Target-to-drug registries and treatment-selection panels
  remain downstream in pirlygenes.

`therapy_benefit_toxicity_evidence()` returns the seven migrated evidence rows
with stable `evidence_id` values, disease/subtype and line-of-therapy context,
structured evidence-transfer semantics, and source tokens, anchors, and URLs.
Filters are exact and case-insensitive. When a cancer code and subtype are both
provided, disease-level rows with a blank subtype remain applicable; a
subtype-only query returns exact subtype rows. Use
`include_transferred=False` when cross-indication evidence is not admissible.
Postmarket-signal rows deliberately carry no incidence-like adverse-event or
discontinuation rate.

```python
from oncoref import therapy_evidence

therapy_evidence.therapy_benefit_toxicity_evidence(
    agent="imatinib",
    cancer_code="SARC",
    subtype="gist",
)
```

## RNA-to-Protein Calibration

- `oncoref.rna_protein` — source, matched-sample, and model provenance for
  empirical RNA/protein calibration. Ten CPTAC cohorts contribute 1,023 matched
  tumors to version `cptac-bcm-cohort-v1`.

`rna_protein_calibration_sources()` returns one checksum-pinned RNA source and
one checksum-pinned protein source for every supported CPTAC cohort. It records
the cancer-code mapping, original measurement scale, immutable Zenodo record and
file, byte size, checksum, license, and the exact CPTAC software version and Git
commit whose conventions are used by the builder.

```python
from oncoref import rna_protein

ucec_sources = rna_protein.rna_protein_calibration_sources(
    cptac_cohort="UCEC"
)
tp53_models = rna_protein.rna_protein_calibrations(gene="TP53")
ucec_samples = rna_protein.rna_protein_calibration_samples(
    cptac_cohort="UCEC"
)
```

Run `scripts/build_rna_protein_calibration.py UCEC --download ...` to acquire and
standardize a pair. The builder excludes RNA `_A` adjacent-normal columns,
normalizes known `_T` tumor suffixes, and joins by exact patient ID against the
tumor-only protein matrix. It maps source genes into canonical Ensembl gene
space, excludes ambiguous multi-gene groups and every duplicate canonical-ID
collision, and preserves missing protein observations without imputation. The
RNA scale is upper-quartile-normalized RSEM `log2(x + 1)`; the protein scale is
TMT reference-intensity-normalized `log2` abundance. They are not TPM and should
not be mixed with TPM thresholds.

`scripts/fit_rna_protein_calibrations.py` builds the released model and sample
tables from those standardized pairs. `rna_protein_calibrations()` returns one
row per canonical gene and CPTAC cohort (115,146 rows; 15,087 distinct genes).
The canonical genome-wide proteoform ID and full registry member count accompany
every gene. Identical-protein paralogs—including X/Y PAR pairs—share that
annotation, but their source gene-abundance rows are not summed: aggregation on
either input log scale would invent a measurement. Query the shared
`canonical_proteoform_id` explicitly when downstream code needs to deduplicate
protein identities.

Two models answer different questions:

- `detection_*` models whether the TMT value is observed, conditional on RNA.
  A fitted row uses L2-regularized logistic regression. Coefficients are omitted
  for all-observed, all-missing, constant-RNA, low-event, and failed-fit states.
  `rna_at_50pct_detection` is reported only for a positive slope whose crossing
  lies inside the observed RNA range. A missing TMT value can reflect sampling,
  peptide detectability, or abundance; it is not relabeled as biological absence.
- `quantitative_*` fits ordinary least squares only among observed protein
  values, with at least ten pairs. The table reports slope/intercept, slope
  standard error, Pearson correlation, in-sample R²/RMSE, and analytic
  leave-one-out RMSE. Selection on TMT observation means this is an
  observed-abundance model, not an imputation of missing values.

Models are fit separately inside each cancer cohort; TMT reference scales are
never pooled across cohorts. The explicit sample manifest permits leakage audits
and reproduces every denominator. Metrics named `*_in_sample` are descriptive,
while `rmse_leave_one_out` is the only held-out metric in this release.

The coefficients accept only the recorded upper-quartile RSEM `log2(x + 1)`
scale and predict only the recorded reference-normalized TMT log2 scale, within
the named CPTAC cohort and observed RNA range. They do not accept clean TPM,
claim protein presentation, establish IHC positivity, or make a binary clinical
protein-presence call. HPA tissue/IHC evidence remains a separately typed weak
prior rather than being passed off as matched CPTAC evidence.

`rna_protein_hpa_prior_sources()` exposes the separately pinned HPA v23 RNA
consensus and normal-tissue IHC archives. Both the downloaded ZIP and extracted
TSV byte sizes and SHA-256 digests are part of the source contract, along with
the v23 mirror's CC BY-SA 3.0 license declaration. Rebuild the released prior
with:

```bash
python scripts/build_rna_protein_hpa_priors.py \
  --archive-dir /path/to/hpa-v23-archives \
  --output oncoref/data/rna-protein-hpa-priors.csv.gz
```

`rna_protein_hpa_priors()` returns 13,461 canonical genes in prior version
`hpa-v23-tissue-ihc-v1`. It uses only the 43 tissue labels that match exactly
between the v23 RNA and IHC tables; it does not silently equate labels such as
`stomach` with `stomach 1`/`stomach 2` or `hippocampal formation` with
`hippocampus`. Per gene and tissue, the maximum ordinal IHC observation across
cell types is encoded as Not detected=0, Low=1, Medium=2, or High=3. Gradient,
not-representative, and missing level values are excluded and counted explicitly.
Only genes with at least one canonical, exact-label RNA/IHC ordinal pair enter
the table. Unmapped genes and any source IDs that collide after canonicalization
are excluded rather than merged. Genome-wide proteoform identity and member
count are annotations only; gene-level HPA observations are not summed. The HPA
antibody reliability category remains on every row and may be filtered:

```python
from oncoref import rna_protein_hpa_prior_sources, rna_protein_hpa_priors

sources = rna_protein_hpa_prior_sources()
tp53_prior = rna_protein_hpa_priors(gene="TP53")
approved_fits = rna_protein_hpa_priors(
    ihc_reliability="Approved",
    detection_status="fit",
)
```

The fitted subset is an L2-regularized logistic association between
`log2(HPA consensus nTPM + 1)` and whether any ordinal IHC signal was observed
in the same normal-tissue label. It reports in-sample AUC/Brier score, an
in-range positive-slope 50% crossing when available, and Spearman association
with the four-level tissue maximum. Non-fitted states remain explicit for
all-detected, all-not-detected, low-event, constant-RNA, and failed-fit rows.

This is a coarse cross-tissue prior. It is neither a patient-matched model nor a
quantitative protein-abundance conversion, has no held-out patient metric, and
does not establish tumor protein presence, antigen presentation, or safety.
Use the CPTAC table for matched tumor calibration and keep downstream ranking or
threshold policy in the consumer.

## HPA cancer IHC and RNA

`hpa_cancer_ihc_prevalence()` returns genome-wide scored-patient IHC counts and
fractions. `hpa_cancer_rna_prevalence(cohort="TCGA")` returns native-pTPM RNA
summaries with measured denominators and threshold-positive counts.
`hpa_cancer_rna_ihc_comparison()` joins unpaired cohort summaries using an
explicit crosswalk, retaining missing, incomplete and mismatched groups.

See the [HPA cancer reference guide](hpa-cancer-reference.md) for source release
and hashes, missingness rules, weighted pooling, antibody limitations, six
comparison plots and the downstream migration contract.

## CTA Antigens

The active [Cancer and Reproductive Antigen catalog](target-selection.md) (`oncoref.target-selection.2026-12-08.2`; see also the [Preprint](preprint/index.md) and [Technical Report](antigen-technical-report.md)) classifies **19,893** human Ensembl 115 protein groups (**20,099** coding loci) into **335 CTA, 40 Cancer Antigen only, 174 Reproductive Antigen only, 1,088 Other and 18,256 Unsafe** (`549` candidate union `CA ∪ RA`), alongside native genome-wide canine (`20,082` `CanFam3.1` protein groups, `102` CTAs) and murine (`21,433` `GRCm39` protein groups, `194` *in vivo* CTAs) catalogs.

> **Mental model (`oncoref.antigens` vs. `<species>.antigens`, and `ProteinGroup`):**
> - `oncoref.antigens` is a **Python module** — the single high-level, cross-species query front door (`resolve()`, `table()`, `explain()`, `funnel()`, `sequences()`, `subtract()`, `evaluate()`, `sweep()`, `summary()`).
> - `oncoref.human.antigens`, `oncoref.dog.antigens`, and `oncoref.mouse.antigens` are **`SpeciesDataGroup` objects** hanging off each species module for lower-level species data and provenance tables (`tumor_cohorts()`, `cell_lines()`, `host_exposure()`, `cta_snapshot()`).
> - Each catalog row represents a **`ProteinGroup`** (identical-protein coding loci collapsed into one target unit, e.g. `CTAG1A` + `CTAG1B` → `NY-ESO-1`). Its immutable wire ID on disk remains `PEG:<hash>` (`entity_id`), while everyday Python lookups return `antigens.ProteinGroup` objects via `antigens.resolve()` / `antigens.resolve_many()` backed by one centralized, cached resolver across human, dog, and mouse (handling `PEG:...` IDs, versioned/unversioned Ensembl IDs, Entrez IDs, member symbols, HGNC/MGI/VGNC synonyms, hyphenated CTA names like `MAGE-A4`/`LAGE-1`, and curated immunology aliases like `Survivin`, `Brachyury`, `KK-LC-1`, `P1A`).

For everyday queries across human, dog, and mouse—including unified gene/alias resolution and custom safety, tissue-set, and specificity criteria via `AntigenCriteria`—start with `oncoref.antigens`:

```python
from oncoref import antigens

antigens.summary()  # Cross-species overview (human, dog, mouse)

# Centralized ProteinGroup resolution (aliases, hyphen variants, versioned Ensembl IDs, multi-species)
antigens.resolve("LAGE-1")                  # -> [ProteinGroup(name='CTAG2', category='CTA', ...)]
antigens.resolve("MAGE-A4")                 # -> [ProteinGroup(name='MAGEA4', category='CTA', ...)]
antigens.resolve("ENSG00000184033.10")      # -> [ProteinGroup(name='NY-ESO-1', category='CTA', ...)]
antigens.resolve("P1A", species="mouse")    # -> [ProteinGroup(name='Trap1a', ...)]
antigens.resolve_many(["LAGE-1", "Survivin", "KK-LC-1"])

female_safe_ctas = antigens.table("CTA", sex="female", ectopic_only=True)
male_safe_ctas = antigens.table("CTA", sex="male")
dog_ctas = antigens.table("CTA", species="dog", replicated_only=True)
antigens.explain("PRAME", sex="female")     # Surfaces query, matched_via, ambiguous, other_matching_entity_ids
antigens.funnel(species="human", sex="female")
unique_9mers = antigens.subtract("MAGE-A4", sex="female", max_mismatches=1, lengths=[9])

# Parameterizable custom safety, tissue-set, and specificity criteria across human, dog, or mouse
criteria = antigens.AntigenCriteria(
    enrichment_fold=20.0,                                      # stricter 20x fold over H0 = max(N, D, floor)
    min_tumor_samples=2,                                       # require >=2 qualifying tumor samples
    min_tumor_patients=2,                                      # require >=2 independent tumor patients
    normal_max_tpm=1.0,                                        # optional global bulk somatic normal TPM ceiling
    reproductive_tissues={"testis", "ovary", "embryo", "placenta"},  # germline/embryo/placenta only
    protected_tissues={"fetal_tooth"},                         # extra strictly guarded tissues
    tissue_max_tpm={"adrenal gland": 5.0},                     # per-tissue bulk TPM limits
    allow_developmental_umi_cpm=False,
)
strict_res = antigens.evaluate("human", criteria=criteria)
strict_res.spec.policy_id                                      # distinct non-released policy ID (+custom.<hash>)
strict_res.select("CTA", sex="female")

# Or pass criteria= directly into table(), funnel(), and sequences()
strict_ctas = antigens.table("CTA", sex="female", criteria=criteria)
strict_funnel = antigens.funnel("human", sex="female", criteria=criteria)
strict_seqs = antigens.sequences("CTA", sex="female", criteria=criteria)

# Structured multi-scenario sensitivity sweeps (used directly for paper figures)
fold_sweep = antigens.sweep("human", enrichment_fold=[2, 3, 5, 10, 20, 50])
policy_sweep = antigens.sweep(
    "human",
    scenarios={
        "Released (10x)": {},
        "Core germline/embryo/placenta": {
            "reproductive_tissues": {"testis", "ovary", "embryo", "placenta"}
        },
        "Protect fetal tooth": {"protected_tissues": {"fetal_tooth"}},
        "Normal <= 1 TPM": {"normal_max_tpm": 1.0},
    },
)
```

For lower-level catalog inspection, explicit `HostContext` organ-loss protection (`HostContext.for_host(sex=...)`), clinical `TCR-T` gold-standard calibration (`oncoref.tcr_trials`), the 66-protein `CA only` functional review (`oncoref.ca_only_review`), the 2,540-gene CTA nomination ledger (`oncoref.cta_nomination_ledger`), and provenance ledgers:

```python
from oncoref import (
    antigen_sets,
    assay_boundary_adjudications,
    ca_only_review,
    canine,
    clinical_organ_clearance,
    cta_nomination_ledger,
    dog,
    host_context,
    human,
    mouse,
    normal_library_qc,
    rare_cell_compartment_qc,
    repeat_family_equivalence,
    target_selection,
    tcr_trials,
)

contract = target_selection.definition()
counts = target_selection.metadata()["summary"]
catalog = target_selection.results()
changes = target_selection.results(changed_only=True)
cancer_only_current = target_selection.results(category="Cancer Antigen only")
ctag2 = target_selection.results("CTAG2")  # Exact protein label or member Ensembl ID.

# Explicit HostContext builder (shared by antigens.table and CLI --sex)
female_host = host_context.for_host(sex="female", absent=("ovary", "uterus"), species="human")
dog_compartments = host_context.compartments("dog")

# Disjoint 4-way physiological sex-restriction partition (229 CTA-M, 12 CTA-F, 40 CTA-MF, 54 CTA-P) & canine/murine catalogs
cta_female_safe = antigen_sets.select("CTA-M").proteins()
ra_female_only = antigen_sets.select("RA-F").proteins()
pregnancy_only_ctas = antigen_sets.select("CTA-P").proteins()
dog_ctas = dog.target_selection(category="CTA")
mouse_ctas = mouse.target_selection(category="CTA")

# Clinical TCR-T / ImmTAC gold-standard calibration (17 regimens), 66-protein CA-only functional review & 2,540-gene nomination ledger
tcr_benchmark = tcr_trials.gold_standard()
ca_only_lit = ca_only_review.ca_only_functional_review()
nom_summary = cta_nomination_ledger.nomination_completeness_summary()
nom_ledger = cta_nomination_ledger.nomination_ledger(current_category="CTA")

# Underlying assay-boundary, clinical-clearance & repeat-family ledgers
bleed_deltas = normal_library_qc.multiplex_bleed_gene_deltas(only_applied=True)
nuclear_qc = rare_cell_compartment_qc.nuclear_spillover_adjudications()
clearances = clinical_organ_clearance.clearances_table()
repeat_fams = repeat_family_equivalence.closed_homolog_families()
near_self = assay_boundary_adjudications.candidate_near_self_1mm()
```

`antigens.table()`, `target_selection.results()`, `antigen_sets.proteins()`, and `sequence_bundle.target_selection_dispositions()` return pre-baked Cancer Antigen and Reproductive Antigen memberships, their intersection (`CTA`), mutually exclusive 4-way sex-restriction codes (`CTA-M`, `CTA-F`, `CTA-MF`, `CTA-P` and `RA-{M,F,MF,P}-only`), `tumor_activation_mode` (`"ectopic"`, `"ectopic_and_lineage_retained"`, `"lineage_retained"`), `tumor_support` (`"replicated"` vs. `"single_sample"`), structured isoform/epitope clinical clearances (`clinical_clearance_*`), closed homolog family sibling IDs (`closed_homolog_family_id`, `co_silenced_coding_sibling_ids`), and 1-mismatch Hamming near-self & tryptic-MS paralog metrics (`exact_unique_9mers`, `safe_2mm_9mers`, `unsafe_near_self_1mm_pct`, `unsafe_shared_tryptic_peptides`). Reproducible single-rule ablations against the frozen `2026-11-20.2` baseline remain available via `human.evaluate_integrated_catalog(...)` (`oncoref.human_screening_inputs`). `cta_literature.attestations()` preserves paper links and claim scope independently of category.

Paper occurrences include `publication_claims` (exact source-table records) and
`nomination_gene_ids` (the supported member loci). Background-only rows retain their
paper links with `published_nomination=False`; the paper's overall topic does not
promote every listed gene to a target nomination. `results()` includes deterministic `representative_transcripts` (across `human`, `dog`, and `mouse`), sequence hashes, tumor maximum, normal comparison maximum and its source contexts, patient support, reproductive measurements and paper references. Missing measurements stay missing.

### Representative transcripts, literature registry, and curated findings

Use `cta_representatives` when selecting pinned Ensembl 115 representative transcripts for historical CTA compatibility sets (for active catalogs across all three species, read `representative_transcripts` on `target_selection.results()` or `antigen_sets.sequences()`):

```python
from oncoref import cta_representatives

cta_representatives.records("BOLL", annotation_release=115)
cta_representatives.records("ENSG00000152430")  # Same exact locus.
cta_representatives.records()  # All approved CTA member transcripts.
```

Each row gives the exact versioned transcript and protein accession, sequence
length and SHA-256, selection basis, reference identity, assembly and Ensembl
release. It reads packaged tables without downloading the sequence bundle.
A requested release other than the pinned release raises an error. Unknown
genes and genes outside CTA return an empty table. Use `transcript_selection.records()`
to inspect held or excluded genes. The legacy `cta_df().Canonical_Transcript_ID`
column is not the current representative-selection contract.

The [individual literature review and source registry](audits/cta-literature-20261107/report.html)
records 96 follow-up assessments and distinct roles for core and supplementary
papers. These are evidence annotations alongside the frozen 1.31.0 selection;
normal-expression and identity findings still require classification adjudication.

```python
from oncoref import cta_literature

cta_literature.reviews("SRY")
cta_literature.sources(collection="core")
cta_literature.sources(collection="supplementary", role="normal_tissue")
cta_literature.cta_coverage()  # Frozen 602-protein catalog from 1.31.0.
cta_literature.current_coverage()  # Current CTAs; exact member-locus scope retained.
cta_literature.followup_findings()  # Dated corrections and review recommendations.
cta_literature.memberships()  # Exact source occurrences, including unresolved links.
cta_literature.attestations()  # All occurrences joined to citations and original claim scope.
cta_literature.current_attestations("SSU72L1")  # Exact loci joined to today's protein groups.
cta_literature.publication_registry()  # Central current paper records and reviewed gene claims.
cta_literature.papers("DPRX")  # One row per paper, with gene lists and per-gene claims.
cta_literature.paper_gene_claims("DPRX", use="reproductive_support")
cta_literature.gap_assessments()  # The historical 33 gaps, before current remapping.
cta_literature.concerns("SRY")  # Evidence type, next action and citations.
cta_literature.localization("ZP4")  # Gene-mapped locations, evidence and model scope.
cta_literature.surface_domains("ZP4")  # External intervals, sizes, evidence and sequence match.
cta_literature.surface_cancer_rna("CT83", cohort="TCGA")  # Positive/measured tumors at native pTPM cutoffs.
cta_literature.surface_cancer_ihc("BTN1A1")  # Separate scored-patient staining counts.
```

The core preserves mapped paper coverage. Supplementary papers retain additional
assays, normal-expression findings, identity questions and upstream gene-set
provenance. Core placement does not determine which findings apply to selection.

The [historical reconciliation](audits/cta-current-review-20261108/index.md) reported
487 nomination-covered proteins, 90 with other qualifying papers, and 30 gaps
among its 607 CTAs. `current_coverage()` now reads the current target catalog and distinguishes `all_members`,
`some_members` and `no_paper`; `per_gene_sources` retains the underlying locus
assignments. Five shared proteins have coverage for only some member loci.
Paper coverage includes normal-function studies and counterevidence. It is
separate from CTA nomination and does not change released classifications.

`current_attestations()` also retains follow-up records without historical group
IDs, joining by exact member genes. Original identities remain in
`recorded_entity_id`, `recorded_gene_ids` and `membership_record`. A paper about
one locus never becomes a nomination for a different locus merely because an
older release grouped them. `antigens explain` reports all curated sources
(`paper_source_count`) separately from reproductive and counted tumor-support
papers. See the [IHC and literature review](audits/antigen-evidence-review-20261117/index.md).

Current reviews are curated once in `oncoref/data/cta-literature-followup.json`
(schema 2), grouped by paper and exact Ensembl gene IDs. Each claim records the
native gene name and context, assay, source location, reported association or
function, limitations and allowed uses. `followup_findings()` is a compatibility
view derived from that ledger. Frozen nomination tables are preserved as source
inputs; their imported claims remain distinguishable from `reviewed_gene_claim`.
Both the catalog builder and paper filter consume the resolved gene-specific
uses. For example, FOXL3/SSU72L6 have Testis RNA support in Gong's comparison
table; that paper's placental title supplies no placental claim for those genes.

`reproductive_support`, `tumor_support`, `oncofetal_support` and `cta_nomination`
have separate counts. `translation_support`, `functional_context`,
`normal_tissue_review` and identity/assay context are retained without automatic
antigen admission. These are literature uses, not native-TPM observations,
independent cohorts or clinical safety judgments. Add `--papers` to
`oncoref antigens explain GENE` for the same structured per-paper claims.

The [named-candidate evidence audit](audits/cta-candidate-evidence-20261108/index.md)
adds human IHC, MS and RNA reviews and sample-level tumor prevalence. Read the
accepted findings queued for the next selection build explicitly:

```python
from oncoref import gene_knowledge

released = gene_knowledge.findings("PRAMEF18")
with_updates = gene_knowledge.findings("PRAMEF18", include_updates=True)
```

The next selection replay includes these updates by default. The released
classification and sequence APIs retain the published snapshot until a complete
release rebuild. Ambiguous normal findings produce review holds, not Unsafe calls.
For the complete 2,540-gene mapped CTA nomination adjudication ledger, `140`
unmapped historical nominations (`BAGE`, `GAGE2B`), and symbol/paralog collision
guards (`MRP8`, `CRES`/`CST8`, `TRIM49`), see
[CTA nomination completeness and adjudication tracking](cta-literature-completeness.md)
and the [459-gene primary-paper adjudication audit](audits/cta-nomination-adjudications-20261129/index.md).

### Historical & compatibility CTA snapshots (`1.0`–`1.36.0`)

> **Frozen compatibility snapshots:** The modules below (`cta_selection`, `cancer_only`, `cta_quantitative`, `cta_membership`, `cta_research_policy`, `target_sets`, `cta_screen`, `cta_continuous_screen`, and `oncoref.cta`) preserve exact historical outputs for published audit reproducibility. New code should use `oncoref.antigens`, `oncoref.target_selection`, `oncoref.ca_only_review`, and the [OncoRef Preprint](preprint/index.md#24-protein-location-and-peptide-similarity-narrow-the-candidate-list).

The `1.31.0` localization table covers the frozen 602-protein snapshot. Its facets distinguish secretion,
extracellular detection, cell-surface / integral plasma-membrane annotations, and
intracellular compartments. Shared-entry and partial-member annotations remain
separate. UniProt evidence codes, isoform notes, source version and primary-paper
additions are preserved. These annotations do not establish localization of the
selected sequence or accessibility of a tumor epitope.

The [37-protein membrane table](audits/cta-literature-20261107/report.html#surface)
adds UniProt 2026_04 feature coordinates on the `1.31.0` snapshot (for the current `549`-candidate / `24`-surface-`CA` topology map under `2026-12-08.2`, see `docs/preprint/tables/candidate-surface-topology.csv`). It reports total external residues and
the longest continuous external segment, with GPI processing and selected-sequence
matches recorded separately. Unknown boundaries remain missing. The HPA 25.1 RNA
tables retain measured-sample denominators, native pTPM cutoffs and separate TCGA
and validation cohorts. IHC counts cover 14 proteins; missing IHC is not negative
staining. All measurements are gene-level and do not establish selected-proteoform
expression or epitope accessibility. Full source versions and hashes are in
`cta_literature.registry()["surface_sources"]`.

The historical `1.35.0` zero-reproductive-RNA audit (`oncoref.cancer_only`, superseded on the current catalog by `oncoref.ca_only_review.ca_only_functional_review()`) reviews 47 proteins from the `1.35.0` snapshot with cancer RNA and zero adult reproductive
bulk RNA:

```python
from oncoref import cancer_only

reviews = cancer_only.records()
one = cancer_only.records("OR5D18")
selection = cancer_only.audit()["definition"]
```

That `1.35.0` zero-RNA subset had three Unsafe proteins,
36 Other:Review and eight Other:Expression under accepted pending curation; see the [historical zero-RNA report](audits/cancer-only-20261109/report.html). (For the current `10 × H₀` catalog's **66-protein `CA only` functional & micro-niche review**—initially resolving `7 → Unsafe`, `6 → Other:Review`, and `53` `CA only`, with `13` subsequently promoted to `CTA` by expanded developmental/spermatogenic/placental atlases leaving `40` `CA only`—use `oncoref.ca_only_review.ca_only_functional_review()` and [66-protein `CA only` review](audits/ca-only-functional-review-20261127/index.md).)

The `1.36.0` compatibility decision view (`oncoref.cta_selection`) uses three categories and three Other reasons:

```python
from oncoref import cta_selection, cta_decision_flow

all_proteins = cta_selection.decisions()
review = cta_selection.decisions(category="Other", subtype="Review")
contract = cta_decision_flow.definition()
```

`decisions()` returns CTA, Unsafe or Other:Review / Other:Expression / Other:Sequence.
It preserves member genes, detailed evidence and the original `source_classification`.
The raw `results()` accessor keeps the subtype labels of the published release.
Both use released evidence; accepted pending curations are applied by the next
selection build. [The full-inventory curation replay](audits/cta-candidate-evidence-20261108/index.md)
contains 600 CTA after seven normal-evidence holds; it is not yet a release.

The `1.36.0` compatibility snapshot is also available through the species-scoped API:

```python
from oncoref import human, canine, mouse
human.cta_selection(category="CTA")
canine.cta_selection()
mouse.cta_selection_coverage()
human.cta_sources(category="normal_protein")
```

That human `1.36.0` compatibility snapshot (`human.cta_selection()`, now deprecated and scheduled for removal in `oncoref 2.0.0`) selects **607 proteins / 655 loci**, distinct from the active multi-species catalogs (`human.target_selection()` with **335 CTAs, 40 CA only, and 174 RA only**, `canine.target_selection()` evaluated genome-wide across **20,082 Ensembl 98 CanFam3.1 protein groups** with **102 CTAs, 99 CA only, and 371 RA only**, and `mouse.target_selection()` evaluated genome-wide across **21,433 Ensembl 115 GRCm39 protein groups** with **194 CTAs, 91 CA only, and 989 RA only**; see [Technical Report Appendices H–J](antigen-technical-report.md#appendix-h-canine-9615-parameterization-spontaneous-cohorts-cell-lines-and-nomination-ledger)). The
[selection guide](cta-selection.md) documents common fields, native units,
source categories, identity gaps and the independent sequence-background policy.
The [four assessments](cta-evidence-axes.md) separate normal safety, one qualifying
cancer sample, adult restriction and reproductive/developmental association.
Only safety can establish Unsafe; missing evidence remains unknown. The audit
records each assessment, including passes, through
`oncoref.cta_selection.audit().explain("PRAME")`.
The APIs below preserve their explicitly dated historical snapshots.


The historical [uniform quantitative proposal](audits/cta-quantitative-20261026/index.md)
selects 447 genes without publication or gene-specific admission routes:

```python
from oncoref import cta_quantitative

cta_quantitative.gene_ids()
cta_quantitative.results(selected_only=True)
```

`classify(facts, thresholds=Thresholds(...))` accepts explicit quantitative facts;
control labels, literature and prior expression categories do not govern admission.
The frozen table keeps those risk categories and uncertainty as annotations.
The historical 1,416-gene `cta_membership` catalogue below is a separate view;
its reviewed/publication routes do not enter this quantitative proposal.


A cancer-testis antigen (CTA) is associated with reproductive tissues and can
be reactivated in tumors. OncoRef exposes a measured expression-restriction
policy and an evidence-weighted research selection. Neither gene-level call
establishes presentation by the major histocompatibility complex (MHC) or
validates every peptide or therapy product.

Use `oncoref.cta_membership.gene_ids()` for the historical **1,416-gene biological
CTA/oncofetal set**; see [membership rules](audits/cta-membership-20261026/index.md).
`oncoref.cta_research_policy.gene_ids()` preserves the earlier **215-gene research
selection**, including PRAME, MAGE-A4 and NY-ESO-1 (CTAG1A/B).
`results()` retains `Expression category`, `Expression forbidden`, selection
basis, clinical sources and qualification limits. The common clinical route
reconsiders limited or unresolved protein findings while preserving measured
RNA gates and product-specific caveats. See the
[selection report and complete list](audits/cta-research-20261026/index.md).

`oncoref.normal_expression_breadth.burden(profiles, panel)` provides source-specific
normal-expression burdens and explicit missing-coverage bounds;
`anatomical_panel()` supplies the fixed bulk-organ weights. It is descriptive
and does not change eligibility. See [profiles, donor summaries and weighting
sensitivity](audits/normal-breadth-20261026/index.md).

Use `oncoref.target_sets` for the historical v1.20 disjoint **CTA**, **Unsafe** and
**Neither** groups. `gene_ids("CTA")`, `gene_ids("Unsafe")` and
`gene_ids("Neither")` return separate sets; only Unsafe is the forbidden
background. `results()` includes the 5 nTPM admission rule, IHC coverage and
Neither subgroups, including Low and Variable. See the [report and protein
exports](audits/cta-policy-20261025/index.md) and [API](target-sets.md).
The research selection does not remove genes from this forbidden background.

The earlier v1.15 ordered research screen remains available through `oncoref.cta_screen`:
`results()`, `retained_gene_ids()` and `variable_gene_ids()` (plus corresponding
`*_gene_names()` accessors for known symbols). **Variable is
excluded from selection**, with reviewed zero/failing vital-tissue RNA donors
and negative local IHC recorded for reconsideration. Donors use the same
IHC-dependent RNA limits as the main screen. See the [rules and API](cta-screen.md)
and its [dated report](audits/cta-screen-20261023/index.md). Only CTAG2 currently
has imported individual-donor RNA; other genes' donor variation is unassessed.

The opt-in `oncoref.cta_continuous_screen` module adds continuous expression
margins and a separate Included/Excluded/Review assessment of caller-supplied
joint posterior evidence. See the [API and modeling contract](cta-continuous-screen.md)
and [pilot audit](audits/cta-continuous-20261022/index.md). The pilot has no fitted
donor model and does not change the frozen CTA or sequence panels.

CTA identity and tumor coverage answer different questions. The HPA-derived CTA
definition determines which genes are in the reference set. Tumor expression
then asks how often those CTAs are active in a cohort. An absolute threshold such
as 50 clean TPM compares expression magnitudes. A within-sample p90 or p95
threshold instead ranks the complete biological transcriptome inside each tumor:
p90 means the CTA is in that tumor's top 10% of expression values, and p95 means
the top 5%. Rank thresholds are appropriate when source scales are not directly
comparable.

Patient coverage requires the joint per-sample matrix. It is the fraction of
patients with at least one positive CTA, counting a patient once even when
several CTAs are positive. It cannot be recovered by adding per-gene prevalence
or taking the largest prevalence value. `cta_within_sample_percentile_coverage()`
retains this co-occurrence and returns a deterministic greedy antigen order for
p90/p95; `cta_within_sample_percentile_addressable_fraction_by_cohort()` returns
the final true patient union. Both use biological clean TPM and collapse
identical-protein CTA loci before ranking by default. They use QC-passing samples
by default; pass `sample_qc="all"` only for an explicit forensic view.

### Restriction synthesis

`synthesize_restriction()` prefers the HPA protein restriction when protein data
exist and otherwise uses the RNA restriction. Confidence increases when the
modalities agree. The broad RNA call `REPRODUCTIVE` supports `TESTIS`,
`PLACENTAL`, or `REPRODUCTIVE` protein calls; it never supports a `SOMATIC`
protein call.

- `oncoref.cta` — CTA definition, HPA restriction tiers, axes, aliases, and gene
  ID/name sets. Strict helpers such as `cta_gene_names()` and
  `cta_filtered_gene_names()` preserve the HPA reproductive-restriction default;
  `cta_gene_names(include_warnings=True)` widens that default to the opt-in
  warning tier described below. `cta_clinical_target_evidence()` exposes a
  separate clinical/canonical tier for source-anchored CTA targets that may be
  strict-pass, HPA-excluded, or candidate-only. `cta_specificity_audit()`
  exposes machine-readable specificity demotion and candidate-only decisions for
  genes whose normal-tissue evidence makes strict-default inclusion unsafe or
  unresolved.
- `oncoref.cta_coverage` — CTA patient coverage over per-sample expression
  matrices.
- `oncoref.cta_peptides` — CTA-specific 9-mer counts and load.
- `oncoref.cta_review` — comparable HPA normal-tissue evidence for every CTA,
  watchlist, and clinical-reference candidate, and the curated supplemental
  observations recorded against it.

`cta_specific_9mer_count_map()` returns a map from a join key to
`n_specific_9mers`; those counts are used as weights when computing
`cta_specific_9mer_load()`.

Broader therapy-target curation, mass-spectrometry evidence, and downstream
prioritization rules can live in consumer packages while they remain
package-specific.

```python
from oncoref import cta, cta_coverage, cta_peptides

cta.cta_gene_names()
cta.cta_clinical_target_evidence()
cta.cta_specificity_audit()
cta_coverage.cta_addressable_fraction("LUAD")
coverage = cta_coverage.cta_within_sample_percentile_coverage(
    ["LUAD", "SKCM"], percentiles=(0.90, 0.95)
)
cta_coverage.cta_within_sample_percentile_addressable_fraction_by_cohort(
    ["LUAD", "SKCM"], percentile=0.95, coverage=coverage
)
cta_peptides.cta_specific_9mer_count_map(by="proteoform_key")
```

When `cohorts` is omitted, the percentile-coverage APIs inspect only cached
per-sample matrices and do not download data. Use
`locally_available_percentile_cohorts()` and
`locally_available_within_sample_cohorts()` to plan local work across both
package/artifact data and a partial bundle cache. Set `include_recomputable=False`
when only already-built shards should count.

### Extended reproductive CTAs

The existing `cta_gene_names()`, `cta_gene_ids()` and `cta_df()` use the core
RNA numerator: testis, ovary and placenta. A separately named panel uses those
tissues plus breast, cervix, endometrium, epididymis, fallopian tube, prostate,
seminal vesicle and vagina:

```python
from oncoref import cta

core = cta.cta_gene_names()              # 624, unchanged core default
extended = cta.cta_extended_gene_names() # 695; includes the core default
cta.cta_extended_gene_ids()
cta.cta_extended_df()                   # complete candidate evidence + decisions
```

Both panels use the same candidate identities, family exclusions, protein rules,
adaptive RNA thresholds, expression policy and shared specificity reviews.
The bundled `cancer-testis-antigens-extended` snapshot makes the extended panel
available offline. `rna_reproductive_tissue_scope` identifies each snapshot's
numerator. `cta-specificity-audit.tissue_scope` is `all`, `core` or `extended`;
PAGE4's core-fraction exclusion applies only to core, while MAGEA11's independent
review excludes it from both. PATE1/PATE4/LIPI remain candidates pending
complete-paper provenance; TRIM64 remains candidate-only. The extended panel is a broader anatomical
restriction definition, not an assertion of equivalent immune privilege or safety.

The [normal tissue scopes](normal-tissue-scopes.md) document the shared human,
dog and mouse taxonomy, glandular versus whole-mammary evidence, developmental
contexts, conditional disposable normal compartments, source mappings and citations.
The [source and filtering report](audits/cta-tissue-scopes-20261019/index.md)
compares reproductive with reproductive + disposable under the adaptive policy
and a separate strict sensitivity screen, with gene-level decisions and coverage.
The [expanded permitted-tissue screen](audits/cta-permitted-tissues-20261019/index.md)
uses the larger `reproductive_or_permitted_normal` union, vital RNA ≤1 nTPM,
protected RNA ≤5 nTPM, and exclusion for any positive IHC outside that union.
`normal_tissues.normal_tissue_screening_policy()` returns the exact versioned
parameters; `normal_tissues.normal_tissue_screening_tier(annotation)` assigns
the anatomical tier. Numerical application is limited to human HPA v23.
This separately named screen reports all candidate decisions; the existing
`cta_gene_ids()` / `cta_extended_gene_ids()` APIs select their documented panels.

The [IHC-adaptive absolute screen](audits/cta-ihc-adaptive-20261020/index.md)
uses `normal_tissues.normal_tissue_screening_policy("ihc_adaptive_cta")`.
Its vital/protected ceilings are 1/5 nTPM with missing or uncertain evidence,
2/5 with Approved negative IHC, 3/7.5 with Supported negative IHC, and 5/10
with Enhanced negative IHC. All routine IHC contexts for that same anatomical
tissue must be valid and negative; the weakest local reliability wins.
Positive IHC outside the permitted set remains an independent exclusion.

`cta_normal_screen.adaptive_normal_rna_limits(observations, *,
routine_ihc_contexts, reviewed_unreliable=False, species="human")` returns an
audit row for each input RNA row, retaining its index. Supply a single gene's
HPA v23 observation table with `Ensembl_Gene_ID`, `modality`, `source_name`,
`source_version`, `tissue`, `cell_type`, `rna_ntpm`, `ihc_level`,
`ihc_reliability`, and boolean `valid_measurement`. The independently defined
routine inventory contains `(source tissue, source cell type)` pairs.
The result includes `rna_ceiling_ntpm`, `baseline_ceiling_ntpm`,
`ihc_evidence_status`, `ihc_reliability_used`, missing-context details and
supporting observations. Permitted/unresolved anatomy has no numerical ceiling.
The helper computes ceilings only; the report separately applies positive-IHC,
coverage, unresolved-anatomy and curation gates. These project parameters
apply only to human HPA v23 and do not establish clinical safety.

`cta_specificity_audit(tissue_scope="extended")` joins extended reviews to
extended RNA evidence; its default remains core.

`cta_clinical_target_evidence()` continues to describe core evidence. Its
`exclusion_reasons`, `rna_deflated_reproductive_frac` and
`rna_restriction_threshold` identify the failed gate. The legacy
`exclusion_driver_*` columns contain the somatic maximum as context; it need not
be the signal causing exclusion. `cta_candidate_references()` omits already
assessed genes; `include_in_table=True` retains historical watchlist citations.

See [published nominations](cta-publication-sources.md) and the
[core/extended curation audit](audits/cta-panel-curation.md). The
[RNA expression units guide](cta-expression-units.md) explains HPA nTPM,
restriction fractions and missing-data behavior.

### Warning tier

The strict default is unchanged. `cta_gene_names()` and `cta_gene_ids()` still
return only the canonical expressed default set. The keyword-only
`include_warnings=True` widens that call to an opt-in warning tier that is
disjoint from the strict default, so nothing already in the default set moves
and the tier can be examined on its own with `cta_warning_gene_names()` or
`cta_warning_gene_ids()`. `cta_warning_references()` returns the curated
`cta-warning-reviews` table, one row per warning-tier gene with its
`warning_code`, `source_version`, `source_anchor`, `rationale`, and
`unresolved_evidence`.

Membership in the tier is an explicit, source-anchored curation decision. It is
not an automatic rescue from an RNA cutoff or from a negative
immunohistochemistry (IHC) result, and it is not a safety clearance. The
recorded evidence is unresolved, which is why the gene sits in a warning tier
rather than in the default set.

CTAG2 is the motivating case. It is a clinically pursued NY-ESO-family target
that the strict default excludes over a low-level HPA v23 heart RNA signal of
5.1 nTPM. Dropping it silently hides a real candidate, while rescuing it
automatically would let a negative cardiomyocyte IHC result stand in for absence
of peptide presentation. The warning tier keeps the candidate discoverable to
callers that ask for it and keeps its unresolved evidence attached to it.

The [CTAG2 heart evidence review](audits/ctag2-heart-evidence.md) separates
negative cardiomyocyte IHC from unresolved peptide presentation and documents
cardiac adverse events in the lete-cel program. Its primary-source findings are
available in `cta_reviewed_evidence()` and the summary's `clinical_review`
fields. Afami-cel/TECELRA targets MAGE-A4 and is not CTAG2 safety evidence.

```python
from oncoref import cta

cta.cta_gene_names()                        # strict default, unchanged
cta.cta_gene_names(include_warnings=True)   # default plus the warning tier
cta.cta_warning_gene_names()                # the tier alone
cta.cta_warning_references()[["Symbol", "warning_code", "unresolved_evidence"]]
```

### Normal-tissue evidence review

`oncoref.cta_review` asks a different question from CTA identity: what
normal-tissue evidence exists for a candidate, on one comparable basis, and
where that evidence is missing.

`cta_evidence_summary()` returns one comparable row per CTA, watchlist, or
clinical-reference candidate on the pinned HPA v23 baseline. Every row carries
bulk RNA, all-tissue somatic IHC, the five safety-tissue groups (`brain`,
`heart`, `lung`, `liver`, `pancreas`), and cardiomyocyte RNA and IHC, plus
`discovery_tier` (`strict`, `warning`, `low_expression`, `candidate`, or
`excluded`), `atlas_warning_codes`, `atlas_evidence_gaps`,
`atlas_coverage_limits`, a `*_review_status` per reviewed modality, and a
human-readable `evidence_summary`. The
`cta-warning-reviews` fields are merged in under a `warning_` prefix, so a
warning-tier row carries its curated rationale alongside its measurements.
Candidates are summarized, not re-tiered: no negative assay result in the
summary promotes a gene into a broader set.

`cta_normal_tissue_evidence()` returns the long-form per-tissue and
per-cell-type measurements behind that summary, including tissues outside the
five safety groups. Its `measurement_status` keeps the two assay vocabularies
apart — `reported_zero` and `positive_estimate` are RNA estimates, while
`not_detected` and `detected` are IHC annotations — and `unit` states `nTPM` or
`IHC category` per row. Single-cell cell types are aggregated across organs, so
their `tissue` is left blank rather than assigning, for example, every
fibroblast measurement to the heart.

`cta_reviewed_evidence()` returns the curated `cta-reviewed-evidence` table of
source-anchored supplemental per-modality observations, each with its assay,
scope, source version, finding, and limitations. That table is not
comprehensive: absence of a row means the modality was not reviewed for that
gene, not that nothing was found.

The two kinds of incompleteness are reported separately, because one is about
the gene and the other about the release. `atlas_evidence_gaps` carries what is
missing for that gene: a scope with no measurement is `unavailable`, and one
measured in fewer tissues than the source routinely surveys for it is
`incomplete` rather than summarized as though the whole scope had been covered.
An IHC detection remains `detected` even when other tissues are missing; the
same scope also carries an `incomplete` token in `atlas_evidence_gaps`.
The denominator counts only labels the release runs for most genes — HPA mixes
its standard panel with special-study labels measured for a handful of genes,
and counting those would put the threshold out of reach, so no gene could earn
a clean non-detection and a detection would become the only way out of
`incomplete`. `atlas_coverage_limits`
carries the release's own fixed limitation, which is identical for every gene.
HPA v23 maps 8 of the 14 requested brain regions for immunohistochemistry and
10 for RNA, and the two modalities miss different regions: neither surveys
thalamus, medulla oblongata, pons or white matter, while immunohistochemistry
additionally lacks amygdala and spinal cord. Mapping is the more favourable of
two figures and not the one a status rests on: of the 8 mapped regions only 4
are routinely surveyed, because midbrain's two nuclei, choroid plexus,
hypothalamus and retina are all mapped but stained for under 1% of genes. A
`brain_ihc_status` of `not_detected` therefore rests on caudate, cerebellum,
cerebral cortex and hippocampus.
`cta_atlas_coverage()` reports both counts per group, as
`group_mapped_regions` and `group_surveyed_regions`, so neither can be read
without the other.

`cta_atlas_coverage()` states that limitation once, with a row per requested
tissue per modality rather than per group, so the coverage levels add up to the
regions asked for and a region represented by a single substructure is not
tallied as covered. Keeping it out of the per-gene field is deliberate: repeated
into every row it would leave `atlas_evidence_gaps` never empty and unable to
distinguish a gene with missing data from one measured everywhere.

Assay vocabularies stay separate throughout. A zero RNA estimate is not a
negative IHC result, an absent measurement is never read as a zero, and no atlas
measurement establishes peptide presentation or clinical safety. The HPA version
is pinned rather than defaulted so a later release cannot silently relabel an
old measurement or move the baseline of a reviewed exception. The first call
downloads the three pinned HPA sources if they are not already cached.

```python
from oncoref import cta_review

summary = cta_review.cta_evidence_summary()
summary["discovery_tier"].value_counts()

# The curated warning fields travel with the measurements they qualify.
ctag2 = summary.loc[summary["Symbol"] == "CTAG2"]
ctag2[["discovery_tier", "heart_rna_max_ntpm", "cardiomyocyte_ihc_status"]]
ctag2[["atlas_warning_codes", "atlas_evidence_gaps", "warning_code"]]
ctag2["evidence_summary"].item()

# not_reviewed is a stated absence of review, not a negative result.
summary["peptide_presentation_review_status"].value_counts()

cta_review.cta_normal_tissue_evidence().query("modality == 'ihc'")
reviewed = cta_review.cta_reviewed_evidence()
reviewed[["Symbol", "modality", "assay", "finding", "limitations"]]
```

## Generic Antigen Panels

- `oncoref.antigen_coverage` — coverage helpers for caller-supplied gene lists.

Use this when the panel is not necessarily CTA. The function names require
`gene_ids=` so a caller cannot accidentally rely on the CTA default. This module
computes coverage for a supplied list; it does not make oncoref the owner of
downstream panel curation.

```python
from oncoref import antigen_coverage

antigen_coverage.addressable_antigen_fraction("LUAD", gene_ids={"ENSG00000141510"})
antigen_coverage.greedy_antigen_coverage("LUAD", gene_ids={"ENSG00000141510"})
```

## Expression And Normalization

Expression readers are the stable downstream surface. Builder, registry, and
engine modules produce and audit those artifacts; they are separated below so
read-time choices do not get mixed with source-ingestion details.
Expression values use transcripts per million (TPM) unless a section states a
different unit.

### High expression in normal tissues

`highly_expressed_genes()` selects genes that reach the threshold in at least
one selected tissue. The default of 50 normalized transcripts per million
(nTPM) reproduces [vaxrank's human query](https://github.com/openvax/vaxrank/issues/1412).
It describes bulk RNA abundance. It does not measure antigen presentation or
establish clinical safety. Cancer–testis antigen (CTA) labels have no effect.

```python
from oncoref import highly_expressed_genes, normal_expression_tissues

panel = normal_expression_tissues()  # source tissue to assessment ID, no download
genes = highly_expressed_genes()
gene_ids = frozenset(genes.gene_id)
genes.set_index("gene_name").loc["NAXD", "tissue_expression"]
# (('liver', 87.7), ('adrenal gland', 61.2))

vascular = highly_expressed_genes(additional_tissues=["blood vessel"])
heart = highly_expressed_genes(tissue_groups=["heart"], threshold=100)
mouse = highly_expressed_genes("mouse", threshold=50)
```

| Source | Default vital panel | Statistic | Genes at ≥50 in the source unit |
|---|---|---|---:|
| Human [HPA v25.1](https://www.proteinatlas.org/about/download) | 22 tissues | Consensus nTPM | 7,073 |
| Human [HPA v23](https://v23.proteinatlas.org/about/download) | Same 22 tissues | Consensus nTPM | 7,229 |
| Mouse [Bgee 15.2 GSE41637](https://www.bgee.org/experiment/GSE41637) | 6 tissues | Mean measured library TPM | 5,940 |
| Dog [Bgee 15.2 SRP181218](https://www.bgee.org/experiment/SRP181218) | 7 tissues | Mean measured library TPM | 5,609 |

The Human Protein Atlas (HPA) panel uses the reviewed v23 labels with current
bulk injury tiers. RNA values default to v25.1. Use `source_version="v23"`
to read the earlier measurements. Adding blood vessel to the v25.1 panel
includes 101 more genes (7,174 total). Animal panels use native Ensembl IDs
and the species' anatomical screening tiers. Specify a TPM threshold for each
animal query. The table uses 50 TPM as an example, without assuming equivalent
scales or clinical consequences across species. Unmeasured values stay missing.
Symbols are blank for unresolved animal identifiers.

`tiers` accepts one or more tier names. Human `tissue_groups` replace the
tiers with the measured regions of brain (10 of 14), heart, liver, lung or
pancreas. To select individual labels, pass `tiers=()` and
`additional_tissues`. Apply `excluded_tissues` last. Each row retains qualifying
tissue values, the highest result, units, release, source SHA-256 and tier
registry ID. Ties sort by tissue name. The DataFrame attributes preserve the
panel and provenance even for an empty result.

```bash
oncoref highly-expressed-genes --tissue-group heart --threshold 100 --json
oncoref highly-expressed-genes --species dog --threshold 50 > dog.tsv
```

### Acquisition sources and selected matrices

The expression-source registry describes datasets that can be acquired or built.
The source-matrix registry describes the matrix currently selected for each
cancer code. They are related planning surfaces, not interchangeable provenance:
the selected ACC matrix, for example, currently comes from Treehouse even though
`tcga-acc` is a registered acquisition source.

An acquisition source with a known physical cohort also carries a nonempty
`source_project`. This makes `expression_sources()` self-contained for display
provenance. Its label may be more specific than the cohort registry's shared
project label, so consumers should preserve the source-owned value instead of
replacing it with a cohort-level fallback.

When a GEO dataset publication has been verified, `source_pmid` records it as a
structured `PMID:<digits>` value. Selected cancer-registry rows for that same
physical source must carry the same PMID; biological background citations remain
separate and should not be inferred from citation prose.

Use `oncoref.source_matrices.codes_for_source(source_id)` for the selected code
list. Use `oncoref.source_matrices.resolution_for_source(source_id)` when
provenance matters. Its `resolution_method` is `physical_source` only when the
registered and selected `source_cohort` values match; `declared_cancer_code`
means the source's declared codes route to matrices built from other physical
sources. Each returned `SelectedSourceMatrix` always retains the selected
matrix's real `source_cohort`. A registered source without a published matrix
returns `unavailable` plus a machine-readable `availability_reason`.

`expression_registry.expression_source_candidates()` remains an acquisition
planning table. A row is marked `direct_reference_available` only when it names
the same physical source as the selected matrix; its `reference_code` is then
the exact `cancer_code`. A selected matrix for the same cancer code but a
different cohort does not overwrite that candidate's accession, URL, or
processing plan.

### Reader APIs

- `oncoref.expression` — read-time accessors for per-sample expression,
  percentile vectors, representative samples, within-sample top fractions, and
  pan-cancer reference tables. `sample_expression_qc` reports per-sample
  detected-gene counts, literal-zero fraction, top-gene/top-10 concentration,
  biological-housekeeping detection, source-scale class, and source-type caveats
  so sparse source-matrix artifacts can be audited before using absolute TPM
  floors or housekeeping normalization. `per_sample_expression(...,
  sample_qc="pass" | "pass_or_warn" | "all")` filters sample columns at read time; the raw per-sample accessor
  defaults to `"all"` for forensic access, while live summaries such as
  `cohort_stats` and `pooled_cohort_stats` default to QC-passing samples.
  `source_matrix_sample_qc_manifest`, `expression_artifact_build_metadata`, and
  `expression_artifact_build_summary` read the optional QC/build metadata emitted
  by regenerated expression bundles. Until a regenerated heavy bundle ships those
  files, they return schema-stable empty metadata by default; use
  `on_missing="raise"` when a downstream migration requires the manifests.
  `housekeeping_cancer_expression_coverage(...)` is the reusable #202 audit
  surface for evaluating clean-TPM biological housekeeping candidates across
  cancer cohorts. Pass its result to
  `housekeeping_cancer_expression_coverage_summary(...)` for one row per candidate
  with a source-aware linear-floor status and the worst comparable cohort. Treat
  absolute TPM floors as hard evidence only where
  `recommended_for_absolute_tpm_floor` is true; microarray/proxy or otherwise
  non-linear sources stay visible as warning/rank calibration inputs, not vetoes.

### Diagnosis and molecular evidence

A diagnosis-labelled reference sample is not automatically positive for a common
driver. Oncoref represents three separate facts: the canonical cancer entity, the
entity-level published driver spectrum, and any sample-level molecular observation.
This matters for infantile fibrosarcoma (`SARC_IFS`) and congenital mesoblastic
nephroma (`CMN`): they share an infantile MAPK-rearranged spindle-cell spectrum, but
are distinct diagnoses with different sites and driver distributions. `ETV6-NTRK3`
is common in IFS, not required for the diagnosis and never inferred for a
diagnosis-only Treehouse sample.

- `oncoref.drivers.cancer_driver_spectrum(code)` returns the structured observed
  fusion, intragenic-rearrangement, and unresolved states for an entity.
- `oncoref.drivers.driver_gene_evidence_df()` returns all 739 Bailey et al.
  Table S1 gene/scope rows with source-native scope, canonical Ensembl gene ID,
  publication locator, immutable upstream ref, and source-file checksum.
- `oncoref.drivers.driver_variant_evidence_df()` returns all 579 Bailey et al.
  Table S4 pan-cancer recurrent variants with canonical Ensembl gene/transcript
  IDs and normalized HGVS protein notation. These rows are explicitly
  pan-cancer and are not assigned to an invented cancer entity.
- Both driver-evidence tables validate against the bundled gene reference and
  work without `oncoref[genome]`. Retired source symbols such as `CBWD3` retain
  their original spelling: every recorded alias is checked, and at least one
  must support the row's recorded Ensembl ID (`ZNG1C` / `ENSG00000196873` here).
  `oncoref.drivers.DriverGeneIdentityWarning` reports this fallback and all
  alias candidates on the first load of each table. A known symbol pointing to
  a different ID remains an error, even if an alias matches. Shared symbols
  retain all candidate IDs; a row's recorded ID disambiguates it with a warning.
  Queries match exact-case symbols and aliases first, then use case-insensitive
  matching when it is unambiguous. For example, `emb` is an alias for `XPO1`,
  while `EMB` names a different gene; `Emb` is ambiguous and raises. Recorded
  source aliases are also queryable within their evidence table. Ensembl IDs
  (including versions and mapped historical IDs) and Entrez IDs are accepted.
  Filtering by an ambiguous symbol raises and asks for an explicit Ensembl ID;
  unresolved names return an empty frame without consulting installed genomes.
  `driver_gene_evidence("CBWD3")`, `driver_gene_evidence("ZNG1C")`, and the
  recorded ID return the same source-preserving evidence. These scoped source
  mappings do not extend the global synonym dictionary: NCBI associates
  `CBWD3` with both `ZNG1C` and `ZNG1E`, so the driver row's recorded ID matters.
  The [identifier audit](audits/driver-identifier-mappings.md) covers every
  bundled mapping associated with both driver tables.
- `oncoref.drivers.driver_legacy_migration_audit_df()` gives one
  `migrated` / `rejected` / `awaiting_source` disposition per frozen driver row;
  `driver_legacy_migration_summary()` exposes the counts per legacy table.
- `oncoref.samples.molecular_provenance_for_cancer_code(code)` returns public
  sample/library evidence with donor identity, diagnosis, driver event, assay,
  confirmation status, expression availability, and access level.
- `oncoref.samples.molecular_sample_counts(code)` reports libraries and distinct
  donors separately for each physical source cohort.
- `oncoref.expression.sample_metadata(code, sample_qc="all")` returns one row
  for each actual matrix column, in the same order and with the same QC selection
  as `per_sample_expression`. It includes the physical sample key, patient ID,
  identity status, mapping basis and source references. `oncoref.sample_metadata`
  exposes the same function at the package root.
- `oncoref.samples.sample_identities(rows)` applies that same patient mapping to
  an existing table with `source_cohort` and `sample_id`. Use this when replaying
  pinned matrices. It preserves unknown and conflicting identities explicitly.

```python
from oncoref import expression

matrix = expression.per_sample_expression("LAML", normalize="tpm_raw", sample_qc="pass")
metadata = expression.sample_metadata("LAML", sample_qc="pass")
assert metadata.sample_id.tolist() == expression.sample_columns(matrix)
known = metadata[metadata.patient_identity_status.eq("resolved")]
# One patient may have several libraries or biopsies. Choose and record the
# aggregation appropriate to the analysis; antigen screening uses a maximum.
per_patient = matrix.set_index("Ensembl_Gene_ID")[known.sample_id].T.groupby(
    known.set_index("sample_id").participant_id
).max().T
```

Matrix columns represent samples/libraries, not necessarily independent patients.
Patient mapping uses curated case/donor manifests and documented project IDs;
a GEO `case_id` copied from its sample label is insufficient. Unresolved identity
does not discard expression: a sample can still satisfy a single-tumor rule.
Mappings cover the identifiers documented by each source; cross-study donors
without a shared identifier are not automatically linked.

The eleven historical `legacy-compat` tables remain importable but frozen.
Typed accessors emit one `DeprecationWarning` per dataset per process and name
the reviewed owner/replacement. `oncoref.legacy_dataset_dispositions()` gives
the same policy as data. `catalog.inventory()` includes `current_status`,
`replacement_owner`, `replacement_surface`, `compatibility_policy`, and
`typed_accessor` for every legacy row. Generic `get_data()` remains a
warning-free low-level compatibility escape hatch.

The old driver schemas now have complete replacements rather than pointing at
the much smaller entity spectrum: `driver-gene-evidence` is the source-anchored
replacement for `cancer-driver-genes`, and `driver-variant-evidence` replaces
`cancer-driver-variants`. The frozen files are byte-identical to the immutable
OpenVax export documented as Bailey et al. Tables S1/S4, so every one of their
1,318 rows has a canonical destination. The entity spectrum remains a separate
model for entity-level study distributions.

| Frozen typed accessor | New owner / surface |
|---|---|
| `cancer_driver_genes_df` | oncoref `driver-gene-evidence` |
| `cancer_driver_variants_df` | oncoref `driver-variant-evidence` |
| `cancer_key_genes_df` | split: pirlygenes panels / oncoref therapy evidence |
| `cancer_type_genes_df` | pirlygenes purpose-specific lineage/marker panels |
| `cancer_viral_antigens_df` | pirlygenes oncovirus target-selection panels |
| `narrative_gene_sets_df` | pirlygenes purpose-specific named gene sets |
| `response_signatures_df` | pirlygenes therapy-response signatures |
| `disease_state_rules_df` | trufflepig per-sample disease-state rules |
| `rare_cancer_fusion_rules_df` | trufflepig per-sample rare-fusion rules |
| `fusion_surrogate_expression_df` | trufflepig per-sample fusion-surrogate rules |
| `fusion_expression_effect_rules_df` | trufflepig per-sample fusion-effect rules |

For VSCC, the molecular-provenance table preserves the study's complete
13-tumor HPV audit: three PCR-confirmed HPV16 integrations, two directly detected
coinfections without a human-virus junction, and eight capture-negative tumors.
Only the nine tumors with RIN-qualified RNA libraries have
`expression_available=True`.

Public Treehouse PolyA and RiboD cohorts remain separate even after clean TPM, and
the GSE11482 CMN array cohort remains an explicitly non-comparable TPM proxy.
Applying the common censored-gene composition to that proxy does not turn array
intensities into absolute TPM; use it only for marker patterns and ranks.
Controlled EGA, St. Jude, and CCDI sources expose acquisition state and public
molecular annotations without claiming that their expression is currently loadable.

### Builder APIs

Every published source matrix has one regeneration path owned by oncoref. The
path may use a generic builder or a small source-specific adapter, but it always
ends at the same canonical matrix, mapping-audit, parse-diagnostic, sample-QC,
and summary-row contract. Source-scale caveats remain data: microarray TPM
proxies, GSE125285 BCC/cSCC nCPM proxies, and CTCL/HCL single-cell pseudobulk
nTPM are retained for within-sample rank uses while explicitly marked
unsuitable for absolute comparison with bulk RNA-seq TPM.

- `oncoref.expression_builders` — build-time ingestion and artifact cores used by
  data-bundle generation scripts. `GeoMatrixSource` /
  `build_source_matrices` own the generic supplementary-matrix path from raw
  source file to canonical per-code per-sample TPM parquet, mapping audit, parse
  diagnostics, sample-QC sidecars, and `SourceMatrixBuildResult.summary_rows`.
  Raw-count inputs are canonicalized first and use Ensembl gene lengths from
  the requested pyensembl release in an `oncoref[genome]` build environment;
  `--gene-lengths-kb` remains available as an explicit build-input override.
  `summarize_source_matrix` is the standalone producer for those
  per-gene-per-cohort reference-expression rows: raw TPM stats, clean-TPM
  16/9/75 stats, `n_samples`, `n_detected`, and source provenance in one schema.
  `geo_matrix_source_from_registry` and
  `scripts/build_geo_matrix.py` make `source_type: geo-matrix` entries in the
  packaged source registry directly buildable; `GeoMatrixSource` also preserves
  summary-row provenance (`notes`, `pipeline_stem`, `tumor_origin`,
  `metastasis_site`) so downstream shard writers do not need a parallel source
  registry. `tumor_origin` is validated against
  `TUMOR_ORIGIN_VALUES` (`primary`, `metastasis`, `recurrence`, `cell_line`,
  `pdx`, `normal_tissue`, `mixed`). `GdcSource`,
  `query_gdc_star_count_manifest`, `build_gdc_sample_manifest`,
  `read_gdc_star_counts_tpm`, `build_gdc_source_matrices`, and
  `scripts/build_gdc_source.py` own the common GDC STAR-counts path: open
  RNA-seq file discovery, deterministic sample-per-case selection, per-sample
  TPM matrix assembly, canonicalization, sample QC, and summary-row sidecars.
  Source-specific GDC lineage routing can now attach to this shared contract
  instead of carrying separate BL/MM/TARGET-style builders. `Recount3Source`,
  `recount3_gene_sums_to_tpm`, `build_recount3_source_matrices`, and
  `scripts/build_recount3_source.py` do the same for `source_type: recount3`
  entries, including run-to-sample aggregation and metadata-based routing before
  writing the standard source-matrix artifact set. `SraNcbiCountSource`,
  `sra_ncbi_count_source_from_registry`,
  `build_sra_ncbi_count_source_matrices`, and
  `scripts/build_sra_ncbi_counts_source.py` own the preferred processed-count
  path for SRA studies with NCBI Gene Feature RNA-seq counts. The registry pins
  NCBI analysis and run accessions, count-file checksums, sample roles, and a
  RefSeq GFF; only explicitly routed tumor runs enter reference matrices.
  `SraSalmonSource`,
  `sra_salmon_source_from_registry`, `build_sra_salmon_source_matrices`, and
  `scripts/build_sra_salmon_source.py` provide the raw-read fallback: the
  registry pins run roles, read checksums, and the Ensembl transcriptome; all
  declared runs are audited while only explicitly routed tumor runs enter
  reference matrices. See
  [SRA Expression Sources](sra-expression-integration.md). `TreehouseSource`,
  `treehouse_source_from_registry`, `treehouse_cohorts_for_group`, and
  `scripts/build_treehouse_source.py` own the direct Treehouse-compendium path:
  clinical disease-label routing, log2(TPM+1) inverse transform, symbol
  canonicalization, sample QC, and summary-row sidecars. Treehouse selectors are
  registry-native for direct clinical routing (`""` and `tcga`) plus selected
  side-table-backed routes: GDC project membership, cBioPortal patient/sample
  clinical attributes, and cBioPortal mutation-positive case sets.
  `scripts/rebuild_expression_artifacts.py`
  then applies the same sample-QC policy to derived shards by default
  (`--sample-qc pass`) and emits `source-matrix-sample-qc.csv` plus
  `expression-artifact-build-metadata.*` in the staging directory so bundle
  releases record which source samples fed percentiles, representatives,
  proteoform summaries, and within-sample summaries. The rebuild also assigns
  every representative source group to the released train/validation partition
  and records the policy, role counts, and per-cohort validation coverage in the
  same metadata. Representative sample selection uses
  `representative_sample_columns` / `cohort_medoids` on the biological clean-TPM
  view, then stores the selected samples' full clean_tpm_16_9_75 vectors. Release
  builds retain curated cohorts that have no strict QC-pass samples only through
  explicit source-aware fallbacks recorded in the build metadata, and clip
  invalid negative source expression values to zero with per-cohort counts.
- `oncoref.expression_source_adapters` — narrow parsers and routers for public
  sources whose sample labels live outside the primary expression matrix. These
  adapters cover TARGET ALL phase-matrix B/T lineage, TARGET NBL cBioPortal MYCN
  status, GSE75885 histology titles, DRMetrics histology attributes, audited GEO
  microarrays, GSE171811 CTCL TCR-beta-selected case pseudobulks, and the
  checksum-pinned Zenodo 14917813 HCL T0 donor pseudobulks, checksum-pinned
  GSE141460 EPN diagnosis-stage malignant-cell mean-TPM pseudobulks, checksum-pinned
  GSE125285 BCC/cSCC tumor routing, and checksum-pinned GSE139682 GBC tumor
  routing, plus checksum-pinned OpenPBTA release-v23 primary CRANIO and
  H3 K27-altered DIPG routing. The OpenPBTA adapter exposes
  `openpbta_cranio_matrix(...)` and `openpbta_dipg_matrix(...)` as public
  data-frame transforms, with corresponding public canonical builders; only the
  upstream RDS deserializer remains private. The CRANIO route
  retains three recurrent and four progressive craniopharyngiomas as explicit
  exclusions and routes 29 independent primary donors. The GSE125285 adapter
  retains all matched normals as exclusions and labels its inverse-transformed
  author CPM as an nCPM proxy; the GSE139682 adapter retains its matched normals
  as exclusions and renormalizes tumor RPKM to TPM. Both emit stable GSM sample
  IDs and complete sample manifests.
  The HCL adapter
  renames artifact-local columns to stable donor IDs, retains the sixth study
  donor as an explicit no-T0 exclusion, requires positive ANXA1/MS4A1/CD22/
  IL2RA/ITGAE/ITGAX marker values in every selected donor, and never infers a
  per-donor BRAF call. They
  delegate normalization, canonicalization, QC, summaries, and artifact writing
  to `expression_builders` rather than defining parallel data contracts.
  For GSE141460, `gse141460_epn_pseudobulk(...)` is the public, deterministic
  source transform and `build_gse141460_source_matrices(...)` is the public
  checksum-verified canonical builder. The transform reads each specimen's
  sequencing protocol from the pinned clinical Table S1; neither sample naming
  nor cancer type supplies a protocol assumption. It retains all 28 patient
  specimens in the audit manifest while routing only the 11 diagnosis-stage
  specimens with author-labeled malignant cells.
  `scripts/merge_expression_artifact_update.py` merges a targeted rebuild into
  a complete prior bundle, recomputes representative partitions globally, and
  preserves unrelated cohort shards byte-for-byte.

### Registry and low-level APIs

- `oncoref.expression_registry` — source-registry inspection helpers over the
  bundled `expression_sources.yaml`. Use `expression_source_registry_entries()`
  for the full raw YAML dictionaries, `expression_source_registry_entries(source_type="geo-matrix")`
  for generic GEO build configs, or `expression_source_registry_path()` only when
  a subprocess needs the packaged registry path. Downstream packages should use
  these helpers instead of shipping a second copy of the registry. GEO
  accessions named anywhere in a source's citation or file metadata are also
  stored in the structured `accession` field.
- `oncoref.expression_engine` — reusable low-level builder primitives for
  expression tables: identity/value column detection, transcript-to-gene
  aggregation, source row ID-type detection, source gene-row mapping audits,
  missing-vs-non-parsing numeric diagnostics, and canonical ENSG aggregation in
  linear expression space. It is an explicit public module, so downstream
  builders can import `oncoref.expression_engine.map_source_gene_rows`,
  `canonicalize_source_gene_matrix`, and `coerce_source_expression_values`
  without reaching into scripts. Use these in builders before committing a
  source matrix so unresolved high-expression rows and duplicate canonical IDs
  are explicit artifacts rather than hidden cleanup. The source audit frames are
  intentionally unversioned public API objects: provenance belongs in build
  metadata, while the frames themselves use stable canonical columns such as
  `sample_qc_status`, `sample_qc_reasons`,
  `source_expression_nonzero_samples`, and
  `source_expression_sample_with_max`.
- `oncoref.source_matrices` — raw per-cohort source-matrix cache/fetch helpers.
  `source_matrix_version(code)` reports the exact release pinned for that cohort;
  `release_url(code)` and `local_path(code)` use the same per-cohort pin. This
  lets a corrected or newly added matrix move to a new release without copying
  every unchanged source asset or invalidating its existing cache.
  Concurrent `fetch()`/`ensure()` calls for one missing cohort/version share a
  single download across threads and processes; different destinations can
  download independently. Transfers use unique temporary files and atomic
  replacement. `fetch(force=True)` always refreshes, preserving the previous
  matrix if the transfer fails, including an early EOF before the advertised
  HTTP content length. Warm reads perform no network I/O.

  Run `source_matrix_regeneration_audit()` from a source checkout because the
  wheel excludes builder scripts. Each selected `(cancer_code, source_cohort)`
  pair must have one registry owner with either a builder script or an
  `external_build_exemption`. `validate_source_matrix_regeneration()` raises if
  that contract fails. An `executable_builder` result confirms that the script
  exists. The audit does not run it, check input access, or validate the matrix.

  For `NUTM / UNC_NUTM1`, the registered
  [local FASTQ and Salmon builder](cta-release-1.48.0.md#highlights) requires a
  private manifest for the three controlled cases. The
  [legacy matrix and its derived artifacts](audits/nutm-expression-scale.md)
  remain withheld until a replacement passes validation. Requesting the
  selected NUTM reference raises `ValueError`. The separate Treehouse cohort
  remains readable in the all-source view.

  Use `source_matrices.sample_qc(code)` for the live source-matrix QC audit and
  `source_matrices.sample_qc_manifest(...)` for the optional generated-bundle QC
  manifest that records which samples fed derived artifacts.
  Advisory `sample_qc_notes` never change QC status or strict-pass inclusion.
  Codes are defined once in `oncoref.library_qc.NOTES`; blocking failures remain
  in `sample_qc_reasons`. See [the library policy](target-selection.md#tumor-quality-and-replication).

### Normalization API

- `oncoref.normalization` — TPM conversion, clean TPM, technical-RNA filtering,
  log transforms, percentile ranks, and housekeeping normalization.

The normalization helpers are intended to be reusable directly. Expression
accessors and bundles are also reusable, but downstream packages may keep their
own packaged expression artifacts until row-set, value, provenance, and QC
contracts are parity-clean for the specific accessor they want to replace.

### Tumor-reference summaries

Oncoref exposes two related products with different biological meanings. The
TCGA table is tumor-attributed TPM produced by Trufflepig's existing per-sample
TME decomposition. Oncoref migrates the pinned output and does not implement a
second decomposition algorithm. The subtype/cohort table contains passthrough
aggregations on source-declared scales; its historical filename says
"deconvolved", but callers must not infer that method from the name.

- `tumor_references.tcga_deconvolved_expression()` returns TCGA tumor-attributed
  median, Q1, Q3, and contributing-sample counts by cancer code.
- `tumor_references.subtype_tumor_reference_expression()` is the preferred name
  for source-separated subtype/cohort summaries. The historical
  `subtype_deconvolved_expression()` name remains as a compatibility alias.
- `tumor_references.tumor_reference_expression_provenance()` states the
  derivation for each physical source: `tme_deconvolution`,
  `high_purity_passthrough`, or `observed_tpm_passthrough`.

Both expression accessors validate finite nonnegative values, quantile order,
positive sample counts, and logical-key uniqueness. They canonicalize cancer and
cohort identities without pooling physical sources. Known subtype aliases are
canonicalized; source-defined subgroup labels that are not ontology nodes remain
explicit source labels. `scale="classifier_tpm"`
is the default comparable analysis view: technical RNA is removed within each
source group and median mass is scaled to one million. `scale="native"` returns
the validated migrated values without that read-time transform. Subtype rows
may remain symbol-only when the legacy source did not provide an unambiguous
Ensembl gene ID; BeatAML rows are rebuilt from Oncoref's ID-bearing raw source
matrices using only samples marked `sample_qc_status="pass"`, normalized through
the canonical 16/9/75 `clean_tpm` API before aggregation, because the legacy
table contained invalid negative Q1 values.

Each expression result has the same `DataFrame.attrs["oncoref"]` metadata
shape. TCGA records its dataset-wide derivation method directly. Because the
subtype artifact mixes source-level derivations, it records
`derivation_method=None`, `derivation_scope="source"`, and the provenance
dataset to query instead of inventing a fourth derivation-method label.

### Pan-cancer table

`expression.pan_cancer_expression()` defaults to oncoref's entity-first schema:
HPA normal tissue columns are `<tissue>_nTPM_raw`, TCGA source/provenance
columns are `<CODE>_FPKM_raw`, deterministic TCGA TPM companions are
`<CODE>_TPM_raw`, and analysis columns append `_clean`, `_hk`, `_percentile`, or
`_log1p`. For migration code that needs pirlygenes' unsuffixed column names, use
`column_style="pirlygenes"`; the legacy `to_tpm=True` keyword is accepted as a
compatibility alias for that view and maps the default call to `normalize="tpm"`.
The pan-cancer view also emits raw-TPM companion columns for member-backed
grouping/source-scope references (`NET`, `CRC`, `NSCLC`, `SGC`) by pooling
the selected `cancer-reference-expression` summary rows with n-sample weights.
Incomplete closed unions are omitted. BTC is now emitted because CHOL and GBC
are both reference-backed; this does not make the small direct GBC cohort an
independent classification target.
Existing directly sourced columns, including `SARC` and `OV`, keep their current
source-table behavior.

Clean TPM is normalized independently per column over all available reference
rows before `genes=` filtering. A filtered result retains those values and need
not sum to 1e6. The reference gene universe is incomplete relative to a whole
transcriptome; the 16/9/75 budgets describe its supplied, measured rows and do
not impute omitted genes. Columns with all compartments available sum to 1e6;
an unavailable compartment emits `RuntimeWarning` and leaves its share unfilled.

### Cohort reference expression

`expression.cancer_reference_expression()` returns cohort-level tumor reference
expression with stable long or wide output. It accepts canonical cancer codes,
aliases, and aggregate cohorts, resolves gene filters by ENSG or symbol, and can
return one or more normalization modes in one call:

- `normalize="tpm_clean"` / `"clean_tpm"` — shipped biological clean-TPM
  percentiles.
- `normalize="tpm_clean_biological"` — explicit name for that biological-only
  reference artifact.
- `normalize="tpm_clean_log1p"` — stored log1p biological clean-TPM percentiles.
- `normalize="tpm_raw"` / `"tpm"` — source-matrix raw TPM summaries recomputed
  through `cohort_stats`.

Long output includes source/provenance columns by default, including source
cohort, source project/version/PMID, tumor origin, source type/unit, source scale
class, reference method, selected source gene/sample counts, `DATA_VERSION`, and
`SOURCE_MATRIX_VERSION`. Use
`expression.cancer_reference_expression_source_metadata(cancer_type,
source_cohort=...)` for the same structured provenance without loading expression
rows. Omitting `source_cohort` resolves the selected source; an explicit physical
cohort never borrows metadata from another source registered for the cancer type.
This accessor is the compatibility surface for reference-expression reads;
expression artifact row-set/value parity is tracked separately in the upstream
parity issues.

`reference_source="artifact"` is the historical default: clean/log clean TPM
comes from shipped percentile shards, and raw TPM is recomputed from source
matrices. `reference_source="summary_rows"` uses the shipped
`cancer-reference-expression` per-source sidecars when `sample_qc="all"` and
uses the one physical source explicitly selected by `source-matrices.csv` and the
availability manifest. Gene and sample counts describe each source; they never
promote an alternative source or pool it into the selected reference. For
`sample_qc="pass"` or `"pass_or_warn"`, the summary-row source selector
intentionally recomputes via `cohort_stats(..., sample_qc=...)` so
QC-filtered reference-expression views are shaped at read time rather than by a
build-time drop. This keeps the source sidecars as all-sample evidence while
allowing downstream code to ask for QC-passing summaries without maintaining a
private filtered bundle.

Use `reference_source="summary_rows_all", sample_qc="all"` when downstream code
needs the full source-union table rather than one selected source per cancer
code. This long-only mode returns one row per gene, cancer code, normalization,
and source cohort; even with `include_provenance=False`, it keeps
`source_cohort` and sample-count columns because they are part of the source-row
identity. With provenance enabled, it also preserves sidecar fields such as
`processing_pipeline` and `notes`. It accepts `source_kind=...`,
`source_cohort=...`, `exclude_microarray_proxy=True`, and `pool=True` for an
explicit n-sample-weighted pooled view. Because these sidecars are all-sample
artifacts, this source-union mode intentionally rejects `format="wide"`,
`sample_qc="pass"`, and `sample_qc="pass_or_warn"`; QC-filtered all-source
reference artifacts remain part of the expression-artifact rebuild work. Pooling
groups after the requested gene-ID projection by output `Ensembl_Gene_ID` (not
display symbol), so each cancer/normalization result has one row per projected
gene and each physical source contributes its sample count at most once.

To inspect each matching cohort, call `cancer_reference_expression_availability`
with `reference_source="summary_rows_all"`, `sample_qc="all"`, and
`all_sources=True`. A withheld cohort stays visible with `available=False` and
`missing_reason="invalid_source_scale"`. The default one-row-per-code view and
the reader's `attrs["availability"]` with `on_missing="empty"` describe a readable
source when one matches. For NUTM, the reader warns and skips `UNC_NUTM1`
while returning `TREEHOUSE_POLYA_25_01`. Naming `source_cohort="UNC_NUTM1"`
explicitly raises `ValueError`.

For compatibility with pirlygenes reference-expression consumers, the accessor
also exposes the gene-to-proteoform bridge columns on every long-form row:
`Proteoform_ID` is the cDNA/read-recovery identity that the row maps to, and
`Member_Ensembl_Gene_IDs` is the row's member ENSG list. Without a collapse flag
this is only an annotation; it does not fold rows. Use
`collapse_cdna_identical=True` for the read-recovery space: byte-identical CDS
groups plus the curated proteoform-collapse overrides. Use
`collapse_protein_identical=True` for the genome-wide identical-protein space.
Set at most one. These modes sum `expression`, `q1`, and `q3` in linear TPM
space inside each source context and leave wide output in the historical
`Ensembl_Gene_ID`, `Symbol`, value-column shape.

### Availability and missing data

Use `expression.cancer_reference_expression_availability()` before delegating a
downstream reference-expression accessor that must distinguish unavailable
oncoref artifacts from empty gene filters. It returns one row per requested
code/mode with `requested_code`, expanded `cancer_code`, `request_kind`,
`available`, `missing_reason`, provenance fields, and the reference-expression
schema/data versions. Provenance includes the structured `source_pmid`,
`source_scale_class`, and `linear_tpm_comparable` fields; proxy exclusion uses
those fields before compatibility fallbacks. `expression.cancer_reference_expression(...,
on_missing="empty")` returns a schema-stable empty frame and stores the same
missing rows in `df.attrs["missing_requests"]`; `on_missing="raise"` fails fast
for required cohorts. `include_request_metadata=True` adds request/availability
columns to long expression output, which is useful when a requested aggregate
expands to child expression cohorts.

### Representative evaluation partitions

Representative vectors are real source samples. A model trained on all of them
must not report accuracy on those same vectors as an estimate of generalization.
Use `expression.representative_partition_manifest()` to obtain the released
training and evaluation assignment before fitting or benchmarking:

```python
from oncoref import representative_partition_manifest

partition = representative_partition_manifest()
train_ids = partition.loc[partition["partition_role"] == "train", "representative_id"]
validation_ids = partition.loc[
    partition["partition_role"].isin(["validation", "validation_external"]),
    "representative_id",
]
```

The physical `source_group_id`, not the displayed representative ID or cancer
label, is the partition unit. Parent labels, subtypes, and compatibility aliases
backed by the same sample therefore always receive one shared role:

- `train` — eligible for model fitting.
- `validation` — deterministic within-cohort holdout.
- `validation_external` — a complete independent source project held out when a
  cohort spans projects.
- `audit_only` — retained for inspection but excluded from fitting and evaluation
  because its source group is not benchmark-eligible.

The ordinary within-cohort policy holds out up to two independent groups, never
more than half of a cohort. A usual five-representative cohort therefore has
three training and two validation groups. When a cohort spans independent source
projects, the smallest viable project is instead held out whole and labeled
`validation_external`. A cohort with only one eligible group remains train-only
and reports `partition_status="insufficient_independent_groups"` instead of
claiming validation coverage. `partition_policy_version` makes the exact
assignment contract release-visible.

### Cohort RNA when patient RNA is unavailable

`oncoref.cohort_expression_proxy("PRAD", percentile=80)` returns one row per
gene with `gene_id` and `gene_symbol`. Each `oncoref_p50`, `oncoref_p60`, `oncoref_p80` or `oncoref_p90` value
is a cohort percentile in linear, cleaned transcripts per million (TPM).
`oncoref_tpm` selects one breakpoint (default p50). The export records
`oncoref_percentile`, the source cohort, QC policy and data versions.
For log-scale or rank-only comparisons use `cohort_gene_percentiles` directly.

To use [orfdata](https://openvax.github.io/orfdata/technical-report/) 0.86
predictions, choose one transcript per gene explicitly. This example uses
the Ensembl canonical transcript as a proxy for a gene's translation.

```python
import oncoref
import orfdata

table = orfdata.load_translation_table(
    species="human", assembly="GRCh38", ensembl_release=115, download=True
)
selected = table.frame.loc[table.frame.is_canonical]
proxy = oncoref.cohort_expression_proxy("PRAD", percentile=80, translation=selected)
```

For a local table with one selected row per `gene_id`, run
`oncoref expression-proxy PRAD --percentile 80 --translation selected.parquet`.
The TSV goes to standard output. Omit `--translation` for RNA alone.

| Input | Output |
| --- | --- |
| Calibrated linear `translation_rate` | `oncoref_proxy_protein_synthesis_rate = oncoref_tpm * translation_rate` |
| `relative_translation_weight` or the exponential of an orfdata natural-log residual | `oncoref_proxy_relative_protein_synthesis_rate = oncoref_tpm * relative_translation_weight` |

The residual column can be `ln_translation_efficiency_residual` or
`mean_ln_translation_efficiency_residual`. The relative estimate is weighted
TPM. Both estimates exclude protein turnover. Reserve `protein_abundance`
for steady-state proteomics. A missing transcript prediction, including a
missing 5′ leader, leaves synthesis missing even when TPM is zero.
For an existing gene-level RNA frame with `gene_id` and
`oncoref_tpm`, use `oncoref.proxy_synthesis_rates(rna, translation)`.

### Derived artifact fields

Representative and percentile artifact readers have explicit downstream-facing
contracts:

- `expression.representative_cohort_samples(..., format="long",
  include_provenance=True)` includes the representative id, source cohort/project,
  source sample id and stable source-group id, source diagnosis/morphology when a
  sample has been reviewed, effective QC status/reasons, source scale class,
  linear-TPM and absolute-floor comparability flags, representative role and
  benchmark eligibility, partition role/status/policy, review evidence, cohort
  sample count, deterministic selection rank/method/basis, artifact schema
  version, `DATA_VERSION`, and `SOURCE_MATRIX_VERSION`.
  Treehouse PolyA parent, subset, and annotation-derived cohorts share one physical
  sample namespace, so aliases of the same source vector receive the same
  `source_group_id` even when their displayed source cohorts differ.
  Public representative ids default to pirlygenes-compatible `CODE_rep01`
  columns/values. Pass `representative_id_style="internal"` to expose the
  underlying bundle/provenance ids (`CODE__rep1`).
  Representatives are selected by central-medoid plus farthest-first traversal in
  log1p biological clean-TPM space, with stable sample-id tie-breaking; the
  persisted vectors remain full clean_tpm_16_9_75.
- `expression.representative_cohort_availability()` returns one row per shipped
  cohort with the same QC/scale qualification and a machine-readable availability
  reason. `available_representative_cohorts(linear_tpm_comparable=True,
  benchmark_eligible=True)` gives a fail-closed classifier-ready cohort list while
  retaining proxy cohorts such as MTC for rank/percentile workflows.
- `expression.cohort_gene_percentiles(..., include_provenance=True)` appends the
  cohort code, normalization, expression unit, percentile basis, artifact schema
  version, `DATA_VERSION`, and `SOURCE_MATRIX_VERSION`.
- Gene-level representative and percentile readers default to canonical oncoref
  ENSG IDs. For pirlygenes migration wrappers, pass
  `gene_id_style="pirlygenes"` to present known one-to-one
  `remapped_to_oncoref` rows with their legacy pirlygenes ENSG IDs. This is
  intentionally a presentation shim: it does not synthesize missing rows or alter
  expression values.
- Gene-level reference, representative, and percentile readers default to
  `gene_universe="artifact"`, which preserves the exact shipped row set. Pass
  `gene_universe="tumor_signal"` to drop rows explicitly audited as
  oncoref-only filterable extras for the requested artifact/cohort: strict
  technical extras plus biotype-resolved non-signal extras such as pseudogene,
  small-RNA, and immune-receptor segment rows. Protein-coding and lncRNA
  oncoref-only rows are retained as biological extras. Pass
  `gene_universe="pirlygenes"` only for migration parity: it starts from the
  tumor-signal policy, then also drops audited oncoref-only biological or
  unresolved extras unless the row is a documented remap target for a pirlygenes
  legacy ENSG ID. Combined with `gene_id_style="pirlygenes"`, this can
  alias-expand a documented remap row when current pirlygenes exposes both the
  legacy and canonical ENSG IDs for the same measured vector. This reproduces
  pirlygenes row-universe expectations without inventing missing expression
  measurements. Pass
  `include_gene_universe_flags=True` for long reference output or any
  representative/percentile output to append row-level `artifact_row_class`,
  `is_filterable_extra`, `is_technical_extra`, `is_missing_biological`, and
  `recommended_consumer_action` columns. These options filter or label known
  artifact row classes; they never invent missing biological expression rows
  and only the explicit `pirlygenes` mode drops biological oncoref-only extras.
- Representative and percentile readers default to `sample_qc="pass"` and
  validate any shipped `expression-artifact-build-metadata.csv` rows before
  returning a precomputed shard. If the metadata says a shard was built with
  `sample_qc="all"` or another policy, the reader raises rather than silently
  treating the shard as QC-pass. Use `sample_qc="artifact"` only for explicit
  legacy/audit reads where the caller wants exactly whatever policy the bundle
  used. Metadata-missing legacy bundles remain readable but expose
  `df.attrs["artifact_sample_qc_verified"] = False`.
- Gene-level reference, representative, and percentile readers attach
  `df.attrs["gene_universe_delta_summary"]` and
  `df.attrs["gene_universe_delta_n"]` for the requested cohort/product. These
  attrs summarize the known pirlygenes/oncoref row-universe deltas that still
  apply to the returned artifact, so migration wrappers can separate remapped
  rows, missing upstream data, and intentional oncoref-only rows without
  reimplementing the audit-table matching logic.
- Missing percentile shards still raise by default. Use
  `on_missing="empty"` to return an empty but schema-stable frame with
  `df.attrs["missing_reason"]`, which is useful for compatibility adapters that
  need to distinguish unavailable upstream data from private downstream fallback
  data.

### Bundle contents and gene-universe parity

The QC-policy expression bundle ships representative, percentile,
within-sample, CTA-scope proteoform percentile, CTA-scope proteoform
within-sample, sample-QC, and build-metadata artifacts. Non-shipped proteoform
scopes can still recompute from cached source matrices. Row-set and value parity
with pirlygenes is still governed by the gene-universe and expression-artifact
parity issues.

`expression.expression_artifact_gene_universe_deltas()` exposes the known
pirlygenes/oncoref row-universe deltas from the current parity audit: canonical
remaps such as legacy `PAXX` to its oncoref ENSG, sequence-identical
representative-sample remaps where the measured oncoref artifact row can be
presented under the pirlygenes legacy ID, and the full current set of oncoref-only
representative extras. The prior broad
`unresolved_oncoref_extra` bucket is resolved where possible by current oncoref
gene metadata into strict technical extras, `non_signal_oncoref_extra` rows that
`gene_universe="tumor_signal"` filters, `biological_oncoref_extra` rows that stay
visible in the default and tumor-signal views, `sequence_identical_remapped_to_oncoref`
rows that `gene_id_style="pirlygenes"` can present or alias-expand without
inventing missing expression measurements, or a small
remaining unresolved set with no current biotype. In the current audit table, no
rows remain flagged as missing biological; only 29 oncoref-only rows remain truly
`unresolved_oncoref_extra`. The resolved status labels are deliberately explicit
so downstream wrappers do not need to infer policy from biotypes.
Use `expression.expression_artifact_gene_universe_delta_summary()` for counts by
product/cohort/status, or
`expression.expression_artifact_gene_universe_delta_report(product, cancer_types)`
for the compact request-scoped report used by accessor attrs. These tables include
`gene_biotype`, `artifact_row_class`, `is_filterable_extra`,
`is_technical_extra`, `is_missing_biological`, and
`recommended_consumer_action` so current-bundle row classes do not have to be
inferred from prose. Use
`expression.expression_artifact_technical_extra_gene_ids(...)` to get the
oncoref-only technical-extra ENSG IDs for a product/cohort filter. This surface is
intentionally provenance: it makes differences explicit for migration code, but
does not synthesize missing expression rows or alter artifact values.

### Clean TPM compartments

Clean TPM has one assay-independent censored-gene table and one public
compartment contract. `clean-tpm-censored-genes.csv` carries each gene's
`category`, `reference_tpm`, `reference_source`, and `reference_profile_version`.
The transform replaces measured censored-gene composition with this Treehouse
25.01 PolyA median profile for every assay:

- `clean-tpm-censored-genes.csv:category == "ribosomal_protein"` — 16%
  ribosomal compartment.
- `clean-tpm-censored-genes.csv:category == "technical"` — 9% other-technical
  compartment. This includes mitochondrial/rRNA artifacts, nuclear-retained
  polyA-bias lncRNAs, and structural noncoding RNA biotypes whose measured abundance
  can change artifactually by 10-fold or more with library preparation
  (`snRNA`, `snoRNA`, `scaRNA`, `misc_RNA`, `ribozyme`, `sRNA`, `vault_RNA`). It
  deliberately does not classify all small ncRNAs or miRNAs as technical.
- genes absent from the censored table — 75% biological compartment.

Scaling uses float64 before reduction and preserves missing measurements as
`NaN`. Each column has the same values when normalized alone or with companion
columns. If a compartment has no positive measured reference weight (censored
genes) or no positive biological mass, `clean_tpm` warns with the compartment
and affected columns. It does not redistribute that budget. For a gene panel,
normalize the complete matrix first and select genes afterwards; directly
normalizing a subset redistributes each available budget over that subset.

The fixed compartment budgets and within-compartment PolyA weights make the
biological 75% comparable across library preparations; they do not make the assays
physically equivalent. `clean_tpm`, `filter_technical_rna`, gene-QC classification,
and `technical_rna_gene_ids()` use this same global membership, never an assay-specific
list. The structural ncRNAs added for ribo-depleted data are therefore also technical
in PolyA and every other assay; only their raw measured abundance differs. Keep
polyA-selected, ribo-depleted, and microarray sources distinct in source
selection and pooling. Sample QC reports raw top-gene fractions for audit, but applies
its concentration gates to the clean-TPM fractions so depletion-sensitive structural
RNA cannot fail an otherwise usable ribo-depleted library.

The category-specific helper sets are available from `oncoref.gene_families`:

```python
from oncoref import gene_families

gene_families.clean_tpm_ribosomal_gene_ids()
gene_families.clean_tpm_other_technical_gene_ids()
gene_families.clean_tpm_censored_gene_ids()
gene_families.clean_tpm_censored_genes()
```

### Housekeeping normalization

Housekeeping normalization is an explicit, consumer-specific expression space, not
the general oncoref default. Prefer clean TPM when additive abundance matters,
`log1p(clean TPM)` when magnitude needs compression, and percentile ranks when only
within-sample ordering matters. Use an HK-derived size factor only after the consumer
has shown that it improves its own calibrated task.

The active 30-gene biological panel is deliberately stable. Cancer-side low-tail
coverage can identify warnings and candidate replacements, but it does not
automatically promote genes: changing the panel changes every normalized value and
requires downstream recalibration. Use the raw and summarized source-aware audits:

```python
from oncoref import expression

coverage = expression.housekeeping_cancer_expression_coverage(
    ["LUAD", "SKCM"], auto_fetch=False, on_missing="raise"
)
summary = expression.housekeeping_cancer_expression_coverage_summary(coverage)
summary[["Symbol", "linear_floor_status", "worst_linear_p5_cancer_code"]]
```

Only rows marked `recommended_for_absolute_tpm_floor` participate in the summary's
linear TPM pass/fail decision. Proxy or non-linear sources remain counted but cannot
pass or veto an absolute clean-TPM floor. The raw audit records requested, audited,
and unavailable cancer codes in DataFrame attributes. The summary rejects a partial
audit, or one whose completeness is unknown, by default;
`require_complete=False` is an explicit exploratory-cache opt-out, not a
release-quality panel decision.

For clean-TPM housekeeping denominators, use the biological HPA-stable panel:

```python
gene_families.clean_tpm_biological_housekeeping_gene_ids()
gene_families.clean_tpm_biological_housekeeping_genes()
gene_families.clean_tpm_biological_housekeeping_genes(primary_only=False)
```

Housekeeping normalization is defined as a median-of-ratios size factor against a
fixed, versioned per-gene reference profile:

```python
from oncoref import normalization

normalization.housekeeping_reference_profile()
normalization.tpm_to_housekeeping_normalized(matrix)
```

For each sample, oncoref computes:

```text
size_factor = median(housekeeping_clean_tpm[g] / reference_tpm[g])
normalized_expression[g] = clean_tpm[g] / size_factor
```

The default reference is the HPA v23-derived clean-TPM biological housekeeping
panel (`HOUSEKEEPING_REFERENCE_PROFILE_VERSION`). This is a sample-scale estimate
relative to a fixed biological HK profile, not the old "divide by the panel's
geometric mean" ratio. Prefer log1p clean TPM or percentile-rank clean TPM unless
the analysis specifically needs an HK-derived size factor.

The old geNorm-style denominator is deliberately buried behind
`method="legacy_geomean"` for explicit audits of historical outputs. The shorter
`method="geomean"` spelling is not accepted.

The legacy qPCR/reference-gene panel remains available as
`legacy_qpcr_housekeeping_*` and through the historical `housekeeping_*` helpers,
but it is not the clean-TPM biological denominator.

## Genes and Proteoforms

Gene-symbol aliases are loaded as lossless strings, including literal aliases
such as `NA` and `NaN`. `gene_ids.resolve_symbol()` checks the NCBI alias's exact
case first. It falls back case-insensitively only when the folded alias is
unambiguous or the pinned NCBI snapshot supplies an exact uppercase row;
otherwise the input is returned unchanged rather than selecting a gene by row
order.

- `oncoref.gene_ids` — bundled canonical Ensembl gene space, cross-release alias
  resolution, symbol synonyms, and biotype checks.
- `oncoref.genome` — optional (`pip install 'oncoref[genome]'`) pyensembl-backed
  gene/transcript lookup against installed Ensembl releases.
- `oncoref.proteoforms` — identical-protein paralog grouping and expression
  collapse helpers.
- `oncoref.reference_identity` — versioned species/assembly/annotation/content
  identities shared across OpenVax consumers.
- `oncoref.sequence_groups` — exact protein identities, reference-scoped occurrence
  groups and explicit schema migration adapters.
- `oncoref.gene_qc` / `oncoref.gene_families` — technical-RNA and gene-family
  classification used by normalization. These are normalization/QC reference
  families, not the general home for pirlygenes marker panels.

### Shared reference and exact protein identities

`ReferenceIdentity`, `protein_sequence_id()` and `protein_sequence_groups()` provide
versioned identity primitives for any explicitly supplied species and reference.
They use only the Python standard library and define no consumer-specific target
selection or abundance policy. See the [reference identity contract](reference-identity.md)
for the normative schema, digest encoding, migration rules and interchange fixtures.

```python
from oncoref import ReferenceIdentity, protein_sequence_groups

reference = ReferenceIdentity(
    taxon_id=9606,
    assembly_accession="GCF_000001405.40",
    annotation_source="NCBI RefSeq",
    annotation_release="110",
    source_version="2022-04",
    identifier_namespaces={"gene": "NCBI Gene", "transcript": "RefSeq", "protein": "RefSeq"},
    content_provenance=verified_reference_asset_hashes,
)
# Each occurrence must already carry reference.reference_id.
groups = protein_sequence_groups(translated_occurrences, reference=reference)
```

`normalize_protein_sequence()` validates the original ASCII alphabet before case
conversion. ASCII lowercase, ASCII whitespace and one terminal stop are allowed;
Unicode lookalikes and expanding case mappings are rejected. v1 accepts the 20
standard amino acids, keeps I/L distinct, and rejects ambiguity codes, U/O and
internal stops. `protein_sequence_id()` identifies normalized residues across
references. `group_id` identifies that sequence within one complete reference.

Every occurrence requires `reference_id`, string `occurrence_id`, `gene_id`,
`transcript_id`, `protein_id`, `source`, `sequence`, and `complete=True`.
Grouping preserves original sequences and all finite JSON-native source fields in
defensive copies. Exact duplicates are deduplicated; contradictory IDs, mixed
references and invalid translations fail with the occurrence ID and reason.
Output is deterministic and JSON serializable. Reference metadata is read with
`ReferenceIdentity.from_dict()`, which rejects unknown versions and digest mismatch.

`adapt_reference_occurrences()` explicitly migrates older record schemas using a
field map, declarations of missing metadata and checksum-pinned review evidence.
It retains each original record and links it to an audit envelope. No implicit
conversion of legacy reference IDs occurs; persist the envelope with the groups.

Identity does not establish reproductive restriction, panel admission, RNA/protein
abundance, locus-specific translation or PTM-defined proteoforms. Independently
allocated RNA contributions may be combined downstream; an ambiguous observation
must not be multiplied by its source-occurrence count. Existing human
`proteoform_*` APIs and CTA membership policies retain their existing identities.

## Burden, TMB, Fusions, and Signatures

- `oncoref.tmb` — tumor mutational burden reference values.
  `tmb.cancer_tmb()` selects the curated median, then mean, then an explicitly
  typed best-effort estimate. Structured records retain `median_tmb_mut_mb`,
  `mean_tmb_mut_mb`, and `estimate_tmb_mut_mb` separately, plus the selected
  `tmb_mut_mb` and `tmb_statistic`. `estimate_statistic` labels fallback values
  as `unspecified` (reported summary) or `approximate` (derived approximation).
  A mean-only source leaves the median field empty. Preserve the statistic and
  assay when comparing values; genome-wide substitution rates and coding TMB
  are different measurements.
  `tmb.cancer_tmb_df()` includes evidence-schema columns (`estimate_type`,
  `source_scope`, `missing_reason`), and `tmb.cancer_tmb_record()` /
  `tmb.resolve_tmb_source()` preserve requested-code metadata for source-scoped
  lookups such as `COAD_MSI` or `READ_MSI` resolving through `CRC_MSI`. Direct
  audited gaps use `inheritance_kind="direct_missing"` so callers can distinguish
  “known no supported site-specific estimate” from an unmapped cancer code.
  `tmb.tmb_evidence_fields(cancer_type, median_tmb_mut_mb, statistic="median")` is the public,
  non-inheriting helper for classifying one explicit estimate; it applies reviewed
  per-code overrides and derives aggregate source scope from the cancer registry.
  The numeric parameter name is retained for compatibility; pass
  `statistic="mean"`, `"unspecified"`, or `"approximate"` as appropriate.
  TMB records also expose `source_review_status`, `source_locator`, `tmb_assay`,
  and `source_review_notes`. `published_median` and `published_mean` require
  source-checked rows; sample-level recomputation is labeled
  `sample_recomputed_median`. A reported summary with an unestablished statistic
  is `reported_summary`. Explicit population proxies use `source_checked_proxy`
  review status and `subtype_proxy` / `broader_cohort_proxy` estimate types. The
  HCL capture-size calculation uses `approximation_reviewed` status and
  `approximate_capture_normalized` type; it is not a validated callable-coding TMB.
  Legacy numeric entries are `curated_estimate` or an explicitly approximate type. Filter `source_review_status == 'source_checked'` for the revalidated
  subset, and preserve assay and cohort scope when comparing values. See the
  [curation audit](curation-audit.md) for corrections and unresolved rows.
- `oncoref.incidence` — incidence/mortality burden and burden categories.
  `incidence.cancer_burden_df()` is the auditable burden table: percentages are
  the public lookup values, and raw-count, source-locator, source-site,
  derivation, and rounding columns are preserved as provenance fields. The
  `aggregation` and `source_anchor` columns are the lossless pirlygenes
  compatibility contract: every burden category has an explicit site
  composition or residual formula and one or more resolvable PMID/DOI anchors.
  Locator status values such as `not_extracted` remain explicit until exact
  per-region table/export locators and raw counts are filled in.
- `oncoref.fusions` — defining fusions and partner-family lookups. Every ordinary
  named partner carries a canonical `gene_*_ensembl_id`; `gene_*_kind`
  distinguishes `gene`, `immunoglobulin_locus`, `tcr_locus`, and `none` so IG/TCR
  rearrangement loci remain lossless without fake gene identities. The same
  identity columns survive per-cancer filters and reverse lookups with
  `as_rows=True`.
- `oncoref.response_signatures` — legacy/compatibility response-signature
  surface used by oncoref plots. Treat it as transitional: new or extended
  therapy-response signature panels belong in pirlygenes unless they are recast
  as source-anchored empirical fact/provenance rows.

## Data Management

### Dataset catalog

- `oncoref.catalog` — unified dataset inventory and fetch/status/path operations.

`catalog.inventory()` describes the current oncoref-owned inventory. Its legacy
rows disclose frozen status, replacement owner/surface, compatibility policy,
and typed accessor alongside the usual holding/category metadata.
`PIRLYGENES_MIGRATION_SNAPSHOT` is separate historical evidence pinned to the
exact pirlygenes tag and commit recorded in
`PIRLYGENES_MIGRATION_SNAPSHOT_METADATA`; it is not a live downstream
completeness assertion. To review a newly added pirlygenes dataset, compare a
local clone at the proposed ref:

```bash
python scripts/audit_pirlygenes_inventory.py --repo ../pirlygenes --ref <commit>
```

Any reported addition or removal prompts an ownership review under the boundary
at the top of this guide. If ownership moves to oncoref, classify it in the
current manifest and add the implementation; otherwise leave it downstream.
Do not rewrite the historical snapshot unless correcting its exact pinned tree.

### Expression bundle

- `oncoref.data_bundle` — heavy expression bundle cache. Use
  `data_bundle.bundle_contract()` to inspect the downstream-stable package/data
  version linkage, release asset URLs, cache environment variables, completion
  marker policy, and expected artifact inventory for the active bundle. The
  inventory includes the generated sample-QC manifest, per-cohort build metadata,
  within-sample prevalence shards, and CTA-scope proteoform percentile/prevalence
  shards, not just the legacy pirlygenes expression tables.
  `data_bundle.bundle_is_local()` reports whether the entire downloadable cache is
  populated. For a side-effect-free check of one required artifact across both an
  in-repository/package data directory and a partial cache, use
  `data_bundle.item_is_local(path)` or `data_bundle.find_local_item(path)`. When
  package data and the cache can each hold different shards of the same artifact,
  use `data_bundle.local_item_paths(path)` to inspect both non-empty roots in read
  precedence order. These item-level probes never fetch data and reject empty
  files or directories. Use
  `data_bundle.bundle_release_manifest()` to fetch and validate only the small
  release manifest/checksum for the active `DATA_VERSION`, including tarball
  sha256 plus any artifact inventory, builder commit, source-matrix version, and
  sample-QC policy metadata published with the release. Manifest version 2 can
  describe a compact overlay: the active archive pins a complete earlier
  oncoref bundle by version, size, and SHA-256 and contains only added, changed,
  or deleted files. Fetch reuses an already verified base cache when available,
  otherwise downloads that base once, verifies the overlay, and materializes a
  normal complete cache for the active version. Release builders create these
  assets with `scripts/build_data_overlay.py COMPLETE_DIR BASE_DIR
  BASE_MANIFEST OUTPUT_DIR`; full bundle releases remain supported. Use
  `data_bundle.bundle_metadata()` when a downstream package needs one
  no-heavy-download JSON object containing the static contract, local cache path
  and completeness state, local artifact inventory, and validated release
  manifest.
  CLI equivalents are available for CI/notebooks: `oncoref data contract` prints
  the static bundle contract, `oncoref data metadata [oncoref|pirlygenes]`
  prints the composed dependency state, and `oncoref data release-manifest
  [oncoref|pirlygenes]` prints only the validated release manifest/checksum
  metadata.

### HPA data

- `oncoref.reference_data` / `oncoref.hpa` — HPA reference-data cache and HPA
  tissue/cell-type accessors. Use
  `reference_data.provenance(name, version, verify_content=True)` for a
  defensive provenance snapshot containing the concrete source URL, local
  path and size, recorded SHA-256 and download time, existence state, and
  checksum result. `reference_data.status(verify_content=True)` exposes the
  same fields for every default-version HPA source; omit `verify_content` to
  avoid hashing large cached files.

HPA RNA and IHC use different tissue vocabularies. Resolve safety groups for
the source you will actually query instead of matching the conceptual
`SAFETY_TISSUE_GROUPS` labels directly:

```python
from oncoref import hpa

# Incomplete safety coverage fails closed by default.
hpa.resolve_safety_tissue_group("brain")  # raises SafetyTissueResolutionError

# Explicitly acknowledge and inspect HPA v23's partial brain coverage.
brain = hpa.resolve_safety_tissue_group("brain", require_complete=False)
brain.source_name, brain.source_version   # ("hpa_normal_tissue", "v23")
brain.source_tissues                      # exact HPA IHC labels to match
brain.partially_covered_tissues           # ("basal ganglia", "midbrain")
brain.unavailable_tissues                 # conceptual labels absent from this source
```

Each immutable resolution includes the source URL, exact/equivalent/substructure
mapping kind, reviewed references and notes, and an explicit `complete`,
`partial`, or `unavailable` coverage state. `safety_tissue_mapping_table()`
returns the underlying reviewed table as a defensive copy.

Use `hpa_normal_tissue_labels(version)` or
`resolve_hpa_normal_tissue_label(label, version=...)` to validate an individual
IHC label. A recognized label may legitimately have no rows for a particular
gene; an unavailable or unrecognized label raises instead of looking like an
empty observation. Protein level and antibody-reliability policies remain the
downstream caller's responsibility.

## Compatibility Modules

These modules remain importable but are less discoverable than the organized
facades above:

- `oncoref.apd1` — legacy anti-PD-1 response slice; prefer
  `oncoref.ici_response`.
- `oncoref.ici` — core ICI implementation; prefer `oncoref.ici_response` for the
  organized public surface.
- `oncoref.coverage` — original mixed CTA/generic antigen-panel coverage module;
  prefer `oncoref.cta_coverage` or `oncoref.antigen_coverage`.
- `oncoref.peptides` — original CTA-specific 9-mer module; prefer
  `oncoref.cta_peptides` or `oncoref.peptide_subtraction`.
- Top-level `oncoref.cta_*` / `oncoref.CTA_*` accessors — frozen v1 HPA CTA
  compatibility exports (`~574` expressed genes) that now emit a structured
  `DeprecationWarning` pointing to `oncoref.antigen_sets.gene_ids("CTA")` and
  `oncoref.target_selection.results()`. Use `oncoref.legacy_api_migrations()` for
  the full cross-generation migration table across `cta`, `target_sets`,
  `cta_screen`, `normal_expression_categories`, `cta_membership`,
  `cta_quantitative`, and `cta_selection`, and
  `oncoref.normal_expression_categories.reconcile_with_target_selection()` to
  cross-tabulate legacy `Disposable` / `Silent` categories onto active
  `target_selection` without weakening `Unsafe` precedence.

## Annotation-scoped CTA identities

Use `oncoref.resolve_gene_identity(gene_id, genome=genome)` when admitting an
annotated CTA source, and `oncoref.cta_annotation_gene_ids(genome,
unfiltered=True)` for the complete verified source-ID exclusion universe.
`oncoref.cta_annotation_gene_identities(genome)` supplies auditable decisions,
including rejected mappings. See the [versioned identity contract and example](cta-gene-identities.md).
These APIs preserve source IDs and do not infer aliases from matching symbols or
proteins. Legacy canonical CTA sets remain canonical reference-space IDs.


## Disjoint gene and exact-protein sets

> **Historical compatibility module (`2026-10-21`):** For active multi-species sequence sets and exact/1-mismatch `PeptideIndex` self-subtraction against `Unsafe|Other` + host-excluded proteins, use `oncoref.antigen_sets.sequences()`, `oncoref.peptide_subtraction.PeptideIndex`, or `oncoref.antigens.subtract()` ([Sequences & peptide subtraction](antigen-sequences.md)).

The [historical sequence-set downloads](audits/normal-sequence-sets-20261021/index.md) contain disjoint
Reproductive, Normal, Other and Unassessed gene lists and complete-protein FASTA files.
They use human Ensembl 115 / GRCh38.p14 and the HPA v23 expression categories.

```python
from oncoref.normal_sequence_sets import partition_genes, partition_proteins

genes = partition_genes(category_table, normal_evidence_genes=reviewed_normal_gene_ids)
proteins = partition_proteins(
    complete_occurrences,
    genes,
    reference=reference_identity,
    expression_reference_id=reference_identity.reference_id,
)
```

`category_table` uses the genome-wide expression report columns. Each complete
occurrence carries its reference, gene, transcript and protein IDs, full amino-acid
sequence and source. The caller must supply a matching reference and retain partial
or ambiguous translations separately for review.

Every complete annotated isoform is considered. Identical proteins encoded by
different genes are assigned once, with Normal taking precedence over Unassessed,
then Reproductive, then Other. Every source occurrence remains attached. The
existing longest-proteoform summaries serve a different purpose and do not replace
these all-isoform sequence sets.

The default k-mer background combines Normal and Unassessed complete proteins with
known sequence segments from incomplete/ambiguous translations in those gene groups.
Incompleteness alone does not reclassify a Reproductive gene. Enumerate only contiguous
standard-amino-acid windows within a record, then subtract background k-mers from
Reproductive k-mers. Disjoint full proteins can still share k-mers. Gene-level evidence
does not establish isoform-specific expression or sequence absence.


## Biological CTA/oncofetal membership

```python
from oncoref import cta_membership

candidates = cta_membership.gene_ids()  # 1,416 biological research candidates
all_decisions = cta_membership.results()  # all 20,097 canonical genes
reviewed_controls = cta_membership.gene_ids(established_only=True)  # 15 reviewed controls
oncofetal = cta_membership.gene_ids(category="Oncofetal")
primary_evidence = cta_membership.evidence()
```

This is the historical literature-inclusive biological set. `Member`, `Classes` and `Evidence tier`
are independent of retained normal-expression flags and the existing forbidden-protein
reference. Classes can overlap: `Cancer-germline`, `Cancer-placental`,
`Cancer-reproductive`, and `Oncofetal`. The established tier currently covers the
specifically reviewed controls; it is not an exhaustive catalogue of all established
CTAs. Publication consensus is not proof of independent experimental replication.

The earlier `cta_research_policy` 215-gene selection and `target_sets` 213-gene
expression classification retain their historical semantics. See the
[complete rules, counts, controls and sensitivity analysis](audits/cta-membership-20261026/index.md).

The historical [harmonized analysis APIs](cta-analysis-api.md) (from the October 2026 pre-`target_selection` milestone) separated reference gene
matching, same-context protein-equivalence sums, external IHC adjudication and
decision layers, and the [historical October 2026 research funnel](audits/cta-source-walkthrough-20261028/index.md)
documented that transitional build; new code should use `oncoref.antigens` and `oncoref.target_selection`.
