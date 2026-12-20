# oncoref

[![Tests](https://github.com/pirl-unc/oncoref/actions/workflows/tests.yml/badge.svg)](https://github.com/pirl-unc/oncoref/actions/workflows/tests.yml)
[![PyPI](https://img.shields.io/pypi/v/oncoref.svg)](https://pypi.org/project/oncoref/)

Curated cancer genomics and antigen discovery reference data — cancer-type
ontology, tumor mutational burden (TMB), incidence/mortality, checkpoint-inhibitor
(ICI) response, per-cohort RNA-seq expression, normal-tissue injury tiers,
matched CPTAC RNA/protein calibration, and proteome-wide Cancer Antigen (`CA`),
Reproductive Antigen (`RA`), and Cancer–Testis Antigen (`CTA`) classification —
behind a Python API and CLI.

Across **19,893** human protein groups (**20,099** Ensembl 115 coding loci), the
[antigen catalog](docs/antigen-technical-report.md) classifies **335 CTA, 40 Cancer Antigen only, 174 Reproductive Antigen only, 1,088 Other and
18,256 Unsafe**—alongside native genome-wide catalogs for **domestic dog** (**20,082** groups, **102** CTAs) and **laboratory mouse** (**21,433** groups, **194** *in vivo* CTAs). `CA` and `RA` share one multi-assay normal-tissue safety screen and independently require **≥10 × max(Normal N, Disposable D, 1 TPM)** (excluding thymus from both denominators) in *in vivo* tumor or reproductive/embryonic samples; `CTA = CA ∩ RA` (**323/335 = 96.4%** with ectopic activation outside homologous source organs). [Patient-specific filtering](docs/host-selection.md) (`antigens.table(..., sex="female" | "male")` or `oncoref antigens list --sex female`) protects relevant reproductive and mammary organs downstream without altering biological categories.

[Interactive antigen explorer](https://pirl-unc.github.io/oncoref/antigen-explorer.html) ·
[Antigen preprint (Markdown & PDF)](docs/preprint/index.md) ·
[Antigen technical report (full methods & appendices)](docs/antigen-technical-report.md) ·
[Classification rules](docs/target-selection.md) ·
[Patient profiles & filters](docs/target-filters.md) ·
[Sequences & peptide subtraction](docs/antigen-sequences.md) ·
[CLI & curation builds](docs/curation.md)

```python
from oncoref import antigens

antigens.summary()  # Cross-species overview (human, dog, mouse)
female_safe_ctas = antigens.table("CTA", sex="female", ectopic_only=True)
male_safe_ctas = antigens.table("CTA", sex="male")
dog_ctas = antigens.table("CTA", species="dog", replicated_only=True)
antigens.explain("PRAME", sex="female")
unique_peptides = antigens.subtract("MAGEA4", sex="female", max_mismatches=1)
```

## Role in the stack

The openvax/PIRL tools are split by ownership boundary, not by file format.
`oncoref` is the base layer: downstream packages can depend on it, but it never
imports its consumers.

- **oncoref** is the empirical base: what is true, measured, or canonically named
  about cancer types, cohorts, genes, and reference datasets. It owns gene
  identity and canonicalization, the cancer-type ontology/registry, expression
  reference data and normalization, epidemiology, TMB, ICI/anti-PD-1 response, and
  source-anchored cancer-testis antigen (CTA) facts. If a row has an `n`, a
  confidence interval, a source cohort, or a PMID/DOI anchoring a measurement,
  it is usually an oncoref fact.
- [**pirlygenes**](https://github.com/pirl-unc/pirlygenes) owns curated gene
  sets and panels: which genes are useful for a purpose. That includes
  lineage/family/compartment/supertype panels, discriminators, surfaceome, tumor
  microenvironment (TME) and stem-cell markers, response-signature panels,
  target-to-therapy registries, and other opinionated selections keyed to
  oncoref cancer codes and gene IDs. An empty set can be a valid pirlygenes
  answer.
- [**trufflepig**](https://github.com/pirl-unc/trufflepig) owns per-sample
  interpretation: quality-control (QC) narration, library-prep/source warnings,
  deconvolution, scoring, and rule tables that fire against one tumor sample.

Adoption is staged: consumers can delegate parity-clean primitives while
retaining their own curated artifacts and compatibility APIs. Shared facts and
identifiers should be fixed here; purpose-specific panels and per-sample rules
stay downstream.

## Species

Use explicit species (`oncoref.human`, `oncoref.dog` / `oncoref.canine`, `oncoref.mouse`) and dataset modules:

```python
import oncoref

oncoref.human.human_protein_atlas.rna_consensus()
oncoref.dog.barkbase.source()  # native TMM-CPM and provenance (alias: oncoref.canine)
oncoref.dog.references.registered_references()
oncoref.dog.target_selection(category="CTA")    # 102 canine CTAs across 20,082 CanFam3.1 protein groups
oncoref.mouse.target_selection(category="CTA")  # 194 murine in vivo CTAs across 21,433 GRCm39 protein groups

# Datasets also have direct top-level imports, with the same implementation.
from oncoref import barkbase, human_protein_atlas

dataset = barkbase.read(offline=True)  # verified cache or configured local overrides
```

`oncoref.human`, `oncoref.dog` (alias `oncoref.canine`), and `oncoref.mouse` are ordinary Python modules with named datasets
and `references`, `expression`, `cancer`, `antigens`, and `normalization` groups. Dataset
modules expose source-specific operations; groups expose inventories and coverage.
Missing coverage is explicit; dog and mouse requests never fall back to human datasets.
Existing flat APIs retain their human defaults, and `for_species(...)` remains
available for dynamic selection. See the
[species and expression contract guide](docs/species.md).

## Core model

- **Canonical identities first.** Cancer facts key on the cancer-type registry;
  expression cohorts and evidence scopes are explicit rather than inferred from
  names. Gene APIs resolve to a canonical Ensembl space.
- **Small facts in the wheel, large matrices on demand.** Ontology, gene,
  burden, response, and provenance tables install with the package. The large
  expression bundle and HPA datasets use versioned download caches.
- **Provenance is part of the result.** Reference rows expose source scope,
  sample counts, versions, and review status. Missing or ineligible data stays
  distinguishable from a valid empty result.
- **Consumer policy stays downstream.** `oncoref` exposes multi-assay `CA` / `RA` / `CTA`
  classifications, `HostContext` organ-protection primitives, and empirical expression facts;
  it does not turn them into therapy panels or one-sample clinical treatment decisions.

## Install

Supported Python versions: 3.10–3.14.

```bash
pip install oncoref
```

Reference plotting is included in the standard installation. The pyensembl-backed
genome integration remains optional because it also requires a separately installed
Ensembl release:

```bash
pip install 'oncoref[genome]'  # pyensembl-backed transcript and gene lookup
```

The genome extra requires PyEnsembl 2.27.0 or newer. When upgrading from PyEnsembl
older than 2.10.17, rerun `pyensembl install --release N --species human` for each
installed GRCh38 release from 82 onward to build the complete patch/haplotype
annotation index. Existing FASTA files are reused.

## Quick start

The flat `oncoref` namespace remains available for compatibility and quick
interactive use. For new code, prefer the semantic submodules in
the [API guide](https://pirl-unc.github.io/oncoref/api/); they make it clearer
whether you are working with the cancer ontology, cohorts, ICI response, CTA
coverage, generic antigen-panel coverage, or CTA-specific peptides.

```python
import oncoref as od

od.resolve_cancer_type("prostate")        # -> "PRAD"
od.cancer_type_info("SARC_RMS_ARMS")      # full registry record + burden + tmb
od.cancer_tmb("FL")                       # 5.05 (source-checked panel median)
od.cancer_burden("pancreas", metric="us_mortality_pct")
od.burden_category("SARC_OS")             # -> "bone_and_joint" (incidence/mortality bucket)
od.cancer_ici_response("SKCM")            # 43.7% in the selected trial setting
od.cancer_ici_response("SKCM", regimen="PD-1+CTLA-4")   # 57.6  (pin a regimen)
od.therapy_benefit_toxicity_evidence(cancer_code="OV")  # sourced clinical facts
od.rna_protein_calibrations(gene="TP53")     # matched CPTAC cohort-specific models
od.rna_protein_hpa_priors(gene="TP53")       # HPA normal-tissue RNA/IHC weak prior
od.hpa_cancer_ihc_prevalence()               # scored-patient IHC counts, HPA 25.1
od.hpa_cancer_rna_prevalence(cohort="TCGA")   # genome-wide native-pTPM RNA summaries

# Cancer, Reproductive & Cancer-Testis Antigens (active multi-assay catalog; legacy od.cta_* deprecated for v2.0.0):
od.antigens.table("CTA", sex="female")       # 271 human CTAs clear female host screen at ≥10× protected-organ margin (283 organ-ceiling CTA-M+P)
od.tcr_trials.gold_standard()                # 17 clinical TCR-T / ImmTAC calibration regimens
od.ca_only_review.ca_only_functional_review()  # 66-protein CA-only functional & micro-niche review
od.antigens.explain("PRAME")                 # unified alias/protein-group explanation & safety rationale

# Per-cohort expression percentiles (downloads the data bundle on first use):
od.cohort_gene_percentiles("PRAD")        # per-gene p0…p100 vector (within-cohort)
od.within_sample_top_fraction("PRAD")     # per-gene frac of samples top-5% (within-sample)
```

## Domain map

| Question | Preferred modules |
| --- | --- |
| What does this cancer code mean? | `oncoref.cancer_ontology`, `oncoref.cohorts` |
| What expression reference is available? | `oncoref.expression`, `oncoref.source_matrices` |
| What matched RNA/protein calibration is available? | `oncoref.rna_protein` |
| What tumor-attributed or subtype summary is available? | `oncoref.tumor_references` |
| How is expression normalized or filtered? | `oncoref.normalization`, `oncoref.gene_families` |
| What is the canonical gene identity? | `oncoref.gene_ids`, `oncoref.genome`, `oncoref.proteoforms` |
| What is the TMB, burden, or ICI response evidence? | `oncoref.tmb`, `oncoref.incidence`, `oncoref.ici_response` |
| Which proteins are classified as `CA`, `RA`, `CTA`, `Other`, or `Unsafe`? | `oncoref.antigens`, `oncoref.antigen_sets`, `oncoref.target_selection`, `oncoref.peptide_subtraction` |
| What are the organ and cell-type injury tiers? | `oncoref.tissue_tiers`, `oncoref.antigen_data` |
| Where is a dataset cached or downloaded? | `oncoref.catalog`, `oncoref.data_bundle`, `oncoref.hpa` |

The [API guide](https://pirl-unc.github.io/oncoref/api/) explains each domain,
its provenance contract, and the distinction between reader, builder, and
compatibility APIs.

## Command line

See the [TMB/ICI/aPD1 curation audit](docs/curation-audit.md) for corrected values,
evidence gaps, and the complete row-by-row review ledger.

```bash
oncoref antigens summary         # cross-species CTA / CA / RA summary (human, dog, mouse)
oncoref antigens list --sex female --ectopic-only
oncoref antigens explain PRAME --sex female
oncoref cancer-type prostate     # registry info as JSON
oncoref tmb FL                   # 5.05
oncoref ici SKCM                 # 43.7 (--regimen to pin, --all-regimens to compare)
oncoref burden pancreas --metric us_mortality_pct
oncoref plot apd1-vs-tmb --out apd1_vs_tmb.png
oncoref plot patient-coverage --gene-set cta --out coverage_out
```

### Data cache

```bash
oncoref data list               # every wheel/bundle/HPA/source dataset
oncoref data status bundle      # expression-bundle cache state (no download)
oncoref data versions gtex_tissue_rna
oncoref data path gtex_tissue_rna --version v10
oncoref data metadata           # package/data/cache/release contract JSON
oncoref data fetch bundle       # download the large expression bundle
oncoref data fetch hpa          # HPA RNA / immunohistochemistry / single-cell data
oncoref data dir bundle         # where the data bundle is cached
oncoref data prune --yes        # delete stale bundle version caches
oncoref version
```

Data readers select the newest registered release by default and accept explicit historical versions through `catalog.ensure(name, version=...)`. Provenance records the concrete release and checksum; saved analyses keep their pins. See [data versions and reproducibility](docs/data-versions.md).

HPA files, expression bundles (including overlays and release metadata), and
ordinary expression build-source files use `datacache>=1.19.0` for streaming
and bounded HTTP retries. Per-cohort matrices retain their locked transfer and
strict HTTP length check. Existing cache paths, source versions,
archive/content checksums, and bundle validation remain in place.

Explicit fetches report the dataset/version, source URL, destination, cache
reuse, and completion size and average transfer rate. Datacache transfers in
terminals and notebooks also show byte progress and transfer rates; a
percentage/ETA appears only when the server supplies a usable total. Redirected
output gets status lines without animated bars. Per-cohort matrices report
status without a bar. Status and terminal bars go to stderr, keeping stdout
usable for paths and command results.

```bash
oncoref data fetch hpa --progress always  # force download bars
oncoref data fetch bundle --progress never  # status lines only
oncoref data fetch per-sample:LUAD --quiet  # results/errors, no status
ONCOREF_DOWNLOAD_PROGRESS=never python analysis.py  # applies to Python calls too
```

`--progress auto|always|never` overrides `ONCOREF_DOWNLOAD_PROGRESS` (default
`auto`). Existing `verbose=False` options, plus `reference_data.download(...,
verbose=False)`, suppress status and bars. Retry warnings retain datacache's
standard Python logging: transient HTTP failures get at most three attempts,
with attempt counts and delays reported. Failed transfers preserve previous
cache files. These controls do not change the specialized resumable SRA/FASTQ
builder or GDC/API query implementations.

## Development

```bash
./develop.sh   # create/refresh .venv and its editable install with dev extras
source .venv/bin/activate
oncoref version
./format.sh    # ruff format
./lint.sh      # ruff check + format --check
./test.sh      # lint + the full pytest suite with coverage and two workers
```

The repository virtualenv is the canonical development CLI. It imports the
checkout directly, so source changes are visible without reinstalling; rerun
`./develop.sh` when dependencies or packaging metadata change. To use the same
CLI outside the checkout, add this shell alias rather than maintaining a
separate global pip installation:

```bash
alias oncoref=/absolute/path/to/oncoref/.venv/bin/oncoref
```

## License

Apache 2.0.

### Annotation-scoped CTA identities

When using a particular Ensembl annotation, resolve CTA source IDs with
`oncoref.resolve_gene_identity(gene_id, genome=genome)` and obtain verified
negative-reference exclusion IDs with
`oncoref.cta_annotation_gene_ids(genome, unfiltered=True)`. Both use the same
versioned identity contract, retaining original source IDs and unresolved
mapping evidence. See [CTA gene identities](docs/cta-gene-identities.md).
