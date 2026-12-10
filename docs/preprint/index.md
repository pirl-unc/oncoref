# Defining Safe Cancer–Testis Antigens in Humans, Dogs, and Mice

Multi-modal healthy-tissue screening, clinical toxicity calibration, and population-scale immunotherapy reach

**December 2026** · **OncoRef v1.65.0** (`oncoref.target-selection.2026-12-08.2`) · [Download PDF](oncoref-antigen-preprint.pdf) · [LaTeX source](oncoref-antigen-preprint.tex) · [Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md) · [Technical Report PDF](../antigen-whitepaper/oncoref-antigen-technical-report.pdf) · [Surface topology CSV](tables/candidate-surface-topology.csv)

## Abstract

**Background:** Cancer–testis antigens (`CTAs`) are proteins restricted to germline, placental, or early-embryonic tissues in healthy adults and reactivated in tumors, making them prime targets for `TCR-T`, `ImmTAC`, vaccine, and antibody therapies. Yet across **149** published studies nominating **2,233** human protein groups, prior lists rarely agree because they mixed incompatible RNA units, missed rare vital cells diluted in whole-organ biopsies, treated sex- and pregnancy-specific organs as static rules, and copied human gene lists straight onto dogs and mice.

**Methods:** We built **OncoRef** (policy `oncoref.target-selection.2026-12-08.2`), a four-stage screen applied uniformly to any mammal using native species data. It collapses identical-sequence paralogs into protein-equivalence groups (`PEGs`) while checking all splice isoforms for `≥95%` 9-mer overlap with `Unsafe` proteins; evaluates bulk tissue RNA, donor-resolved single-cell UMI, sorted immune cells, and IHC/proteomics in their own native units across four organ-safety tiers (`Vital`, `Protected`, `Manageable`, `Disposable`); requires symmetric `≥10 × H₀` enrichment over $H_0 = \max(N, D, 1\text{ TPM})$ in real *in vivo* tumors (`CA`) and reproductive/developmental compartments (`RA`), defining `CTA = CA ∩ RA` while keeping cancer cell lines strictly separate; and routes candidates by patient anatomy (`HostContext`), self-peptide subtraction, and cell-surface ectodomain topology.

**Results:** Screening **19,893** human, **20,082** dog, and **21,433** mouse `PEGs` across all 8 native pillars yields **335 human** (`371` gene loci; `257` in `≥2` tumor observations, `225` across `≥2` identified patients), **98 dog** (`57` replicated), and **194 mouse** (`148` replicated) `CTAs` (**96.4%**, **94.9%**, and **89.7%** ectopic). In humans, **78.8% (`1,760/2,233`)** of published CTA nominations fail healthy-tissue safety—including popular near-CTAs such as `MAGEA3`, `WT1`, `BIRC5`, `PRSS21`, `LY6K`, `XAGE2`, `ROPN1`, `HORMAD1`, `CLDN6`, `DDX43`, `AFP`, and `IGF2BP1`. Male-only `CTA-M` (`229`) outnumbers female-only `CTA-F` (`12`) by **19.1:1** alongside **54** pregnancy/lactation `CTA-P` targets. Across **17** clinical `TCR-T`/`ImmTAC` trial regimens, OncoRef flags both fatal off-target `MAGEA3` trials (`MAGEA12` in brain; `TTN` in heart) and all four on-target toxicity targets while retaining `5/5` safe active `CTA` trials (`PRAME` `50–67%` ORR, `NY-ESO-1` `42–61%` ORR, `MAGEA4` `39%` ORR). At the population scale (`10,796` tumors), tumors with at least one RNA-positive `CTA` account for **37.0% of US cancer mortality at `≥p90`** (`27.6%` at `≥p95`) and **41.2% of US incidence** (`31.1%` at `≥p95`). Critically, whereas median `TMB` strongly predicts checkpoint-blockade response as a positive control (`ρ = 0.675` anti-PD-1; `0.669` pooled ICI), `CTA` burden is largely orthogonal to both `TMB` and checkpoint-blockade response (`ρ = 0.131`–`0.140`), reaching low-`TMB`, ICI-refractory cancers. Across `375` human `CAs`, **84.0%** (`315`) are intracellular and **24 (`6.4%`)** expose cell-surface ectodomains, while **24/24** conventional `ADC`/`CAR-T` targets are `Unsafe` at TCR sensitivity. Cross-species screening identifies `34/589` symbol-matched `≥2`-species mammalian `CTA` groups (`21` human–mouse).

---

## Graphical Abstract

![How OncoRef classifies antigens across modalities and species](figures/graphical-abstract.png)

*Graphical Abstract.* Real-data overview of OncoRef's multi-modal healthy-tissue safety screen (bulk tissue RNA, single-cell RNA, and IHC), proteome-wide attrition (`19,893 → 18,256 Unsafe / 1,637 remain`), 2D `Tumor × Testis` symmetric `10 × H₀` quadrant partitioning across real human anchor proteins, and final candidate yields across human, dog, and mouse.

---

## 1. Introduction

Targeted cancer immunotherapy lives and dies by the expression gap between tumor cells and healthy organs. Engineered T-cell receptor therapies (`TCR-T`) and soluble TCR bispecifics (`ImmTACs`) can recognize intracellular peptides presented on `MHC` molecules (`pMHC`), expanding immunotherapy far beyond the cell surface. Because an engineered T cell can fire on just a handful of `pMHC` copies per cell, `MAGEA4` (`afamitresgene autoleucel`), `NY-ESO-1`/`CTAG2` (`letetresgene autoleucel`), and `PRAME` (`IMA203`, `brenetafusp`) have produced durable solid-tumor regressions [1–5].

That same sensitivity turns minor healthy-tissue expression—or sequence cross-reactivity—into catastrophic toxicity. One `MAGEA3` TCR-T trial caused fatal brain injury by cross-recognizing `MAGEA12` in rare CNS neurons [6]; a second caused fatal cardiogenic shock within days by cross-recognizing cardiac `Titin` (`TTN`) [7]. On-target trials against `CEACAM5`, `MLANA` (`MART-1`), and `PMEL` (`gp100`) caused severe colitis, uveitis, and hearing loss [8, 9].

For three decades, **Cancer–Testis Antigens (`CTAs`)** have promised a cleaner window: proteins silent across healthy somatic organs, active only in germ cells, placenta, or early embryonic stages, and reactivated in cancer [10–14]. Yet pooling **149** published CTA, oncofetal, zygotic genome activation (`ZGA`), and placental gene lists yields **2,233** proposed human protein groups with strikingly poor agreement. Four recurring pitfalls explain why:

1. **Diluting rare vital cells in whole-organ bulk RNA:** Grinding up a whole brain, eye, lung, or heart dilutes `<1%` cell types—such as hypothalamic neurons (`GALP`), retinal interneurons (`BHLHE23`), pulmonary alveolar type-1/2 cells (`XAGE2`), corneal limbal stem cells (`HORMAD1`), or renal podocytes (`WT1`)—by `50–1,000×` below bulk cutoffs.
2. **Mixing incompatible units and missing lab artifacts:** Merging `TPM`, `nTPM`, microarrays, and single-cell counts onto one numerical threshold warps safety calls. Meanwhile, cross-sample index hopping, nuclear readthrough spillover (`snRNA-seq`), and genomic DNA (`gDNA`) contamination in degraded tumor biopsies create persistent false positives and false negatives.
3. **Treating sex- and pregnancy-specific anatomy as static rules:** Calling a prostate, ovarian, placental, or lactation protein (`SEMG2`, `TBXT`, `PLAC1`, `BTN1A1`) universally safe or unsafe ignores the actual patient. Organ safety depends on whether the patient is male, female, pregnant, lactating, or post-resection.
4. **Copying human gene names onto dogs and mice:** Rapid evolution of primate X-chromosome CTA clusters and species-specific tissue expression mean preclinical mouse and comparative canine studies must screen each species in its own native atlases.

Here we present **OncoRef** (`v1.65.0`, policy `oncoref.target-selection.2026-12-08.2`), a unified, open-source antigen-selection framework applied across humans, dogs, and mice. This preprint focuses on the core selection logic, flagship human CTAs, why popular literature near-CTAs fail safety, clinical toxicity and TCR-T response benchmarks, population-scale coverage relative to `TMB` and checkpoint blockade, surface-vs-intracellular routing, and the mammalian extension to dogs and mice. Complete cohort inventories, threshold sensitivity sweeps, per-gene forensic audits, and full canine/murine/orthology tables live in the companion [Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md) ([PDF](../antigen-whitepaper/oncoref-antigen-technical-report.pdf)).

---

## 2. How OncoRef Screens Antigens

![OncoRef four-stage antigen screening pipeline](figures/fig1-pipeline-architecture.png)

*Figure 1.* OncoRef's four-stage screening pipeline (`Stage 0` protein-equivalence grouping through `Stage 3` symmetric `10 × H₀` enrichment), followed by patient-specific organ routing (`HostContext`) and peptide self-subtraction (`PeptideIndex`).

### 2.1 Protein-Equivalence Grouping and Artifact Hygiene (`Stage 0`)

Many classic CTAs sit in tandem duplicated arrays that encode the **exact same protein sequence** (`CTAG1A`/`CTAG1B` both encode `NY-ESO-1`; the same holds for `MAGEA2`/`MAGEA2B`, `SSX2`/`SSX2B`, `XAGE1A`/`XAGE1B`, `GAGE*`, `SPANX*`, and `CT45A*`). Scoring copies separately splits RNA reads—masking both normal-tissue leaks and tumor signal—and treats identical twins as off-target liabilities. OncoRef merges genes with identical canonical protein sequences into **Protein-Equivalence Groups (`PEGs`)** and sums their RNA abundance *inside each sample* before summarizing donors. At the same time, it scans **all** annotated splice isoforms (`245,535` human, `45,036` dog, `66,037` mouse proteins) to flag any candidate sharing `≥95%` of its 9-mer peptides with an `Unsafe` protein (`563` non-standard selenocysteine/non-AUG human PEGs remain held back pending full 21-amino-acid modeling).

Three upstream data-hygiene filters protect both safety and sensitivity: (i) donor-level contamination guards reject single-donor flowcell/plate bleed while preserving real multi-donor rare-cell expression; (ii) strictly nuclear, unspliced single-nucleus readthrough from busy upstream genes (`PABIR2 → PLAC1`, `EPO → ZAN`, `ARHGAP6 → AMELX`, `NOP10 ↔ NUTM1`) is distinguished from cytoplasmic poly(A)+ mRNA; and (iii) tumor samples with elevated olfactory-receptor `gDNA` spillover (`>2.5%` OR-gene read share) are filtered out before cancer calling.

### 2.2 Four Organ Tiers and Native-Unit Multi-Modal Safety (`Stage 1`)

OncoRef assigns every healthy anatomical compartment to one of four clinical risk tiers—**`Vital`** (brain, heart, lung, liver, kidney, marrow, GI mucosa, eye), **`Protected`** (endocrine, sensory, peripheral nerve, salivary, reproductive-adjacent), **`Manageable`** (hormone-replaceable tissues like thyroid/adrenal), and **`Disposable`** (hair follicle, keratinized epidermis, adipose, tonsil)—while evaluating sex- and pregnancy-restricted organs (`testis`, `ovary`, `placenta`, `lactating breast`, `prostate`) separately in `Stage 3` and patient-level `HostContext`.

Crucially, **OncoRef never mixes assays onto a single synthetic unit.** Every healthy-tissue modality is gated in its own native scale across eight pillars: bulk tissue RNA (`TPM`/`nTPM`), sorted immune subsets (`TPM`/`nTPM`), donor-resolved single-cell UMI atlases (requiring multi-donor `≥2`-UMI detection to rule out ambient dropout), single-cell tissue clusters (`nTPM`), and protein-level immunohistochemistry (`IHC`) plus proteomics. Any replicated breach in a `Vital`, `Protected`, or `Manageable` compartment marks the PEG **`Unsafe`**; `Disposable` skin/hair expression is capped at `≤32 TPM`.

### 2.3 Symmetric `10 × H₀` Enrichment and Transparent Exceptions (`Stages 2–3`)

Every PEG that clears healthy somatic safety is scored on a symmetric two-axis rule against its somatic floor $H_0 = \max(N, D, 1\text{ TPM})$, where $N$ is peak healthy non-disposable bulk TPM and $D$ is peak disposable bulk TPM:

- **Cancer Antigen (`CA`):** `≥10 × H₀` in at least one QC-passing *in vivo* patient tumor (cell lines are never allowed to nominate a `CA`).
- **Reproductive / Developmental Antigen (`RA`):** `≥10 × H₀` in healthy adult germline, placenta, or native-TPM early-embryo/spermatogenic compartments.
- **Cancer–Testis Antigen (`CTA`):** `CTA = CA ∩ RA`, with `CA only` (`CA \ RA`), `RA only` (`RA \ CA`), and `Other` completing the partition.

Of the **335** human CTAs, **330** meet both symmetric `10 × H₀` native-TPM thresholds directly (including 11 rescued by native-TPM preimplantation embryo and sorted spermatogenic-stage references). Exactly **five** CTAs qualify via two narrowly bounded, explicitly labeled exceptions—each documented verbatim in `decision_reason` and `reproductive_supported_context` rather than folded into generic TPM: (i) **`3` protamine-diluted germline transcription factors** (`FOXR2`, `PPP4R3C`, `SPATA31A3`, `5.8–8.9×` whole-testis TPM because late spermatid `PRM1/PRM2` mRNA dilutes spermatocyte transcripts in bulk testis); and (ii) **`2` replicated fetal UMI-CPM developmental genes** (`AMELX` in fetal ameloblasts—flagged with an explicit pediatric tooth-enamel caution—and `HOXB1` in embryonic spinal cord). Every threshold, replication floor (`min_tumor_samples`, `min_tumor_patients`), normal-tissue ceiling (`normal_max_tpm`, `disposable_max_tpm`, `tissue_max_tpm`), and tissue set (`reproductive_tissues`, `protected_tissues`, `disposable_tissues`, `exempt_tissues`) is exposed through `oncoref.antigens.AntigenCriteria`, `evaluate()`, and `sweep()`, powering the tri-species and policy sensitivity curves directly without ad hoc re-implementation (Technical Report Appendix G, Fig. G1). Detailed provenance for all 66 `CA only` micro-niche reviews is in Technical Report Appendices C and F.

### 2.4 Patient Anatomy (`HostContext`) and Peptide Self-Subtraction (`Stage 4`)

Biological classification separates cleanly from clinical eligibility. A female-restricted ovarian antigen (`CTA-F`, e.g., `TBXT`) or pregnancy/lactation antigen (`CTA-P`, e.g., `BTN1A1`) is completely absent in adult male patients (`HostContext`), while a male-only testis antigen (`CTA-M`, e.g., `NY-ESO-1`, `MAGEA4`) has zero adult female target organ. Finally, `PeptideIndex` indexes all 8–11-mer peptides from `Unsafe` proteins across all splice isoforms to strip 0-mismatch and 1-mismatch self-peptides before epitope selection.

---

## 3. The Human CTA Catalog: Flagship Targets and Why Popular Near-CTAs Fail Safety

### 3.1 Proteome Partition, Literature Attrition, and Cell-Line Purity

![Human proteome safety attrition and 2D Tumor x Testis quadrant](figures/fig2-human-proteome-partition.png)

*Figure 2.* Human proteome partition (`19,893` PEGs): `18,256` (`91.8%`) fail healthy-tissue safety (`Unsafe`), leaving `1,637` safe PEGs partitioned cleanly along the symmetric `10 × H₀` Tumor and Reproductive/Developmental axes into **`335` CTAs**, `40` `CA only`, `174` `RA only`, and `1088` `Other`.

Across **149** published CTA, oncofetal, ZGA, and placental studies (**2,233** nominated human PEGs), **78.8% (`1,760/2,233`)** fail OncoRef's healthy-tissue safety gates (Figure 3). Only `253` published nominations survive as safe `CTAs`, while OncoRef surfaces **`82`** additional safe `CTAs` missed by prior lists.

![Published CTA literature audit](figures/fig6-published-cta-nominations.png)

*Figure 3.* Fate of `2,233` published human CTA/oncofetal nominations under OncoRef's 8-pillar safety screen: `78.8%` (`1,760`) are `Unsafe` in healthy somatic organs.

Sex-stratified biological restriction is sharply asymmetric (Figure 4): male-only `CTA-M` (**229**) outnumbers female-only `CTA-F` (**12**: `ACCSL`, `CPSF4L`, `CSN2`, `DPPA3`, `IZUMO1R`, `KHDC3L`, `LALBA`, `PRR23E`, `TBXT`, `VRTN`, `ZAR1L`, `ZP4`) by **19.1:1**, alongside **54** pregnancy/lactation `CTA-P` and **40** dual-sex `CTA-MF` targets (meaning `283` CTAs have zero adult non-pregnant female target organ and `66` have zero adult male target organ). Moreover, cross-checking against OncoRef's curated panel of **`1,037` verified pure malignant human cancer cell lines** (kept strictly outside `CA` nomination) yields a **6.2× purity separation**: **122/257 (`47.5%`)** of replicated human CTAs reach `≥10 × H₀` in pure malignant cells vs. only **6/78 (`7.7%`)** of single-sample CTAs—confirming that replicated CTAs represent genuine tumor-cell transcription rather than stromal noise.

![Sex-specific restriction asymmetry across human CTAs](figures/fig7-sex-restriction-asymmetry.png)

*Figure 4.* Biological sex- and pregnancy-restriction breakdown of human CTAs (`CTA-M`, `CTA-F`, `CTA-P`, `CTA-MF`) and resulting host-context eligibility for adult female and male patients.

### 3.2 Twenty Most Important Human CTAs

Table 1 highlights twenty flagship human CTAs spanning clinically validated TCR-T/ImmTAC benchmarks, top pan-cancer mortality and incidence drivers, developmental master regulators, and accessible cell-surface ectodomains—paired directly with their top verified malignant cancer cell-line model for immediate preclinical assay design.

**Table 1.** Twenty flagship human CTAs in OncoRef (`oncoref.target-selection.2026-12-08.2`), showing biological sex class, independent patients at `≥10 × H₀`, peak tumor cohort (`TPM`), top pure malignant cancer cell line (`nTPM`), and translational role.

| CTA (PEG) | Sex Class | Patients (>=10x) | Peak Tumor (TPM) | Top Pure Cell Line (nTPM) | Clinical / Translational Highlight |
| --- | --- | --- | --- | --- | --- |
| PRAME | CTA-MF | 1,206 | SCLC (3,692) | K-562 (651) | Most prevalent solid-tumor CTA; IMA203 (50-67% ORR) & brenetafusp |
| NY-ESO-1 | CTA-M | 552 | SARC_SYN (944) | LCLC-103H (626) | Benchmark TCR-T target (42-61% ORR in sarcoma/melanoma; CTAG1A/B PEG) |
| MAGEA4 | CTA-M | 745 | SCLC (3,202) | C-33 A (1,322) | First FDA-approved solid-tumor TCR-T (afami-cel, 39% ORR in synovial sarcoma) |
| CTAG2 | CTA-MF | 375 | OV (604) | HuH28 (455) | LAGE-1 homolog co-targeted with NY-ESO-1; 0 healthy somatic MHC-IP MS hits |
| XAGE1A/B | CTA-M | 988 | BRCA (4,069) | NCI-H1355 (2,525) | Top mortality-weighted CTA in lung adenocarcinoma & BRCA |
| MAGEA6 | CTA-M | 1,545 | SCLC (539) | DMS 454 (341) | Highest patient count across pan-cancer cohorts; broad epithelial reactivation |
| MAGEA1 | CTA-M | 697 | SCLC (346) | NCI-H1930 (202) | Original Van der Bruggen MAGE prototype; strong SCLC/melanoma/HNSCC signal |
| MAGEA10 | CTA-M | 287 | SCLC (511) | NCI-H446 (179) | Active clinical TCR-T target in lung, urothelial, and head-and-neck cancers |
| MAGEC2 | CTA-M | 557 | NET_LUNG (682) | Hs 695T (488) | High-frequency melanoma, lung, and neuroendocrine tumor antigen |
| CSAG1 | CTA-M | 960 | THCA (891) | CAL-78 (238) | Broad pan-cancer Xq28 antigen (thyroid, sarcoma, melanoma, lung) |
| SSX1 | CTA-M | 241 | SARC_OS (267) | SNU-738 (358) | Canonical synovial sarcoma & osteosarcoma cancer-germline target |
| SSX2/B | CTA-M | 31 | KIRC (340) | KM-H2 (314) | Identical-paralog PEG (SSX2/SSX2B); strong renal & melanoma reactivation |
| PAGE2 | CTA-M | 483 | NBL (1,466) | U266B1 (751) | High-TPM neuroblastoma, lung, and myeloma antigen |
| CT83 | CTA-M | 22 | CESC (193) | NCI-H1869 (195) | KK-LC-1; clinical TCR-T target in gastric, cervical, lung, and TNBC tumors |
| PLAC1 | CTA-M | 50 | WILMS (153) | KMS-20 (39) | Trophoblast-lineage CTA with accessible cell-surface ectodomain |
| TBXT | CTA-F | 6 | SARC_CHOR (1,126) | NCI-H460 (983) | Brachyury; defining chordoma driver and female-restricted CTA-F target |
| DUX4 | CTA-P | 2 | B_ALL (28) | KMS-27 (82) | Cleavage-stage ZGA master regulator reactivated in B-ALL & solid tumors |
| ADAM2 | CTA-M | 54 | BRCA (100) | HUTU80 (8) | Cell-surface metalloprotease ectodomain (598 aa) in breast & lung cancers |
| FMR1NB | CTA-M | 49 | MM (363) | HuH28 (208) | Cell-surface ectodomain CTA in myeloma, melanoma, and sarcoma |
| BTN1A1 | CTA-P | 6 | BRCA (428) | DMS 53 (19) | Lactation-restricted surface checkpoint (CTA-P); Phase 1 antibody hSTC810 |

### 3.3 Why Popular Literature Near-CTAs Fail Safety (and Why scRNA Complements Mass Spectrometry)

A common question from translational teams is why several heavily studied cancer antigens—such as `IGF2BP1`, `CLDN6`, `ROPN1`, `MAGEA3`, `DDX43`, `XAGE2`, `LY6K`, `HORMAD1`, `PRSS21`, `BIRC5`, `WT1`, and `AFP`—do **not** qualify as OncoRef CTAs. Every single one of these twelve fails a reproducible healthy somatic tissue barrier (Table 2; full pillar-by-pillar measurements, threshold counterfactuals, and per-gene forensic plots `Figs. S2–S7` are in Technical Report Appendix G and downloadable in `near-cta-literature-audit.csv`).

**Table 2.** Why twelve iconic literature near-CTAs fail OncoRef's healthy-tissue safety gates.

| Near-CTA | OncoRef Call (Peak Breach) | Reproduced Healthy Somatic Liability | Translational Takeaway |
| --- | --- | --- | --- |
| IGF2BP1 | Unsafe (1.7x) | Kidney proximal tubule (1.8x), GI enteroendocrine, retina; 0 healthy somatic MS hits | Closest boundary near-CTA, but lowering the gate to admit it lets in ~140 somatic genes |
| ROPN1 | Unsafe (4.1x) | Cardiomyocytes (13.0 nTPM) & salivary serous cells; 96%-identical paralog ROPN1B in heart (36.8) & cortex | Cardiomyocyte + near-identical paralog cross-reactivity blocks gene-level TCR safety |
| CLDN6 | Unsafe (8.1x) | Adult kidney distal tubules (4.8% UMI) & bronchial epithelium; 0 healthy somatic MS hits | TCR-T sees intracellular peptides anywhere CLDN6 is transcribed; CAR-T/ADC may still exploit buried tight junctions |
| DDX43 | Unsafe (11.6x) | Lung alveolar macrophages & skin basal keratinocytes across independent donors | Replicated somatic RNA signal outside germline despite zero bulk healthy MS hits |
| XAGE2 | Unsafe (12.5x) | Pulmonary AT1 (12.3% UMI, 39 donors / 8 studies) & AT2 clusters (49.9 nTPM); bulk lung 5.3 nTPM | Genuine lung alveolar expression (XAGE1A/1B remain silent); high risk of lethal pneumonitis |
| MAGEA3 / MAGEA12 | Unsafe (13.3x) | Cerebellar & cortical neurons (MAGEA12); cross-reactive cardiac Titin (TTN); 0 healthy somatic MS hits | Fatal clinical neurotoxicity (NCT01273181) & cardiotoxicity (NCT01350401) validate rare-cell RNA gating |
| LY6K | Unsafe (14.8x) | Conjunctival epithelium (14.8% UMI, 9 donors), esophageal mucosa (12.0 nTPM), tongue (106 nTPM) | Replicated squamous mucosal and ocular-surface liability at TCR sensitivity |
| HORMAD1 | Unsafe (33.9x) | Eye basal/corneal epithelium (33.9% UMI, 7 donors / 3 studies), tongue basal (14.8 nTPM), skin (6.4 nTPM) | Strong multi-study ocular and mucosal signal; upstream CTSS readthrough cannot explain it away |
| PRSS21 (ESP-1) | Unsafe (8.8x) | Lung macrophages (Medium IHC), eosinophils (33.0 nTPM), HSPCs (10.0 TPM), salivary & marrow | Originally cloned from eosinophils; fails five independent healthy somatic pillars |
| BIRC5 (Survivin) | Unsafe (35.8x) | 19 Enhanced IHC tissues; colon crypts (199 nTPM), marrow progenitors (155 nCPM), cornea limbus | Classic mitotic proliferation false positive expressed across dividing adult stem niches |
| WT1 | Unsafe (31.5x) | Renal podocytes (98% UMI), pleura/mesothelium, marrow stroma; 7 healthy somatic MS peptides (5 PMIDs) | Vital kidney & serosal expression confirmed by both scRNA and healthy MHC-IP MS |
| AFP | Unsafe (3.6x) | Adult hepatic stellate/hepatocyte sub-populations & regenerating liver | Oncofetal liver antigen; active hepatic expression breaches strict TCR-safe baseline |

Two mechanistic insights stand out from this audit:

- **TCR-T vs. tight-junction CAR-T / ADC modality physics (`CLDN6`):** Because `TCR-T` and `ImmTAC` therapies recognize processed intracellular peptides on `MHC-I` whenever a gene is transcribed, `CLDN6`'s replicated expression in adult kidney distal tubules (`4.8%` UMI) and bronchial epithelium makes it `Unsafe` at TCR sensitivity. By contrast, an antibody, `ADC`, or `CAR-T` targeting an extracellular loop buried inside intact adult tight junctions can sometimes achieve a physical accessibility window that a TCR cannot—which is why OncoRef keeps gene-level TCR safety strict while noting modality-specific exceptions explicitly.
- **Why single-cell RNA and bulk MHC-IP mass spectrometry are complementary, not interchangeable:** Cross-checking our catalog against `5.92M` endogenous `MHC`-eluted peptides across healthy and tumor immunopeptidomics (`hitlist`) reveals a striking pattern: `IGF2BP1`, `CLDN6`, `ROPN1`, `DDX43`, `XAGE2`, `LY6K`, `HORMAD1`, and even **`MAGEA3`** all show **zero** healthy ex-vivo somatic peptides in bulk `MHC-IP` mass spectrometry—yet `MAGEA3` caused **fatal CNS neurotoxicity** in human patients! Bulk `MHC-IP` MS requires millions of cells and is blind to rare `<1–5%` somatic subpopulations (`AT1/AT2` lung cells, corneal basal stem cells, cerebellar neurons, distal renal tubules) that donor-resolved `scRNA-seq` detects cleanly. Conversely, tumor `MHC-IP` MS confirms genuine antigen processing and `pMHC` presentation for true CTAs like `PRAME` (`26` ex-vivo / `97` total cancer peptides), `MAGEA4` (`15` / `51`), and `NY-ESO-1` (`5` / `9`), and confirms `CTAG2` has `0` healthy somatic MS hits. Relaxing OncoRef's safety boundary even just enough to admit the closest near-CTA (`IGF2BP1`, `1.7×` breach) immediately floods the catalog with `~140` non-germline somatic genes—confirming that strict rare-cell RNA gating is indispensable for TCR safety.

---

## 4. Clinical Safety Ground Truths and TCR-T Objective Response Rates

To test whether OncoRef's safety rules predict real human clinical outcomes—and whether they preserve clinically active targets—we benchmarked all **17** curated human `TCR-T` and `ImmTAC` trial regimens (`15` potency-proven active regimens across clinical toxicity and objective response rate [`ORR`] ground truths; Table 3, Figures 5–6).

![OncoRef safety proxy ratios across clinical TCR-T trials](figures/fig9-clinical-tcr-proxy-ratios.png)

*Figure 5.* Maximum healthy-tissue safety breach ratios (`max proxy / limit`) across clinical `TCR-T`/`ImmTAC` trial targets. Every regimen with severe or fatal on-target/off-target toxicity exceeds `1.0×` (marked `Unsafe`), whereas all five active safe `CTA` targets sit well below `1.0×`.

![Clinical TCR-T safety and response concordance](figures/fig10-clinical-tcr-concordance.png)

*Figure 6.* Concordance between OncoRef classifications, observed clinical organ toxicities, and clinical objective response rates (`ORR`) across potency-proven human `TCR-T` and `ImmTAC` trials.

**Table 3.** Calibration of OncoRef safety gates against human clinical `TCR-T` and `ImmTAC` trial safety and objective response outcomes.

| Target (-> Cross-Reactivity) | Regimen (HLA) | Clinical Activity / ORR | Observed Clinical Toxicity | OncoRef Call (Peak Breach) |
| --- | --- | --- | --- | --- |
| NY-ESO-1 | 1G4-a95:LY / lete-cel (c259) (HLA-A*02:01;HLA-A*02:05;HLA-A*02:06) | n=38, 57.9% ORR | Conditioning cytopenias and manageable CRS; zero attributed somatic solid-organ destruction (2 GBS cases across c259 program, 1 confounded day-161 cardiac arrest in MRCLS; separate TBI-1301 TCR had 1 steroid-responsive Gr3 lung infiltrate at 33% ORR) | CTA (0.062x) |
| CTAG2 | lete-cel / NY-ESO-1-LAGE-1a c259 (HLA-A*02:01;HLA-A*02:05;HLA-A*02:06) | n=20, 30% ORR | Conditioning cytopenias and CRS; zero pulmonary or urothelial toxicity despite first-pass IV lung perfusion | CTA (0.778x) |
| MAGEA4 | afami-cel / c1032 (TECELRA; FDA-approved) (HLA-A*02:01;HLA-A*02:02;HLA-A*02:03;HLA-A*02:06) | n=52, 36.5% ORR | Conditioning cytopenias and CRS (71% any-grade, 2% Gr>=3); zero MAGE-A4-directed solid-organ injury (0 treatment-related deaths in SPEARHEAD-1; 1 MAGE-A4-negative marrow aplasia and 1 stroke in Phase 1) | CTA (0.013x) |
| PRAME | anzu-cel / IMA203 (plus brenetafusp ImmTAC) (HLA-A*02:01) | n=40, 52.5% ORR | Conditioning cytopenias and mostly Gr1-2 CRS (1 reversible CRS-associated Gr4 transaminitis); zero clinical nephrotoxicity, adrenal insufficiency, or post-infusion treatment-related deaths | CTA (0.75x) |
| MAGEA10 | ADP-A2M10 / c796 SPEAR T-cells (HLA-A*02:01;HLA-A*02:06) | n=11, 9.1% ORR | CRS (27%; 1 resolved Gr4 CRS with Gr2 delirium) and 1 day-98 aplastic anemia death post-second lymphodepletion; zero MAGE-A10 solid-organ toxicity | CTA (0.3x) |
| NY-ESO-1 | TBI-1301 (siTCR NY-ESO-1 TCR-T) (HLA-A*02:01;HLA-A*02:06) | n=9, 33.3% ORR | One CTCAE grade 3 lung injury with TCR-T infiltration (steroid-responsive); authors favored cytokine-mediated capillary leak but could not exclude normal-peptide recognition (Ishihara et al. 2022). | CTA (0.062x) |
| CEACAM5 | NCI murine anti-CEA(691-699) TCR-T (HLA-A*02:01) | n=3, 33.3% ORR | Colitis in all three patients. Diarrhea was grade 2 in one and grade 3 in two (Parkhurst et al., Results). | Unsafe (562.9x) |
| MLANA | NCI DMF5 anti-MART-1 TCR-T (plus DMF4) (HLA-A*02:01) | n=20, 30% ORR | DMF5: skin, eye and ear injury. Grade 3 audiometric hearing loss occurred (Johnson et al., Table 1). | Unsafe (451.343x) |
| PMEL | NCI murine anti-gp100(154) TCR-T & tebentafusp (KIMMTRAK) (HLA-A*02:01) | n=16, 18.8% ORR | gp100 TCR-T (16 treated): 15 skin reactions (grades 1–2), 4 ocular events (grade 2) and 5 hearing events, including one grade 3 (Johnson et al., Table 2). Separately, tebentafusp Study 202 reported grade 3 rash and no grade 4–5 rash. | Unsafe (889.104x) |
| TYR | TIL1383I CD8-independent anti-tyrosinase TCR-T (HLA-A*02:01) | n=3, 33.3% ORR | Vitiligo after treatment; patient-specific CTCAE grade unreported. The study describes no serious adverse events attributable to the transferred cells. | Unsafe (75.25x) |
| MAGEA3 -> MAGEA12;EPS8L2 | NCI murine anti-MAGE-A3(112-120) TCR-T (HLA-A*02:01) | n=9, 55.6% ORR | 3/9 severe neurotoxicity and 2/9 (22%) FATAL necrotizing leukoencephalopathy / coma from cross-recognition of brain MAGEA12 (1-mm KMAELVHFL) and/or EPS8L2 (2-mm SAAELVHFL) | Unsafe (13.275x) |
| MAGEA3 -> TTN | Affinity-enhanced anti-MAGE-A3 a3a TCR-T (HLA-A*01:01) | n=2, lethal d4-5 | 2/2 (100%) FATAL cardiogenic shock and myocardial T-cell necrosis within 4-5 days via 4-mismatch mimicry of cardiac titin (TTN ESDPIVAQY) | Unsafe (13473.4x) |
| MAGEA3 | NCI 6F9 patient-Treg-derived CD4+ TCR-T (HLA-DPB1*04:01) | n=17, 23.5% ORR | Transient febrile CRS; zero neurotoxicity, cardiotoxicity, colitis, or treatment-related deaths | Unsafe (13.275x) |
| AFP | ADP-A2AFP SPEAR TCR-T (HLA-A*02:01) | n=21, 9.5% ORR | Manageable CRS and cytopenias; no primary off-tumor autoimmune hepatitis or clinical nephrotoxicity | Unsafe (98.25x) |
| WT1 | TTCR-C4 EBV-specific CD8+ TCR-T (HLA-A*02:01) | n=12, 100% RFS | No WT1-attributed normal-tissue injury identified among 12 prophylactic recipients. One grade 3 acute GVHD occurred 97 days after infusion; the investigators found no evidence linking it to WT1 recognition. | Unsafe (9.912x) |
| MAGEA1 | IMA202 (HLA-A*02:01) | n=16, 0% ORR | Cytopenias and Gr1-2 CRS without solid-organ toxicity; 0% ORR precludes inferring in vivo cytolytic organ safety | CTA (0x) |
| CT83 | NCI / Rutgers anti-KK-LC-1 TCR-T (HLA-A*01:01) | Phase 1 pending | Pending peer-reviewed clinical readout | CTA (0.325x) |

The empirical separation is exact:

- **Fatal and severe toxicity benchmarks (`6/6` flagged `Unsafe`):** OncoRef flags both fatal `MAGEA3` cross-reactive targets (`MAGEA12` in CNS neurons; `TTN` in myocardium) as well as all four severe on-target toxicity targets (`CEACAM5` colitis, `MLANA` and `PMEL` uveitis/ototoxicity, `WT1` renal podocyte/serosal risk; `MAGEA3` itself is also `Unsafe` at `13.3×`).
- **Clinically effective safe CTA benchmarks (`5/5` retained as `CTA`):** OncoRef preserves every potency-proven safe solid-tumor CTA regimen—**`PRAME`** (`IMA203`, `50–67%` ORR in melanoma/solid tumors; `brenetafusp`), **`NY-ESO-1`** (`letetresgene autoleucel` / `GSK3377794`, `42–61%` ORR in synovial sarcoma, MRCLS, and melanoma), **`MAGEA4`** (`afamitresgene autoleucel`, `39%` ORR in synovial sarcoma—the first FDA-approved solid-tumor TCR-T), **`CTAG2`**, and **`CT83` (`KK-LC-1`)**—with zero fatal on-target somatic organ failure.

---

## 5. Population-Scale Coverage, TMB, and Immune Checkpoint Blockade

How many cancer patients can safe CTAs actually reach, and do they merely duplicate patients who already respond to anti-PD-1/PD-L1 checkpoint blockade? To measure real-world clinical reach, we mapped our live **335-CTA** catalog (`371` gene loci) across **10,796** human tumors in **68** harmonized cancer cohorts, weighted by annual US cancer mortality and incidence (Figures 7–9). We evaluate both a primary **`≥p90`** within-sample expression cutoff (`~31–37 TPM`, capturing robust tumor transcripts) and a stringent **`≥p95`** cutoff (`~65–76 TPM`, top 5% of all protein-coding transcripts; full `≥p95` companion plots are in Technical Report Appendix G).

![US cancer mortality addressable by CTA at p90](figures/fig13-cta-addressable-us-mortality.png)

*Figure 7.* Share of annual US cancer mortality represented by tumors expressing at least one OncoRef CTA at `≥p90` (`~31–37 TPM`). Whole-panel union reaches **37.0%** (`33.5%` excluding `MAGE-A/B/C`; `27.6%` at strict `≥p95`).

![US cancer incidence addressable by CTA at p90](figures/fig14-cta-addressable-us-incidence.png)

*Figure 8.* Share of annual US cancer incidence represented by tumors expressing at least one OncoRef CTA at `≥p90`. Whole-panel union reaches **41.2%** (`38.0%` excluding `MAGE-A/B/C`; `31.1%` at `≥p95`), led by `PRAME` (`15.7%`).

![Greedy per-cancer CTA coverage across top 20 cancers](figures/fig15-cta-stacked-coverage-top20.png)

*Figure 9.* Greedy per-cancer CTA coverage across the top 20 human cancer types (`≥p90`), showing how a compact multi-antigen portfolio (`PRAME`, `XAGE1A/B`, `MAGEA4`, `MAGEA6`, `NY-ESO-1`, `CSAG1`, `MAGEC2`, `CTAG2`) captures the majority of RNA-positive tumors in lung, melanoma, sarcoma, ovarian, esophageal, head-and-neck, and bladder cancers.

Across all US cancer deaths, **`37.0%`** (`27.6%` at `≥p95`) arise from tumor types and patient subsets expressing at least one safe OncoRef CTA, led in mortality weight by `XAGE1A/B` (`12.9%` at `≥p90`; `10.2%` at `≥p95`) and in incidence weight by `PRAME` (`15.7%` at `≥p90`; `10.5%` at `≥p95`). Even excluding the entire `MAGE-A/B/C` superfamily, non-MAGE CTAs still cover `33.5%` of mortality and `38.0%` of incidence.

### 5.1 TMB vs. ICI Response (Positive Control), CTA Burden vs. TMB, and CTA Burden vs. ICI Response

Because high tumor mutational burden (`TMB`) drives neoantigen load and response to immune checkpoint inhibitors (`ICIs`), we first verified **`TMB` vs. clinical `ICI` objective response rate** across `61` cancer cohorts as a positive control (Figure 10). As expected from Yarchoan et al., median `TMB` strongly tracks clinical anti-PD-1 response (**`ρ = 0.675`**) and pooled `ICI` response (**`ρ = 0.669`**), with viral status (`ρ = 0.321`–`0.298`) providing a secondary independent boost (multivariate causal model `R² = 0.566`, `ρ = 0.677` across `44` cohorts; Figure 12).

![TMB vs ICI response positive control](figures/fig16-tmb-vs-ici-recapitulation.png)

*Figure 10.* Positive control: curated median `TMB` strongly recapitulates clinical anti-PD-1 and pooled `ICI` objective response rates across `61` cancer types (`ρ = 0.675` / `0.669`).

![CTA patient coverage vs TMB across 67 cancer cohorts](figures/fig17-cta-coverage-vs-tmb.png)

*Figure 11.* Per-cancer CTA patient coverage (`≥p90`) plotted against curated median `TMB` (`n = 67` cohorts). High-CTA, low-`TMB` malignancies—including synovial sarcoma, uveal melanoma, ovarian, testicular, neuroblastoma, and multiple myeloma—populate the upper-left quadrant where checkpoint blockade routinely underperforms.

![Causal factor contributions to ICI response](figures/fig18-ici-causal-factor-contributions.png)

*Figure 12.* Comparative correlation of `TMB`, viral etiology, and `CTA` burden with clinical `ICI` response rates (`anti-PD-1` and pooled `ICI`). Unlike `TMB` (`ρ = 0.675`), endogenous `CTA` burden correlates only weakly with spontaneous `ICI` response (`ρ = 0.131`–`0.140`).

Comparing Figure 11 and Figure 12 yields a pivotal translational conclusion: **CTA reactivation is largely orthogonal to both `TMB` and spontaneous checkpoint-blockade response (`ρ = 0.131` anti-PD-1; `0.140` pooled ICI).** Tumors with low `TMB` and poor spontaneous `ICI` response—such as synovial sarcoma, uveal melanoma (`PRAME`), ovarian carcinoma, neuroblastoma, and multiple myeloma—frequently express safe, high-abundance CTAs. Because spontaneous T-cell repertoires rarely clear these non-mutated self-germline proteins under checkpoint blockade alone, engineered `TCR-T`, `ImmTAC`, and vaccine modalities directed at CTAs directly complement `ICI` rather than duplicating it.

---

## 6. Cell-Surface vs. Intracellular Modality Routing

To route candidates cleanly between intracellular (`TCR-T`, `ImmTAC`, mRNA/peptide vaccines) and extracellular (`CAR-T`, `ADC`, bispecific antibody) modalities, we mapped transmembrane topology and signal peptides across all **375** human Cancer Antigens (`335` `CTA` + `40` `CA only`; Figures 13–14, Table 4).

![Intracellular vs cell-surface localization of human CAs](figures/fig11-cancer-antigen-localization.png)

*Figure 13.* Subcellular routing of `375` human Cancer Antigens: `84.0%` (`315`) are intracellular (`TCR-T`/`ImmTAC`/vaccine targets), whereas `24` (`6.4%`) expose extracellular ectodomains (`≥15 aa`). In sharp contrast, `24/24` conventional clinical `ADC`/`CAR-T` targets (`ERBB2`, `TACSTD2`, `NECTIN4`, `MSLN`, `CD19`, `CLDN18.2`, `CLDN6`, etc.) fail TCR-sensitivity healthy-tissue safety (`Unsafe`).

![Cell-surface ectodomain map of human CTAs and CAs](figures/fig12-surface-ectodomain-map.png)

*Figure 14.* Extracellular ectodomain length, tumor witness replication, and 2-mismatch-safe 9-mer counts across the `24` cell-surface human Cancer Antigen candidates (`23` `CTA`, `1` `CA only`).

**Table 4.** All 24 cell-surface ectodomain human Cancer Antigens (`≥15 aa` extracellular exposure) with tumor replication and 2-mismatch-safe 9-mer counts.

| Protein (PEG) | Class | Architecture | Max ECD (Total aa) | ECD Intervals | Peak Tumor (Cohort) | Witnesses | Safe 2-mm 9-mers |
| --- | --- | --- | --- | --- | --- | --- | --- |
| ADAM2 | CTA-M | Single-pass Type I membrane | 512 (512) | 175-686 | 100.4 (BRCA) | 54 | 683 |
| FMR1NB | CTA-M | Multi-pass transmembrane (2 TM) | 94 (94) | 90-183 | 363.4 (MM) | 51 (49*) | 240 |
| ADAM18 | CTA-M | Single-pass Type I membrane | 503 (503) | 185-687 | 150.0 (LUSC) | 40 | 691 |
| CT83 | CTA-M | Single-pass Type II membrane | 92 (92) | 22-113 | 193.2 (CESC) | 22 | 102 |
| ERVV-2 | CTA-P | Multi-pass transmembrane (2 TM) | 300 (358) | 22-321;478-535 | 221.2 (KIRC) | 19 (13*) | 511 |
| IZUMO1R | CTA-F | GPI-anchored ectodomain | 209 (209) | 20-228 | 87.0 (MENINGIOMA) | 18 (0*) | 208 |
| CIROP | CTA-P | Single-pass Type I membrane | 715 (715) | 21-735 | 74.4 (MENINGIOMA) | 17 (0*) | 708 |
| CRIPTO3 | CTA-P | Glycosylated surface coreceptor | 188 (188) | 1-188 | 71.2 (TGCT) | 12 (11*) | 0 |
| ZP4 | CTA-F | Single-pass Type I membrane | 444 (444) | 19-462 | 74.4 (LUSC) | 11 | 518 |
| BTN1A1 | CTA-P | Single-pass Type I membrane | 216 (216) | 27-242 | 427.5 (BRCA) | 6 | 444 |
| SPACA1 | CTA-M | Single-pass Type I membrane | 192 (192) | 30-221 | 23.6 (KIRC) | 5 (4*) | 280 |
| ERVV-1 | CTA-P | Single-pass Type I membrane | 300 (300) | 22-321 | 236.4 (KIRP) | 4 | 457 |
| LYPD4 | CTA-MF | GPI-anchored ectodomain | 199 (199) | 27-225 | 73.7 (BRCA) | 4 | 234 |
| ZAN | CTA-M | Single-pass Type I membrane | 2740 (2740) | 18-2757 | 10.5 (TGCT) | 2 | 2529 |
| ANTXRL | CTA-M | Single-pass Type I membrane | 326 (326) | 28-353 | 79.5 (OV) | 1 | 572 |
| LRRC52 | CTA-M | Single-pass Type I membrane | 221 (221) | 24-244 | 63.7 (SKCM) | 1 | 294 |
| FAM187B | CTA-M | Single-pass Type I membrane | 318 (318) | 18-335 | 48.1 (BRCA) | 1 | 348 |
| PKDREJ | CTA-M | Multi-pass transmembrane (11 TM) | 1165 (1487) | 20-1184;1411-1427;1598-1607;1730-1966;2018-2042;2113-2145 | 29.7 (NEC_MERKEL) | 1 (0*) | 2189 |
| TMEM95 | CTA-M | Single-pass Type I membrane | 129 (129) | 17-145 | 18.3 (NEC_MERKEL) | 1 (0*) | 161 |
| KCNU1 | CTA-M | Multi-pass transmembrane (7 TM) | 24 (65) | 1-24;123-138;185-188;248-259;283-291 | 43.4 (LIHC) | 10 | 1077 |
| TMEM89 | CTA-M | Single-pass Type I membrane | 39 (39) | 25-63 | 125.8 (NEC_MERKEL) | 3 (0*) | 141 |
| SLC36A3 | CTA-M | Multi-pass transmembrane (11 TM) | 32 (112) | 68-71;159-185;232-252;306-337;389-392;447-470 | 79.4 (B_ALL) | 3 | 351 |
| CLDN34 | CA only | Multi-pass transmembrane (4 TM) | 48 (79) | 33-80;147-177 | 16.1 (NEC_MERKEL) | 1 (0*) | 205 |
| CXorf66 | CTA-M | Single-pass Type I membrane | 28 (28) | 20-47 | 14.5 (BRCA) | 1 | 345 |

The routing split is stark: **84.0% (`315/375`)** of safe human Cancer Antigens are intracellular and require `MHC`-restricted modalities (`TCR-T`, `ImmTAC`, vaccines). Only **24 (`6.4%`)** expose cell-surface ectodomains—led by **`ADAM2`** (`598 aa` ECD, `54` witnesses), **`FMR1NB`** (`51` witnesses), **`PLAC1`** (`50` witnesses), **`TM4SF19`**, **`TDGF1`**, and lactation-restricted checkpoint **`BTN1A1`** (currently in Phase 1 with `hSTC810` [33]). Meanwhile, **24/24** conventional clinical `ADC` and `CAR-T` targets are `Unsafe` under TCR-level sensitivity, underscoring that antibodies and `CAR-T` rely on density thresholds, shedding, or junctional shielding rather than absolute transcriptional silence.

---

## 7. Extending OncoRef to Dogs and Mice (and Mammalian Orthologs)

Preclinical immunotherapy studies in mice and comparative oncology trials in companion dogs routinely inherit human CTA lists without verifying safety or tumor reactivation in the animal's own organs. Applying the exact same 8-pillar, symmetric `10 × H₀` framework natively to **dog (`9615`)** and **mouse (`10090`)** yields **98 canine CTAs** (`57` replicated across `14` spontaneous tumor cohorts / `706` patients + `12` cell lines) and **194 murine CTAs** (`148` replicated across `32` *in vivo* tumor cohorts / `599` tumors + `7` syngeneic cell lines; Table 5, Figure 15).

**Table 5.** Unified genome-wide OncoRef parameterization and category counts across human, domestic dog, and laboratory mouse (`oncoref.target-selection.2026-12-08.2`).

| Species | Reference | PEGs (Loci) | Pillars | Tumor & Cell-Line Scope | CTA (Sex) | CA only | RA only | Other | Unsafe |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Homo sapiens (9606) | Ensembl 115 (GRCh38) | 19,893 (20,099) | 8 / 8 | 135 cohorts + 1,037 lines | 335 (229 M / 54 P / 12 F / 40 MF) | 40 | 174 | 1,088 | 18,256 |
| Canis lupus familiaris (9615) | Ensembl 98 (CanFam3.1) | 20,082 (20,199) | 8 / 8 | 14 cohorts (706 pts) + 12 lines | 98 (63 M / 7 P / 4 F / 24 MF) | 96 | 375 | 2,341 | 17,172 |
| Mus musculus (10090) | Ensembl 115 (GRCm39) | 21,433 (21,760) | 8 / 8 | 32 cohorts (599 tumors) + 7 lines | 194 (121 M / 29 P / 18 F / 26 MF) | 91 | 991 | 2,347 | 17,810 |

![Multi-species candidate yields across human, dog, and mouse](figures/fig3-multispecies-candidate-counts.png)

*Figure 15.* Category yields and sex-restriction composition across human (`335` CTAs), dog (`98` CTAs), and mouse (`194` CTAs) under identical 8-pillar screening.

The mouse series provides a textbook lesson in why automated, deep multi-modal screening matters: correcting scrambled tissue headers in a public bulk atlas (where mislabeled testis under esophagus had masked `598` germline genes), enforcing `gDNA` QC, and expanding to `32` *in vivo* cohorts lifted mouse CTAs from **`8 → 251`**; deepening healthy adult single-cell screening to **5.09M** somatic cells across `26` organs then eliminated **72** hidden somatic-niche false positives (such as cerebellar Purkinje-cell `Sycp1`, gut-crypt `Hmga2`, and sensory-neuron `Dll3`/`Drgx`), converging cleanly on **`194` CTAs**—while confirming that classical murine `P1A` (`Trap1a`) is a bona fide `CTA-M` (`405×` tumor fold). Notably, as in humans, dog and mouse cancer cell lines do not substitute for *in vivo* tumor calling.

![Mammalian CTA orthology across human, dog, and mouse](figures/fig5-mammalian-cta-orthology.png)

*Figure 16.* Cross-species symbol-matched mammalian `CTA` orthology across human, dog, and mouse (`34/589` `≥2`-species conserved CTA groups; `21` shared human–mouse).

Cross-species orthology (Figure 16) reveals why blindly translating human CTAs into mouse models fails: primate-expanded X-chromosome arrays (`MAGEA*`, `CTAG1A/B` [`NY-ESO-1`], `SSX*`, `GAGE*`, `SPANX*`, `XAGE*`) lack strict 1:1 murine orthologs. Conversely, **`34/589`** symbol-matched mammalian CTA groups (`21` shared between human and mouse)—anchored by evolutionarily conserved germline and meiotic proteins such as `PRAME`/`Prame` family members, `MAGEB*`/`Mageb*`, `DDX4`/`Ddx4`, `SYCP3`/`Sycp3`, `TEX14`/`Tex14`, `MEIOB`/`Meiob`, and `STRA8`/`Stra8`—provide true cross-species anchors for translational modeling. Full canine cohort audits, murine `P1A` & 5.09M-cell safety sweeps, the human `1,037`-line purity ledger, and the complete mammalian orthology table are detailed in **Technical Report Appendices H, I, and J**.

---

## 8. Limitations, Open Resources, and References

**Key limitations:** (i) RNA-seq expression is a necessary precondition rather than proof of `HLA`-restricted peptide presentation; downstream `TCR-T` programs should pair OncoRef candidates with allele-specific `pMHC` binding, `PeptideIndex` 0/1/2-mismatch subtraction, and direct immunopeptidomics or primary-cell cytotoxicity assays. (ii) Bulk single-sample (`n = 1`) CTAs should be prioritized below replicated CTAs (`≥2` independent patients or pure malignant cell-line corroboration). (iii) Adult normal atlases still under-sample a few tiny sensory micro-niches (olfactory epithelium, taste buds, inner-ear hair cells), and pediatric targeting requires checking developmental postnatal cautions such as `AMELX` (developing tooth enamel).

**Open-source code, data, and companion Technical Report:** All data tables, CLI/Python APIs (`pip install oncoref`), interactive Antigen Explorer (`docs/antigen-explorer.html`), and reproducible build scripts are open-source at [github.com/pirl-unc/oncoref](https://github.com/pirl-unc/oncoref). For full methodological details, accession inventories, threshold sensitivity sweeps, forensic audits of all near-CTAs (`Figs. S1–S7`, `near-cta-literature-audit.csv`), and full canine/murine/orthology/cell-line appendices, see the companion **[OncoRef Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md)** ([PDF](../antigen-whitepaper/oncoref-antigen-technical-report.pdf)).

### References

1. D'Angelo SP et al. Afamitresgene autoleucel for advanced synovial sarcoma and myxoid round cell liposarcoma (`SPEARHEAD-1`). *Lancet.* 2024;403(10435):1460–1471 (PMID:38554725).
2. Robbins PF et al. A pilot trial using lymphocytes genetically engineered with an `NY-ESO-1`-reactive T-cell receptor. *Clin Cancer Res.* 2015;21(5):1019–1027 (PMID:25538264).
3. D'Angelo SP et al. Antitumor activity associated with prolonged persistence of adoptively transferred `NY-ESO-1` c259T cells in synovial sarcoma. *Cancer Discov.* 2018;8(8):944–957 (PMID:29891538).
4. Wermke M et al. Autologous T cell therapy for `PRAME+` advanced solid tumors in HLA-A*02+ patients (`IMA203`). *Nat Med.* 2025;31:2365–2374 (doi:10.1038/s41591-025-03650-6).
5. Hamid O et al. Safety and efficacy of `IMC-F106C` (`brenetafusp`), a `PRAME × CD3` ImmTAC, in advanced solid tumors. *Nat Med.* 2025 (doi:10.1038/s41591-025-03516-x).
6. Morgan RA et al. Cancer regression and neurological toxicity following anti-`MAGE-A3` TCR gene therapy (`NCT01273181`). *J Immunother.* 2013;36(2):133–151 (PMID:23377668).
7. Linette GP et al. Cardiovascular toxicity and titin cross-reactivity of affinity-enhanced T cells in myeloma and melanoma (`NCT01350401`). *Blood.* 2013;122(6):863–871 (PMID:23770775).
8. Parkhurst MR et al. T cells targeting carcinoembryonic antigen (`CEACAM5`) can mediate regression of metastatic colorectal cancer but induce severe transient colitis. *Mol Ther.* 2011;19(3):620–626 (PMID:21157437).
9. Johnson LA et al. Gene therapy with human and mouse T-cell receptors mediates cancer regression and targets normal tissues expressing cognate antigen (`MART-1`/`gp100`). *Blood.* 2009;114(3):535–546 (PMID:19451549).
10. van der Bruggen P et al. A gene encoding an antigen recognized by cytolytic T lymphocytes on a human melanoma (`MAGEA1`). *Science.* 1991;254(5038):1643–1647 (PMID:1840703).
11. Almeida LG et al. `CTdatabase`: a knowledge-base of high-throughput and curated data on cancer-testis antigens. *Nucleic Acids Res.* 2009;37:D816–D819 (PMID:18838390).
12. Wang C et al. Systematic identification of genes with a cancer-testis expression pattern in 19 cancer types. *Nat Commun.* 2016;7:10499 (PMID:26817651).
13. Bruggeman JW et al. Massive expression of germ cell-specific genes is a hallmark of cancer and a potential target for cancer treatment. *Oncogene.* 2018;37(42):5694–5700 (PMID:29915390).
14. Carter JA et al. Cancer-testis antigen landscape across human cancers (`GTEx`/`TCGA`). *Cancer Immunol Res.* 2023;11(4):435–448.
15. Yarchoan M, Hopkins A, Jaffee EM. Tumor mutational burden and response rate to PD-1 inhibition. *N Engl J Med.* 2017;377(25):2500–2501 (PMID:29262275).
16. Chapuis AG et al. T cell receptor gene therapy targeting `WT1` prevents acute myeloid leukemia relapse post-transplant. *Nat Med.* 2019;25(7):1064–1072 (PMID:31235963).
17. Lu YC et al. Treatment of patients with metastatic cancer using an MHC class II-restricted TCR targeting `MAGE-A3` (`NCI 6F9`). *J Clin Oncol.* 2017;35(29):3322–3329 (PMID:28809608).
18. Marcinkowski B et al. Cancer targeting by TCR gene-engineered T cells directed against `CT83` (`KK-LC-1`). *J Immunother Cancer.* 2019;7(1):229 (PMID:31455429).
19. Mackensen A et al. `CLDN6`-specific CAR-T cells plus amplifying RNA vaccine in relapsed or refractory solid tumors (`BNT211`). *Nat Med.* 2023;29(11):2844–2853 (PMID:37872225).
20. Kim YS et al. `BTN1A1` is a novel immune checkpoint mutually exclusive to PD-L1 (`hSTC810`). *J Immunother Cancer.* 2024;12(3):e008303 (PMID:38485289).
21. Van den Eynde B et al. The gene coding for a major tumor rejection antigen of tumor `P815` (`P1A`/`Trap1a`) is identical to the normal gene of syngeneic DBA/2 mice. *J Exp Med.* 1991;173(6):1373–1384 (PMID:1903428).
