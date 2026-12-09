# Defining Cancer–Testis Antigens in Humans, Dogs, and Mice

Screening healthy tissues, tumors, and reproductive organs to find safe immunotherapy targets

**December 2026** · **OncoRef v1.65.0** (`oncoref.target-selection.2026-12-08.2`) · [Download PDF](oncoref-antigen-preprint.pdf) · [LaTeX source](oncoref-antigen-preprint.tex) · [Full Technical Monograph & Evidence Atlas](../antigen-whitepaper.md) · [Monograph PDF](../antigen-whitepaper/oncoref-antigen-whitepaper.pdf) · [Surface topology CSV](tables/candidate-surface-topology.csv)

## Abstract

**Background:** Cancer–testis antigens (`CTAs`) are proteins normally restricted to germ cells or placenta and reactivated in tumors, making them prime targets for `TCR-T`, `ImmTAC`, vaccine, and antibody therapies. Yet across **149** published studies nominating **2,233** human protein groups, prior lists rarely agree because they mixed incompatible RNA units, missed rare vital cells diluted in bulk biopsies, treated sex- and pregnancy-specific organs as static rules, and transferred human gene labels onto animal models without checking animal tissues.

**Methods:** We built **OncoRef** (policy `oncoref.target-selection.2026-12-08.2`), a four-stage screen applied identically to any mammal using native species data. It (i) collapses identical-sequence paralogs into protein-equivalence groups (`PEGs`) while checking all splice isoforms for `≥95%` 9-mer overlap with `Unsafe` proteins; (ii) tests bulk RNA, donor-resolved single-cell UMI, sorted immune subsets, and IHC/mass spectrometry in their own native units across four organ-safety tiers (`Vital`, `Protected`, `Manageable`, `Disposable`); (iii) requires `≥10 × H₀` enrichment over $H_0 = \max(N, D, 1\text{ TPM})$ in real *in vivo* tumors (`CA`) and reproductive/embryo compartments (`RA`), defining `CTA = CA ∩ RA` while keeping lab cell lines separate; and (iv) routes targets by patient anatomy (`HostContext`), 0/1-mismatch self-peptide subtraction, and surface ectodomain topology.

**Results:** Screening **19,893** human, **20,082** dog, and **21,433** mouse `PEGs` across all 8 native pillars yields **335 human** (`257` in `≥2` tumor observations, `225` across `≥2` identified patients), **98 dog** (`57` replicated), and **194 mouse** (`148` replicated) `CTAs` (**96.4%**, **94.9%**, and **89.7%** ectopic). The mouse series provides the clearest demonstration of what automated screening catches and what sparse atlases miss: fixing scrambled organ headers in `GSE219045` (mislabeled testis under esophagus had excluded `598` germline genes), tightening `gDNA` QC, and expanding to `32` *in vivo* cohorts (`599` tumors) lifted mouse `CTAs` from **`8 → 251`**; expanding healthy adult single-cell screening to **5.09M** somatic cells across `26` organs then removed **72** hidden somatic-niche false positives (including cerebellar Purkinje-cell `Sycp1`, gut-crypt `Hmga2`, and sensory-neuron `Dll3`/`Drgx`), bringing the catalog to **`194`** (`34/589` symbol-matched `≥2`-species `CTA` groups; `21` human–mouse). In humans, **78.8% (`1,760/2,233`)** of published nominations fail healthy-tissue safety; male-only `CTA-M` (`229`) outnumbers female-only `CTA-F` (`12`) by **19.1:1** alongside **54** pregnancy-only `CTA-P` targets. Against **17** clinical `TCR-T`/`ImmTAC` trial regimens, gene-level gates flag both fatal off-target `MAGEA3` trials and all four on-target toxicity targets while retaining `5/5` safe active `CTA` trials. Across **375** human `CAs`, **84.0%** (`315`) are intracellular and **24 (`6.4%`)** expose cell-surface ectodomains (`11` in `≥5` tumors), whereas **24/24** conventional `ADC`/`CAR-T` surface targets are `Unsafe` at TCR sensitivity. Across `10,796` human tumors, the estimated share of US cancer mortality represented by tumors with at least one RNA-positive `CTA` is **37.0% at `≥p90`** and **27.6% at `≥p95`** (`41.2%` and `31.1%` of incidence), complementing high-`TMB` checkpoint blockade.

---

## Graphical Abstract

![How OncoRef classifies antigens across modalities and species](figures/graphical-abstract.png)

*Graphical Abstract.* Real-data overview of OncoRef's multi-modal healthy-tissue safety screen (bulk tissue RNA, single-cell RNA, and IHC), proteome-wide attrition (`19,893 → 18,256 Unsafe / 1,637 remain`), 2D `Tumor × Testis` symmetric `10 × H₀` quadrant partitioning across real human anchor proteins, and final candidate yields across human, dog, and mouse.

---

## 1. Introduction

Cancer immunotherapy must destroy tumor cells without damaging healthy organs. Engineered T-cell receptor therapies (`TCR-T`) and soluble TCR drugs (`ImmTACs`) can see fragments of proteins from *inside* the cell once they are chopped up and displayed on `MHC` molecules (`pMHC`). Because a T cell can trigger on just a handful of `pMHC` copies per cell, these drugs have shrunk hard-to-treat solid tumors by targeting `MAGEA4` (`afamitresgene autoleucel`), `NY-ESO-1`/`CTAG2` (`letetresgene autoleucel`), and `PRAME` (`IMA203`, `brenetafusp`) [1–5].

That same hair-trigger sensitivity can be lethal when healthy cells make the target—or a close look-alike. In clinical trials, one `MAGEA3`-directed `TCR-T` therapy caused fatal brain injury by cross-reacting with `MAGEA12` in rare brain cells (`NCT01273181`) [6]. Another `MAGEA3` TCR caused fatal heart failure within days by cross-reacting with heart muscle `Titin` (`TTN`, `NCT01350401`) [7]. Other trials triggered severe colitis against normal gut `CEACAM5` [8] and eye inflammation plus hearing loss against pigment-cell proteins `MART-1` (`MLANA`) and `gp100` (`PMEL`) [9].

To avoid healthy tissues, researchers have long searched for **Cancer–Testis Antigens (`CTAs`)**—proteins normally active in sperm, eggs, or placenta and switched back on in cancer. Early screens tested 12–16 whole organs with RT-PCR (`CTDatabase`) or compared tumor RNA against bulk medians from whole-organ atlases like GTEx [10–14]. Putting together **149** published CTA, oncofetal, early-embryo (`ZGA`), and placental gene lists gives **2,233** proposed human protein groups, yet these lists contradict one another for four basic reasons:

1. **Mixing scales and hiding rare cells in bulk organs:** Combining incompatible RNA units (`TPM`, `nTPM`, microarrays, and single-cell counts) warps cutoffs. Worse, grinding up a whole organ dilutes tiny cell populations (`<1%` of the tissue)—such as hormone neurons in the hypothalamus (`GALP`), retinal interneurons (`BHLHE23`), inner-ear hair cells (`CIB3`, `OCM2`), pancreatic islets (`HES3`), or individual smell receptors (`OR*`)—by `50–1,000×` below bulk limits.
2. **Lab and sequencing artifacts:** Large RNA atlases suffer from sample cross-talk on sequencing flowcells and pipetting splashes between plates, leaking testis or pancreas RNA into brain or heart samples. Single-nucleus RNA sequencing (`snRNA-seq`) also picks up unfinished nuclear RNA spilling over from busy neighboring genes (`PABIR2 → PLAC1`, `EPO → ZAN`, `ARHGAP6 → AMELX`, `NOP10 ↔ NUTM1`). Meanwhile, degraded tumor biopsies can leak genomic DNA (`gDNA`), creating fake signals for single-exon germline and smell-receptor genes.
3. **Confusing biology with the patient in front of you:** Calling a prostate or milk protein (`SEMG2`, `CSN2`, `LALBA`) strictly "safe" or strictly "unsafe" ignores real anatomy. Whether that organ is at risk depends on whether the patient is male, female, pregnant, nursing, or has already had that organ removed.
4. **Copying human gene names straight onto animals:** Preclinical mouse studies and veterinary dog studies often assume a human CTA is also a CTA in animals. That ignores rapid evolution of primate X-chromosome gene families, anatomical differences between species, and shifting gene names across genome builds.

Here we describe how **OncoRef** (`v1.65.0`, policy `oncoref.target-selection.2026-12-08.2`) fixes all four problems across humans, dogs, and mice. We test how sensitive the rules are to cutoffs and sample replication, check `2,233` published nominations, review every `CA only` protein, calibrate against `17` clinical `TCR-T` trial regimens, and map which targets sit on the cell surface. Full cohort tables, 35 standalone figures, and gene-level case studies are in the companion [Full Technical Monograph & Evidence Atlas](../antigen-whitepaper.md) ([PDF](../antigen-whitepaper/oncoref-antigen-whitepaper.pdf)).

---

## 2. How OncoRef Screens Antigens

![OncoRef four-stage antigen screening pipeline](figures/fig1-pipeline-architecture.png)

*Figure 1.* OncoRef's four-stage screening pipeline (`Stage 0` grouping identical proteins through `Stage 3` symmetric `10 × H₀` enrichment), followed by patient-specific organ protection (`HostContext`) and peptide self-subtraction (`PeptideIndex`).

### 2.1 Grouping Identical Proteins and Cleaning Sequencing Artifacts (`Stage 0`)

Many cancer–testis gene families sit in repeated clusters where two or more genes produce the exact same amino-acid sequence (`CTAG1A/CTAG1B` both make `NY-ESO-1`; the same holds for `MAGEA2/MAGEA2B`, `GAGE*`, `SPANX*`, `CT45A*`, `PRR20A–E`, and `BPY2/B/C`). Scoring each gene separately splits RNA reads across copies—hiding both normal-tissue danger and true tumor levels—and falsely flags identical twins as "off-target matches." For each species, OncoRef merges genes with identical canonical protein sequences into one **Protein-Equivalence Group (`PEG`)** and sums their RNA reads *inside each biopsy* before summarizing donors. At the same time, it keeps **all** annotated splice isoforms (`245,535` human, `45,036` dog, and `66,037` mouse proteins) to check whether `≥95%` of a candidate's 9-amino-acid peptides appear in any `Unsafe` protein (and groups `≥90%`-identical repeat arrays like `D4Z4`/`DUX4` and `VCX` symmetrically). Under the current strict 20-amino-acid sequence check, **`563` human PEGs**—mainly selenoproteins containing selenocysteine (`U`) and genes with non-AUG start codons—stay visible in the catalog but are held back until full 21-amino-acid, all-isoform modeling is promoted.

Before applying any expression cutoff, OncoRef cleans three common sequencing artifacts:

- **Removing cross-sample bleed in GTEx:** Across **18,637** GTEx v11 healthy-tissue libraries (`52` tissues, `946` donors: `311 XX`, `635 XY`), linear deconvolution using `342` tissue-specific marker genes catches `2` swapped organ tubes and strips out `201` plate-pipetting splashes, `100,287` flowcell index-hopping pairs, `225` same-donor autopsy carryovers, and `16,058` muscle/lining boundary overlaps.
- **Catching genomic DNA (`gDNA`) and normal-testis admixture:** Any library where `>2.5%` of olfactory-receptor genes exceed `5 TPM` fails `gDNA` quality control. In animal datasets with fewer than `200` measured olfactory-receptor genes, the check fails closed (`NaN`) instead of pretending zero contamination. Likewise, testicular cancer (`TGCT`) biopsies mixed with normal sperm-producing tubules cannot act as a gene's only tumor evidence (`BOD1L2`, `PGK2`, and `TSSK2` stay `RA only` unless an unmixed tumor also reaches `10 × H₀`).
- **Separating nuclear readthrough from real protein-making mRNA:** In single-nucleus RNA data, an active somatic gene can read past its stop point into a quiet neighbor (`PABIR2 → PLAC1`, `EPO → ZAN`, `NOP10 ↔ NUTM1`, or salivary-cluster spillover onto `CSN2`). When a signal appears only in unspliced nuclear RNA—with zero cytoplasmic/bulk RNA and zero antibody staining—OncoRef marks it as a `nuclear_only` caution rather than falsely banning the target.

### 2.2 Four Organ-Safety Tiers Without Mixing Measurement Scales (`Stage 1`)

Every healthy adult non-reproductive organ and immune cell type is placed in one of four clinical safety tiers based on how severe and reversible on-target cell killing would be:

1. **`Vital` (bulk RNA limit `≤ 4.0` native TPM/nTPM):** Brain regions, spinal cord, pituitary, retina, inner-ear sensory hair cells, pain/sensory nerve ganglia, peripheral nerve, heart, skeletal and smooth muscle, lung, liver, kidney, adrenal gland, pancreas, small intestine, bone, blood-vessel lining, blood stem cells, platelets, and regenerating gut-crypt stem cells (such as undifferentiated colon crypt cells). Destroying these cells can be fatal or cause permanent organ failure.
2. **`Protected` (bulk RNA limit `≤ 8.0` native TPM/nTPM; `2×` Vital):** Differentiated colon/rectum lining cells, stomach, esophagus, bladder, skin epidermis, cornea, salivary glands, spleen, lymph node, and mature T cells, NK cells, monocytes, macrophages, and neutrophils.
3. **`Manageable` (review hold above `16.0`, `Unsafe` above `128.0`):** Mature B cells (replaceable clinically with IVIG, as in `CD19`/`BCMA` therapies) and thyroid gland (hormonally replaceable with thyroid pills, including calcitonin-making C-cells).
4. **`Disposable` (`D`, capped at `≤ 32.0`):** Hair-follicle shaft cells and non-eye skin pigment cells (hair loss or vitiligo is clinically acceptable in advanced cancer), gallbladder, tonsil, appendix, fat tissue, and involuted adult thymus (tracked separately because thymic epithelial cells intentionally sample body proteins via `AIRE` to train T cells).

**OncoRef never converts or averages incompatible units.** Each assay is tested in its own native scale, and any confirmed adult `Vital` or `Protected` breach marks the protein **`Unsafe`**:

- **Bulk organ and sorted immune RNA:** We use the 95th percentile across healthy donors (`GTEx v11`, `HPA v23` tissues and immune cells, `DICE` 15 immune subsets, `Monaco` 29 immune subsets) against the `4 / 8 / 16–128 / 32` limits. Only in humans—where `HPA v23` systematically stains `45` normal organs with antibodies (`IHC`)—does a clean `not_detected` stain with an `Approved` (`2×`), `Supported` (`4×`), or `Enhanced` (`8×`) antibody relax a borderline RNA cutoff. In dogs (mass spectrometry) and mice (literature staining), positive protein data can exclude a gene, but missing protein data never relaxes RNA limits.
- **Single-cell RNA (`UMI` counts per donor):** Across `452` human `CELLxGENE` datasets plus the `Siletti` adult brain atlas (`human`), **8** healthy adult dog whole-cell 10x atlases across **5** organs (lung `E-MTAB-14296`, duodenum `GSE254005`, bone marrow + `CD34+` HSPCs `GSE291209`, neuroretina `GSE271945`, three independent PBMC cohorts `GSE225599`/`GSE301630`/`GSE313451`, and Beagle T cells `GSE218355`), and **5.09 million** adult somatic mouse cells (`Tabula Muris` + `3.43M` `CELLxGENE Census` + `1.41M` `Allen Brain Cell Atlas WMB-10Xv3` across `9` subcortical/hindbrain/cerebellar regions + `253.6k` non-B cells from `14` healthy WT GEO organ atlases spanning `26` Vital/Protected organs, with `tabula_muris_consortium` and `allen_mouse_brain_consortium` donor deduplication), stray single-molecule (`1 UMI`) droplets never exclude a target. Calling a gene `Unsafe` requires `≥10` cells and `≥1.0%` multi-molecule (`≥2 UMI`) cells replicated across `≥2` studies and `≥3` donors (or `≥5.0%` in one study; `2×` higher in `Protected` cells).

### 2.3 Eligibility Checks and the 10-Fold Enrichment Rule (`Stages 2 and 3`)

Proteins that pass `Stage 1` healthy-tissue safety must clear three `Stage 2` eligibility checks before we score tumor enrichment: enough normal-tissue measurements to trust silence (`Other:Review` if coverage is missing or paralog mapping is ambiguous), `<95%` 9-mer peptide overlap with `Unsafe` proteins (`Other:Sequence`), and coverage of the protein's actual home organ. All unvalidated **smell and taste GPCRs** (`OR*`, `TAAR*`, `TAS1R*`, `TAS2R*`, `VN1R*` in human; `COR*`/`OR*` in dog; `Olfr*`/`Vmn*r*` in mouse) are turned on in only `~0.1%` of sensory neurons—diluting `~1,000×` in whole-tissue RNA—so OncoRef uniformly holds them out of `CA` and `CTA` (`Other:Unscreened tissue` or `RA only`).

In `Stage 3`, we set one shared healthy adult baseline, $H_0 = \max(N, D, 1.0\text{ TPM})$, using the highest normal (`N`) and disposable (`D`) tissue levels (floored at `1.0 TPM`):

$$\text{CA} = \{g \in \mathcal{E} : T_{\max,\text{in vivo}}(g) \ge 10 \cdot H_0(g) \land \neg\text{unmeasured\_home}(g)\}, \qquad \text{RA} = \{g \in \mathcal{E} : R_{\text{supp}}(g) \ge 10 \cdot H_0(g) \lor \text{protamine\_diluted\_germline}(g)\}, \qquad \text{CTA} = \text{CA} \cap \text{RA}$$

The direct `≥10 × H₀` native-TPM rule reproduces **330** of the **335** released human `CTAs` strictly from expression ratios (`tumor_fold ≥ 10`, `home_tissue != olfactory epithelium`, `reproductive_fold ≥ 10`, incorporating managed spermatogenic `GSE106487`, fetal PGC `GSE86146`, first-trimester/term placenta `GSE247382`/`GSE89497`, adult oocyte `GSE107746`, and preimplantation ZGA `GSE36552`/`GSE44183` TPM atlases). Another **3** early-germline factors diluted in bulk testis by spermatid protamines (**`FOXR2`**, **`PPP4R3C`**, **`SPATA31A3`**) qualify via the audited **protamine-diluted germline route**, and **2** post-gastrulation fetal-organogenesis proteins (**`AMELX`** in fetal tooth enamel `GSE184749` with `pediatric_caution=True`, and **`HOXB1`** in CS12–CS16 neural tube `GSE157329`) qualify via replicated developmental `UMI-CPM`, recovering all **335** released human `CTAs` directly from packaged evidence.

Lab-grown cancer cell lines can never by themselves grant `CA` or `CTA`; they are tracked separately so real *in vivo* patient or animal tumors always drive discovery. For every `CA`, OncoRef records whether it turns on outside its home reproductive organ (`ectopic`) or only in tumors of that same organ (`lineage_retained`), and counts both total tumor observations and deduplicated patient IDs reaching `10× H₀`. Because taking the peak across `135` cohorts can catch one-off outliers, replication matters: among the **335** human `CTAs`, **257 (`76.7%`)** have `≥2` patient-or-sample observations (**175** `≥5`, **140** `≥10`), of which **225 (`67.2%`)** survive strict patient-level deduplication across `≥2` identified patients (**150** `≥5`, **123** `≥10`) while **32** rely on multiple samples from cohorts without patient-level identifiers, and **78 (`23.3%`)** come from a single tumor (`n = 1`). Among the **40** `CA only` proteins, **24 (`60.0%`)** have `≥2` patient-or-sample observations (**17** across `≥2` identified patients) and **16** come from a single tumor. For the `191` human `CAs` stained in HPA tumor pathology, **`159` (`83.2%`)** show positive tumor protein staining (`133` medium or high). Sweeping the pure symmetric enrichment multiplier from `2×` to `50× H₀` strictly from raw expression evidence across all `806` expression-compared human groups (**414** direct CTAs at `5×`, **330** direct / **335** released at `10×`, **227** at `20×`) shows smooth, predictable shifts with no sudden cliff (**Appendix A, Fig. S1 and Table S1**).

![Classification of all 19,893 human protein groups](figures/fig2-human-proteome-partition.png)

*Figure 2.* How all **19,893** human protein groups (**20,099** coding genes in Ensembl 115) sort into final categories under policy `oncoref.target-selection.2026-12-08.2`.

Downstream, `HostContext` splits all `RA` and `CTA` proteins into four mutually exclusive patient-safety groups—male-only (`CTA-M`, passes the female host-organ screen), female-only (`CTA-F`, passes the male host-organ screen), pregnancy/placenta-only (`CTA-P`, absent in non-pregnant, non-nursing adults of both sexes), and shared male/female (`CTA-MF`)—while `oncoref.antigens.annotate_antigens()` attaches non-disjoint biological-origin sub-categories (`G` germline, `Dev` embryo/fetal, `Pl` placenta, `O` adult sex-accessory organs; e.g., `CTA-G` 114, `CTA-G+Dev` 91, `CTA-Dev` 66, `CTA-G+O` 36) plus pediatric and sensory safety-niche cautions (`AMELX` tooth enamel; `n = 1` adult vestibular inner-ear `GSE213796` flags on `CCDC195`/`C1orf232`/`CTXND2`/`ADAD1`/`CIMIP4`, alongside empirical `0/549` clearance in 72,278 postnatal pediatric thymus cells `GSE144870`). For peptide-level screening, `PeptideIndex` removes any 9-mers within 0 or 1 amino-acid mismatch of healthy canonical host proteins and optionally appends empirically translated somatic `Unsafe|Other` uORFs/dORFs/ncORFs via `PeptideIndex.with_somatic_ncorfs()` (`oncoref.ncorf` + `orfdata`, `NCORF_TE_CONTRACT_ID`) to catch hidden non-canonical self-proteome collisions (e.g., `BTN1A1` vs. `BTN3A2` dORF and `ZNF` uORFs).

---

## 3. Comparing Humans, Dogs, and Mice

| Species (Taxon) | Pinned Proteome | PEGs (Loci) | Active Pillars | Tumor & Cell-Line Scope | CTA (Sex Classes) | CA only | RA only | Other | Unsafe |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Homo sapiens (9606) | Ensembl 115 (GRCh38) | 19,893 (20,099) | 8 / 8 | 135 cohorts + 1,037 lines | 335 (229 M / 54 P / 12 F / 40 MF) | 40 | 174 | 1,088 | 18,256 |
| Canis lupus familiaris (9615) | Ensembl 98 (CanFam3.1) | 20,082 (20,199) | 8 / 8 | 14 cohorts (706 pts) + 12 lines | 98 (63 M / 7 P / 4 F / 24 MF) | 96 | 375 | 2,341 | 17,172 |
| Mus musculus (10090) | Ensembl 115 (GRCm39) | 21,433 (21,760) | 8 / 8 | 32 cohorts (599 tumors) + 7 lines | 194 (121 M / 29 P / 18 F / 26 MF) | 91 | 991 | 2,347 | 17,810 |

![Candidate antigens across human, dog, and mouse](figures/fig3-multispecies-candidate-counts.png)

*Figure 3.* Final candidate counts across human (`9606`), dog (`9615`), and mouse (`10090`), with all `8/8` evidence pillars active natively in each species.

### 3.1 Native Data for Each Species

Keeping the math identical while plugging in species-specific anatomy and data lets OncoRef screen humans, dogs, and mice on their own biology:

- **Human (`9606`, `GRCh38` Ensembl 115):** `19,893` `PEGs` (`20,099` genes) screened across deconvolved `GTEx v11` (`52` tissues, including reproductive-age `20–49` female stratification), `HPA v23/v25.1` tissues, brain regions, and `150+` single-cell types, `DICE`/`Monaco`/`HPA` sorted immune cells, `452` `CELLxGENE` + `Siletti` brain single-cell atlases, adult cornea, specialized smell/taste/tooth/bone/hair panels, adult human eggs and granulosa cells (`GSE107746`, `128` libraries), preimplantation (`Petropoulos`) and gastrulation (`Tyser`, `CS7`) embryos, **135** QC-passing patient tumor cohorts, and **1,037** segregated pure malignant human cancer cell lines (`HPA v23` + `DepMap 24Q4`, `human.cell_lines()`).
- **Domestic Dog (`9615`, `CanFam3.1` Ensembl 98 + `RefSeq 106`):** Companion dogs naturally develop osteosarcoma, lymphoma, hemangiosarcoma, bladder cancer, oral melanoma, mammary cancer, glioma, meningioma, and sarcoma with intact immune systems. Anatomically, dogs have no seminal vesicles, bulbourethral glands, or appendix (the prostate is the only male accessory gland, and many female pets are spayed). Across `20,082` `PEGs`, all `8/8` pillars run natively: `Bgee 15.2` (filtered adult RNA-seq excluding 3'-tag PolyA-Seq and stress studies), the `300`-sample `GSE219045` healthy atlas (with dissection-contaminated outliers excluded), `64` normal mammary biopsies (`GSE119810`, split into nursing vs. resting), `7` healthy canine placentas (`GSE126031` mid-gestation/prepartum + `GSE79121` term; `17,494` measured PEGs), healthy canine embryonic gonads (`GSE92283`) and oocytes (`GSE200470`/`GSE256514`), primary dog blood/marrow/organ cohorts, **8** healthy adult dog whole-cell 10x single-cell RNA atlases across **5** organs (`E-MTAB-14296` lung, `GSE254005` healthy duodenum, `GSE291209` bone marrow + separated `CD34+` HSPCs, `GSE271945` neuroretina, `GSE225599`/`GSE301630`/`GSE313451` PBMCs, and `GSE218355` Beagle T cells; biological-lineage aggregation yielding `8,916` established rare-cell PEGs), `MSV000099744` 38-tissue mass spectrometry (corrected for `10%` dominant-channel TMT bleed), **14** malignant spontaneous dog tumor cohorts (`706` tumors, including `GSE95048` primary intracranial meningioma `MNG`; excluding benign adenomas, 3'-tag CEL-seq, quantile-floor matrices, and ultra-low-depth FFPE libraries), and **12** cultured dog cell lines—yielding **98 released `CTAs`** (`57` in `≥2` dogs; `93/98 = 94.9%` ectopic), **96 `CA only`**, and **375 `RA only`**. Expanded whole-cell canine single-cell screening catches bone-marrow HSPC `GCSAML` (`Other:Review`) and lung ciliated/macrophage `LEKR1` (`Unsafe`), while of `14` dog CTAs previously proposed by RT-PCR (`Hindriks 2025`, `Nemec 2019`), only `PRAME` and `SSX6` pass (`6` are `Unsafe` in healthy dog blood, marrow, lung, or brain).
- **Laboratory Mouse (`10090`, `GRCm39` Ensembl 115):** Mice have a `coagulating_gland` alongside seminal vesicles and prostate, lack tonsils and an appendix, and lose male mammary buds before birth (adult male mice have no resting breast tissue). Across `21,433` `PEGs` (`66,037` proteins), clean `Bgee 15.2` somatic RNA (under dual-point `Olfr` `gDNA` QC after quarantining the organ-swapped `GSE219045` mouse spreadsheet) + `ImmGen` + activated `NK`/Treg/macrophage RNA, **5.09 million** adult somatic single cells (`Tabula Muris` + `3.43M` `CELLxGENE Census` + `1.41M` whole-cell `Allen Brain Cell Atlas WMB-10Xv3` across `9` subcortical/brainstem/cerebellar regions + `253.6k` non-B cells across `14` healthy WT GEO organ atlases spanning `26` Vital/Protected organs including esophagus, stomach, pituitary, adrenal, spinal cord, cornea, salivary gland, bone, and trachea), `MGI GXD 6.27` adult protein staining, all `16` reproductive/embryo compartments (including `GSE66582` preimplantation embryos and `GSE347412` WT adult vagina), **32** QC-passing *in vivo* mouse tumor cohorts (`599` tumors across syngeneic grafts, orthotopic gliomas, primary GEMMs, and carcinogen models), and **7** pure cell lines yield **194 released `CTAs`** (`148` replicated in `≥2` mice; `174/194 = 89.7%` ectopic; `121 CTA-M`, `29 CTA-P`, `26 CTA-MF`, `18 CTA-F`—including `Plac1`, `Magea8`, `Magea13`, `Tex19.1`, `Tex13b`, `Pramel13`, `Tdrd1`, `Dmrt1`, `Ccna1`, `Piwil1`, `Ctag2l1`, `Btn1a1`, `Csn2`), **91 `CA only`**, and **991 `RA only`**. Comparing *in vivo* grafts against pure cultured cells (`MC38`, `CT26`, `B16-F10`, `4T1`, `P815`, `EO771`) catches granzymes `Gzmd–g` (`443–2,138 TPM` in grafts vs. `0.08–2.26 TPM` in pure tumor cells) as infiltrating host `NK` killer cells, while the classic mouse tumor antigen `P1A` (`Trap1a`) is held in `Other:Review` due to reported healthy-tissue expression in BALB/c mice [15].

![Real mouse tumors vs. pure cultured cell lines](figures/fig4-mouse-invivo-vs-cell-lines.png)

*Figure 4.* Comparing real *in vivo* mouse tumors against pure cultured mouse cancer cell lines across all **194** released mouse `CTAs` (teal; canonical germline/CTA icons labeled) separates true tumor `CTAs` from infiltrating host `NK`-cell granzymes (`Gzmd–g`, red triangles).

### 3.2 Normal-Atlas Forensics, Cohort Depth, and Evolutionary Divergence

Comparing `CTA` counts across mammals (`335` human vs. `98` dog vs. `194` mouse) depends on **three separate factors**: *(i)* **normal-atlas data quality**, *(ii)* **how many tumors and healthy single-cell atlases are screened**, and *(iii)* **real evolutionary differences** in germline gene families.

Mouse discovery illustrates the first two effects dramatically. Earlier OncoRef builds (`v1.53–v1.60`) found only `8` mouse `CTAs` across `57` baseline tumors. Auditing why canonical germline genes like `Akap4`, `Hormad1`, and `Mael` were flagged `Unsafe` uncovered two hidden errors in public mouse normal atlases: *(1)* the GEO spreadsheet `GSE219045_Mouse_FPKM_table_Mar22.xlsx` has scrambled organ column headers (`Mouse_Female_Esophagus` is actually testis, with `Prm2 = 10,113 TPM` and `Akap4 = 1,095 TPM`, falsely marking `598` pure testis/germline genes `Unsafe`, while `Mouse_Female_Vagina` is skeletal muscle and `Mouse_Male_Testis` is colon—no such swap appears in the companion dog table); and *(2)* `Bgee` study `SRP199494` contained `gDNA`-contaminated somatic libraries sitting at `3.5–4.9 TPM` right below the `5 TPM` `Olfr` cutoff (`10%–29%` of `Olfr` genes `≥ 2 TPM`). Quarantining the scrambled `GSE219045` mouse table, enforcing dual-point `Olfr` `gDNA` QC (`≤ 2.5%` at `≥ 5 TPM` and `≤ 5.0%` at `≥ 2 TPM`), adding clean preimplantation embryo (`GSE66582`) and adult vaginal (`GSE347412`) controls plus zero-restored oviduct (`GSE324827`), and promoting `21` additional *in vivo* GEMM/carcinogen cohorts (`32` cohorts, `599` mice) via `oncoref.species_synonyms` first lifted mouse `CTAs` from `8 → 251`. Expanding adult somatic mouse single-cell screening to **5.09 million** cells (`Tabula Muris` + `3.43M` `CELLxGENE Census` + `1.41M` `Allen Brain Cell Atlas WMB-10Xv3` + `253.6k` non-B cells across `14` healthy WT GEO organ atlases covering `26` organs, with `allen_mouse_brain_consortium` and `tabula_muris_consortium` donor deduplication) then removed **72** net somatic-niche false positives (`251 → 194`, still **24.2-fold** above the `v1.53–v1.60` baseline of `8`), catching cerebellar Purkinje-cell `Sycp1` (`68.6%–95.2%` across all `6` mice in Kozareva 2021, corroborated by `2.83 TPM` mouse bulk brain RNA—a species-specific mouse cerebellar liability absent in human `SYCP1`), gut-crypt stem-cell `Hmga2`, DRG sensory-neuron `Dll3`/`Drgx`/`Tlx3`/`Prdm12`/`Hoxd1`, brainstem/thalamic/serotonergic `Gbx2`/`Lmx1a`/`Fev`/`Sox14`/`Foxb1`/`Olig3`, and corneal/esophageal `Muc21`/`Tmprss11e`/`Sprr2h`/`Pbp2` while cleanly preserving canonical meiotic CTA `Ccna1`.

Comparing released `CTA` labels across species reinforces why screening must use species-specific evidence. Matching human, dog, and mouse `PEGs` by normalized gene symbols and aliases (stripping mouse tandem-copy suffixes such as `.1`/`.2` and preferring a `CTA` when multiple paralogs share a normalized key) yields **589** symbol-matched mammalian `CTA` groups (**Fig. 5**). Of these, **34 / 589 (`5.8%`)** independently qualify as released `CTAs` in `≥2` species—including **21 human–mouse** symbol-matched pairs (`PLAC1`, `TBXT`/`T`, `MAGEA8`, `MAGEA9`, `TEX19`/`Tex19.1`, `DMRT1`, `BTN1A1`, `CER1`, `ESX1`, `H2BC1`, `FSCN3`, `ODF4`), 3-species `CSN2`, and human–dog pairs (`PRAME`, `ADAM2`, `LUZP4`, `PASD1`, `DPPA5`). Another **276 / 589** groups appear in a single species with no cross-species symbol match (reflecting both genuine primate/rodent array expansions such as `NY-ESO-1`, `GAGE*`, `XAGE*`, `SPANX*`, `VCX/Y`, `DUX4`, `Pramel*`, `Rhox*` and nomenclature divergence); we label these explicitly as unmatched by symbol and reserve strict one-to-one orthology claims for phylogenetic gene-tree mapping (as illustrated by single-copy human `TEX19` versus duplicated mouse `Tex19.1`/`Tex19.2`). Crucially, even among cleanly symbol-matched pairs, healthy-tissue safety diverges in both directions (`HORMAD1`, `CLDN6`, `DDX43`, `IGF2BP1` fail human screens while `Sycp1` passes human yet fails adult mouse cerebellar Purkinje cells)—proving that safety must always be checked natively in each species.

![Cross-species concordance of 589 symbol-matched mammalian CTA groups](figures/fig5-mammalian-cta-orthology.png)

*Figure 5.* Cross-species concordance of **589** symbol-matched mammalian `CTA` groups across human, dog, and mouse (matching by normalized gene symbols and aliases; unmatched single-species groups labeled explicitly rather than inferred as lineage-specific without phylogenetic gene trees).

---

## 4. Deep Dive Into Human Antigens

### 4.1 Checking `2,233` Previously Published Candidates

![How 2,233 published CTA nominations score in OncoRef](figures/fig6-published-cta-nominations.png)

*Figure 6.* How OncoRef classifies **2,233** human protein groups nominated across **149** published CTA, oncofetal, and placental studies.

Published CTA lists disagree wildly even before applying single-cell safety checks. Comparing three widely cited genome-wide screens—Wang et al. 2016 (`988` protein groups) [11], da Silva et al. 2017 (`724`) [12], and Bruggeman et al. 2018 (`692`) [13]—yields **1,779** distinct protein groups, of which only **45 (`2.5%`)** appear in all three papers. Even among those 45 consensus genes, **33 (`73.3%`, including `TTK` and `MAGEA3`)** fail adult healthy-tissue safety (`10` remain `CTA`, `2` `Other`).

Across all **149** compiled studies (**2,233** nominated protein groups), OncoRef's multi-assay safety screen removes **1,760 (`78.8%`)** as `Unsafe` and holds **100 (`4.5%`)** in `Other`, keeping **373 (`16.7%`)** as candidates (**253 `CTA`**, **12 `CA only`**, **108 `RA only`**). Meanwhile, the `10 × H₀` rules discover **82 additional `CTAs`** not in prior lists (**335** total). Tighter recent papers (`Seager 2024`, `Chew 2019`, `Carter 2023`, `Loriot 2025`) retain **34%–67% `CTAs`**, whereas broad germ-cell lists are **79%–98% `Unsafe`** because cell-division genes are also active in bone marrow, gut crypts, and dividing immune cells. New literature warnings are logged as dated pending reviews before changing released labels—for example, `TRIM49` (`CTA`) has a dated `2026-11-29` `Unsafe` proposal after reports of protein expression in human retina and retinitis pigmentosa genetics.

### 4.2 Why Male-Only Targets Outnumber Female-Only Targets `19.1` to `1`

![Sex and pregnancy breakdown of 509 human reproductive antigens](figures/fig7-sex-restriction-asymmetry.png)

*Figure 7.* Breakdown of all **509** human `RAs` (**335** `CTAs` + **174** `RA only`) by sex and pregnancy, showing the `19.1:1` male-to-female ratio (`229` `CTA-M` vs. `12` `CTA-F`) and **54** pregnancy-only `CTA-P` targets.

Sorting the **335** human `CTAs` by patient anatomy gives **229 `CTA-M`** (male-restricted, passes the non-pregnant, non-lactating female host-organ screen), **54 `CTA-P`** (pregnancy/placenta/nursing-only, absent in non-pregnant, non-lactating adult men and women), **12 `CTA-F`** (female-restricted, passes the adult male host-organ screen: `ACCSL`, `CPSF4L`, `CSN2`, `DPPA3`, `IZUMO1R`, `KHDC3L`, `LALBA`, `PRR23E`, `TBXT`, `VRTN`, `ZAR1L`, `ZP4`), and **40 `CTA-MF`** (present in adult reproductive organs of both sexes). As a result, **283 `CTAs` (`84.5%`)** pass the host-organ screen for a non-pregnant, non-lactating woman (`CTA-M + CTA-P`), compared with **66 (`19.7%`)** for a man (`CTA-F + CTA-P`).

Auditing **159** classic female reproductive, egg, and breast genes shows that this `19.1:1` gap reflects human biology rather than older female donors in GTEx (it stays just as strong when restricting GTEx to women aged `20–49` and adding `GSE107746` isolated human eggs and granulosa cells):

1. **Adult sperm production versus fetal egg formation:** Adult testes make `~10⁸` sperm every day behind the blood–testis barrier, keeping huge pools of sperm-tail and X-chromosome RNAs turned on throughout adulthood. Adult ovaries hold a tiny fraction (`<0.01%`) of resting eggs inside somatic tissue, and female meiosis (`SPO11`, `SYCP1/3`, `HORMAD1`, `PRDM9`) finishes before birth (putting those genes in `CTA-MF` or `CTA-M`; meanwhile egg-complex genes `OOEP`, `PADI6`, `PATL2`, and `ZAR1` fail normal-tissue safety and `WEE2` lacks `10×` tumor activation).
2. **Shared lining tissues:** Female uterine and fallopian linings share gene programs with lung airways, kidneys, and other ciliated tissues, marking classic gynecologic markers like `OVGP1`, `PAEP`, and `MUC16` (`CA-125`) as `Unsafe`.
3. **Pregnancy versus resting breast:** Genes active only in placenta, early embryo, or nursing breast (`BTN1A1`, `ERVV-1`, `ERVV-2`, `LGALS16`, `DUX4`, `LEUTX`, `CER1`, `CIROP`, `CRIPTO3`) are silent in non-pregnant adults (`<1–2 TPM`) and land in **`CTA-P` (`54` proteins, safe for both non-pregnant sexes)**. Milk proteins (`CSN2`, `LALBA`) retain low background RNA in resting female breast (`CTA-F`, passing the adult male host-organ screen), while placenta-plus-testis genes (`PLAC1`, `XAGE3`) land in `CTA-M`.

### 4.3 What the `66` `CA only` Proteins Actually Do

![Primary-literature review of all 66 baseline CA-only proteins](figures/fig8-ca-only-functional-review.png)

*Figure 8.* Primary-literature review of all **66** baseline `CA only` proteins (`7` moved to `Unsafe`, `6` moved to `Other:Review`, and `53` kept across 5 clear biological groups).

| Disposition / Functional Class | Proteins | Median Tumor Fold | Biological Mechanism & Why R < 10x H0 | Representative Proteins |
| --- | --- | --- | --- | --- |
| Adjudicated -> Unsafe | 7 | 23.4x | Confirmed adult human Vital/Protected somatic micro-niche expression | GALP, BHLHE23, IL36B, ZACN, HES3, OCSTAMP, PROKR1 |
| Adjudicated -> Other:Review | 6 | 13.1x | Unscreened inner-ear/DRG sensory niche, diluted C-cell home, or 100% 1-mm Unsafe paralog | SRMS, OCM2, CIB3, OTOP1, GFRA4, MRGPRG |
| Retained (then 9 -> CTA) | 24 | 17.0x | Spermatocyte/spermatid or AZF/X copy diluted <10x in whole testis (9 promoted to CTA by GSE106487/ZGA; 15 remain CA only) | Promoted: PRDM9, LIPJ, PKDREJ, DCAF8L1, ZNF705D, RBMY1E/B; CA only: RPS4Y2, BPY2/B/C |
| Retained (then 2 -> CTA) | 15 | 20.1x | Hominoid macrosatellite arrays & ZGA duplications (PRR20A-E, FAM90A7 promoted to CTA; 13 remain CA only) | Promoted: PRR20A-E, FAM90A7; CA only: USP17L1/4/7, TRIM51G, C1orf232*, CCDC195* |
| Retained (then 2 -> CTA) | 6 | 99.7x | Fetal tooth enamel & neural/limb homeobox TFs (AMELX [pediatric caution] & HOXB1 -> CTA via UMI-CPM; 4 remain CA only) | Promoted: AMELX, HOXB1; CA only: DBX1 (74 pts), HOXC12, HOXD12, EVX2 |
| Retained: Sub-10x CT-X paralogs | 4 | 29.7x | Canonical Xq28/Xp11/Xp21 cancer-germline loci whose bulk testis RNA sits below 10x N (4 remain CA only) | CSAG3 (401 pts), CSAG2 (65 pts), SSX5 (8 pts), MAGEB17 |
| Retained: Disposable hair KRTAP | 4 | 12.8x | Anagen hair-shaft cortical matrix proteins cleared through Disposable <=32 TPM skin/hair screen (4 remain CA only) | KRTAP20-3, KRTAP21-2, KRTAP21-3, KRTAP6-2 |

A natural question is: **what are `Cancer Antigen only` (`CA \ RA`) proteins doing in a healthy body, and how can a normal human gene jump `≥10×` in tumors without reaching `10×` in reproductive organs or early embryos?** Checking primary biology papers, single-cell atlases, specialized tissue panels, and 1-mismatch paralogs across all **66** baseline `CA only` proteins (`oncoref.ca_only_review`) answered this for every single gene:

- **7 hidden vital/protected cell proteins moved to `Unsafe`:** Each lives in a `<1%` specialized cell type diluted `50–200×` in whole-organ GTEx samples: **`GALP`** (`1,308×` tumor fold; adult human hypothalamus hormone neurons [16] + retina `4.3 nCPM`), **`BHLHE23`** (`110×`; retinal bipolar neurons [17]), **`IL36B`** (`24.7×`; skin and tongue mucosal cytokine [18], taste mucosa `10.27 TPM > 8.0` and esophagus `54.2 nCPM`), **`ZACN`** (`23.4×`; zinc-gated ion channel in pancreas, brain, heart, and nose [19], olfactory `37.87 TPM` and heart cells `56.1 nCPM`), **`HES3`** (`20.5×`; adult pancreatic islet cells controlling insulin release [20]), **`OCSTAMP`** (`20.4×`; bone-resorbing osteoclast fusion protein [21], showing up in bone-tumor biopsies from normal infiltrating osteoclasts), and **`PROKR1`** (`12.9×`; adrenal medulla `10.6 nCPM` and gut smooth-muscle receptor [22]).
- **6 sensory, thyroid C-cell, or near-duplicate proteins held in `Other:Review`:** **`SRMS`** (stomach chief/goblet cells, `0` linked patient IDs), **`OCM2`** (**`100.0%` 1-mismatch 9-mer overlap / `0` safe `≥2-mm` 9-mers** with `Unsafe` `OCM`, plus retinal and inner-ear hair cells [23]), **`CIB3`** (inner-ear balance hair-cell channel subunit [23, 24], missing from GTEx/HPA), **`OTOP1`** (sour-taste and inner-ear proton channel [25], diluted to `0.69 TPM` in whole tongue), **`GFRA4`** (surface receptor on thyroid calcitonin-making C-cells [26]—`Manageable` after thyroidectomy in medullary thyroid cancer `NCT04877613` [27], but held out of pan-cancer `CA`), and **`MRGPRG`** (sensory pain-nerve receptor, `0` linked patient IDs).
- **Developmental/germline resolution (`13` of the `53` promoted to `CTA`, leaving `40` `CA only` proteins):** Integrating OncoRef's SHA-256-pinned spermatogenic (`GSE106487`), preimplantation ZGA (`GSE36552`/`GSE44183`), and fetal tooth/organogenesis (`GSE184749`/`GSE157329`) atlases promoted **`13` of the `53` kept baseline `CA only` proteins into `CTA`**: `PRDM9`, `LIPJ`, `PKDREJ`, `DCAF8L1` (adult spermatogenesis TPM); `ZNF705D`, `PGAM4`, `PRR23C`, `RBMY1E`, `RBMY1B`, `PRR20A/B/C/D/E`, `FAM90A7` (preimplantation ZGA TPM); and `AMELX` (fetal tooth enamel UMI-CPM, flagged `pediatric_caution=True`) plus `HOXB1` (CS12–CS16 neural-tube UMI-CPM). Every one of the **`40` remaining `CA only` proteins** sits cleanly in the same five classes: *(1)* **15 sub-`10×` male germ-cell and sex-chromosome proteins** (`RPS4Y2`, `BPY2/B/C`, `HUS1B`, `SLC35G3`, `CLDN34`, `FUT5`); *(2)* **13 primate pericentromeric repeat-array genes and retrogenes** (`USP17L1/4/7`, `TRIM51G`, `TRIM64C`, plus inner-ear `niche_caution` candidates `C1orf232` and `CCDC195`); *(3)* **4 post-gastrulation fetal homeobox factors silent in adults** (`DBX1` in `74` patients [`niche_caution`], `HOXC12`, `HOXD12`, `EVX2`); *(4)* **4 classic `CT-X` family members** (`CSAG3` in `401` patients, `CSAG2` in `65` patients, `SSX5`, `MAGEB17`); and *(5)* **4 `Disposable` hair-shaft keratins** (`KRTAP20-3`, `KRTAP21-2`, `KRTAP21-3`, `KRTAP6-2`).

---

## 5. Checking Against `17` Clinical T-Cell Therapy Trials

![Healthy-tissue safety ratio across 17 clinical TCR-T and ImmTAC trials](figures/fig9-clinical-tcr-proxy-ratios.png)

*Figure 9.* Strongest healthy-organ or cross-reactive paralog signal relative to OncoRef's cutoff ($\max_m x_m / \tau_m$) across **17** clinical `TCR-T` and `ImmTAC` trial regimens (`tcr_trials.gold_standard()`).

![Retrospective concordance across clinical TCR-T trials](figures/fig10-clinical-tcr-concordance.png)

*Figure 10.* Retrospective concordance summary across fatal toxicity trials (two receptors targeting `MAGEA3`), safe active `CTA` trials (`5/5`), and false-safe misses (`0/2`).

| Target (-> Cross-Hit) | Regimen (HLA) | Clinical Potency | Observed Human Specificity Toxicity | OncoRef Call (Max Ratio) |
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

RNA levels, antibody stains, and peptide similarity are indirect proxies for real T-cell toxicity in patients. To check how well our rules line up with clinical reality, we tested OncoRef retrospectively against **17** clinical `TCR-T` and `ImmTAC` trial regimens (**15** active/potent regimens—including `NY-ESO-1 TBI-1301` as an explicit grade 3 warning benchmark—plus **2** non-potent or pending controls excluded from safety counts). Because these trials helped inform our understanding of edge cases, this is a **retrospective calibration**, not an independent prospective test:

1. **On-target toxicity versus cross-reactivity (`n = 1` fatal primary target gene):** All four targets that caused on-target gut, eye, or inner-ear toxicity (`CEACAM5` `562.9×` colon lining, `MLANA` `451.3×`, `PMEL` `889.1×`, `TYR` `75.3×` eye pigment cells) are caught cleanly by healthy-tissue gates (`grade 3` warning band for `CEACAM5` diarrhea and `MLANA`/`PMEL` hearing loss; `TYR` vitiligo ungraded) [8, 9]. Both trials with **grade 4–5 fatal toxicity** targeted the **same primary gene (`MAGEA3`)** through two different off-target cross-reactions: brain `MAGEA12`/`EPS8L2` [6] and heart `Titin` (`EVDPIGHLY → TTN ESDPIVAQY`, `13,473.4×` heart limit) [7]. At the gene level, OncoRef flags `MAGEA3` as `Unsafe` because of regenerating colon crypt cells (`53.1 nTPM` vs. the `4` `Vital` crypt limit). Yet a third potent MHC-II `MAGEA3` TCR (`NCI 6F9`, `23.5% ORR`, `n = 17`) [32] caused no gut, brain, or heart toxicity. Furthermore, `Titin` differs at `4` of `9` amino acids—far outside a 0/1-mismatch sequence screen—and `MAGEA12` brain RNA (`0.40% ≥2-UMI`) needed qPCR confirmation below the `1.0%` single-cell cutoff. Gene-level screening is therefore a conservative first filter that must always be paired with receptor-level lab tests (such as peptide-scanning and stem-cell-derived organ panels).
2. **Keeping all `5 / 5` safe, active `CTA` trials—and what happens when we withhold `CTAG2` curation:** All five tolerated, active `CTA` regimens remain `CTA` (`<1.0×` across healthy tissues): FDA-approved `afamitresgene autoleucel` (`MAGEA4`, `36.5% ORR` [2]), `letetresgene autoleucel` (`NY-ESO-1` `57.9% ORR` and `CTAG2`/`LAGE-1a` `30.0%` MRCLS / `80%` myeloma `ORR` [1, 3]), `IMA203` (`PRAME` `TCR-T`, `52.5% ORR` [4]) & `brenetafusp` (`PRAME` `ImmTAC` [5]), and `ADP-A2M10` (`MAGEA10`, `9.1% ORR`). Two of these five rely on calibrated rules: `PRAME` needs negative antibody staining to clear low adrenal (`10.93 TPM`) and heart-fibroblast (`12.0 nTPM`) RNA, and `CTAG2` needs both isoform-specific `lete-cel` lung clearance (`LAGE-1a` `ENST00000369585`, leaving `LAGE-1b` unverified) and `Xq28` paralog-attribution review. A 4-run ablation withholding either or both records moves **only `CTAG2`** (`0` of the other `19,892` protein groups change) from `CTA` to `Other:Review`, leaving `4/5` safe `CTA` trials and both `MAGEA3` flags unchanged ([per-regimen ablation CSV](../antigen-whitepaper/clinical-clearance-ablation.csv)):

| CTAG2 lete-cel entry | Xq28 attribution | CTAG2 classification | Other groups changed |
| --- | --- | --- | --- |
| Included | Included | CTA | 0 |
| Included | Withheld | Other:Review | 0 |
| Withheld | Included | Other:Review | 0 |
| Withheld | Withheld | Other:Review | 0 |

3. **Three intentionally conservative `Unsafe` calls:** Three tolerated, active trials target genes OncoRef marks `Unsafe`: `WT1` (`TTCR-C4` `HLA-A*02:01` `RMFPNAPYL`, `100%` 44-month relapse-free survival in AML because kidney cells do not process that exact peptide [31]), `AFP` (`ADP-A2AFP` `FMNKFIYEI`, `9.5% ORR` in liver cancer despite `98.3×` kidney-tubule RNA), and MHC-II `MAGEA3` (`NCI 6F9` [32]). Keeping these genes `Unsafe` at the whole-gene level is deliberate: safe processing of one peptide does not guarantee that another receptor against the same gene will be safe. True prospective validation will require testing brand-new clinical products after freezing the policy.

---

## 6. Cell-Surface Versus Intracellular Targets

![Where all 375 human Cancer Antigens sit in the cell](figures/fig11-cancer-antigen-localization.png)

*Figure 11.* Where all **375** human Cancer Antigens (`335 CTA + 40 CA only`) sit in the cell, mapped from SHA-256-pinned UniProtKB topology data (`sha256: 310902a98b1dae99…`).

![Cell-surface domain size vs. tumor expression](figures/fig12-surface-ectodomain-map.png)

*Figure 12.* Longest exposed extracellular domain (`aa`, after signal/propeptide cleavage) versus peak *in vivo* tumor RNA (`TPM`) for all **24** cell-surface `CA` candidates alongside **24** clinical `ADC`/`CAR-T`/radioligand targets (all `24/24` marked `Unsafe` under TCR-grade healthy-tissue limits).

| Antigen | Class | Membrane Architecture | Max Cont. (Total) Mature ECD (aa) | Mature ECD Coordinates | Peak Tumor TPM (Cohort) | Witnesses (Pts*) | Safe >=2-mm 9-mers |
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

*\*Witnesses count qualifying tumor samples/patients at `≥10 × H₀`; parenthetical `Pts*` values show linked patient IDs when a cohort (`MENINGIOMA`, `NEC_MERKEL`) uses anonymous sample IDs. `CRIPTO3` shares `71.1%` exact 9-mers (`0` safe `≥2-mm` 9-mers) with `Unsafe` `CRIPTO`/`TDGF1`.*

`TCR-T` and `ImmTAC` therapies can reach proteins anywhere inside the cell, but each receptor works only for patients carrying a specific `HLA` type (`~40–48%` carry `HLA-A*02:01` in European-ancestry groups and `15–25%` in African/Asian groups), and tumors can escape by losing `HLA` presentation. By contrast, **`CAR-T` cells, antibody–drug conjugates (`ADCs`), radioligand therapies (`RLTs`), and antibody-based T-cell engagers (`TCEs`)** work in any patient regardless of `HLA` type—but only if the protein sticks out of the cell membrane. We mapped UniProtKB membrane regions, signal peptides, `GPI`-anchors, and exposed outer domains onto Ensembl 115 sequences for all **549** human candidates and **24** clinical surface benchmarks (`tables/candidate-surface-topology.csv`):

### 6.1 Why `84.0%` of Human Cancer Antigens Require T-Cell Receptors

Across all **375** human Cancer Antigens (`335 CTA + 40 CA only`), **268 (`71.5%`)** stay inside the nucleus, cytoplasm, or cytoskeleton—including `PRAME` (a nuclear ubiquitin-ligase partner with `0` outside residues), `NY-ESO-1`, `CTAG2`, `MAGEA4`, `MAGEA1`, `MAGEC2`, `SSX2`, `DUX4`, `FOXR2`, `CSAG3`, `DBX1`, `PRDM9`, and sperm-tail `AKAP4` (`0` membrane spans). Another **47 (`12.5%`)** sit in internal ER, Golgi (`FUT5`, `SLC35G3/5`, `CTAGE*`), mitochondrial, or internal/minimal-loop membranes (`TPTE`, `XKR3/5`), totaling **`315 / 375` (`84.0%`) intracellular** targets. Another **36 (`9.6%`)** are secreted outside the cell (`CSN2`, `LALBA`, `SCGB1D4`, `SEMG2`, `PLAC1`, `CER1`, `AMELX`).

On the flip side, **24 / 24** approved or late-stage clinical `ADC`, `CAR-T`, `RLT`, and `TCE` targets (`HER2`/`ERBB2`, `TROP2`/`TACSTD2`, `FRα`/`FOLR1`, `Nectin-4`, `PSMA`/`FOLH1`, `SSTR2`, `DLL3`, `CLDN18.2`, `CLDN6`, `MSLN`, `GPC3`, `GPC2`, `ROR1`, `STEAP1`, `SEZ6`, `CDH6`, `B7-H4`/`VTCN1`, `PTK7`, `LY6K`) are classified **`Unsafe` under OncoRef's TCR-grade screen**. Why? Because antibody drugs and tuned `CAR-T` cells need thousands of surface copies (`>10³–10⁴`/cell) to fire—or rely on normal cells hiding the protein inside tight junctions (`CLDN18.2`, `CEACAM5`)—letting them tolerate `10–100 TPM` in normal organs. T-cell receptors trigger on `1–10` `pMHC` copies without that buffer. OncoRef's surface list is therefore **not** a general `ADC`/`CAR-T` catalog; it highlights the small set of cell-surface proteins that are already quiet enough in healthy organs for TCR-grade safety.

### 6.2 Ranking the `24` Cell-Surface Candidates

Of the **24** healthy-tissue-silent cell-surface candidates (`23 CTAs + 1 CA only`; **19** with an exposed domain `≥50 aa` long and **5** with shorter `24–48 aa` loops), it is important to separate well-replicated, unique targets from early or look-alike hits:

1. **Replicated (`≥5` tumors) cell-surface candidates (`11` targets):**
   - **Male- or female-restricted large outer domains (`≥90 aa`):** **`ADAM2`** (`512 aa` outer domain `[175–686]`, `100.4 TPM`, `54` patients in `BRCA`/`SCLC`/`LUAD`) and **`ADAM18`** (`503 aa` `[185–687]`, `150.0 TPM`, `40` patients in `LUSC`/`LUAD`/`BRCA`), with `683` and `691` safe `≥2-mm` 9-mers; **`FMR1NB`** (`94 aa` loop `[90–183]`, `363.4 TPM`, `51` witnesses / `49` patients across `19` cancer types, supported by `38` HPA tumor protein stains); **`CT83`** (`KK-LC-1`, `92 aa` `[22–113]`, `193.2 TPM`, `22` patients in `CESC`/`STAD`/`TNBC` [34]); **`ZP4`** (`CTA-F`, `444 aa` `[19–462]`, `74.4 TPM`, `11` patients); **`IZUMO1R`** (`CTA-F`, `209 aa` `GPI`-anchored `[20–228]`, `87.0 TPM`, `18` anonymous `MENINGIOMA` samples); **`SPACA1`** (`192 aa`, `5` witnesses); and multi-pass **`KCNU1`** (`24 aa` loop / `65 aa` total, `10` `LIHC` patients).
   - **Pregnancy/placenta-only (`CTA-P`) surface targets (`3` replicated targets, absent in non-pregnant adults):** **`ERVV-2`** (`300 aa` `[22–321]`, `221.2 TPM`, `19` witnesses / `13` patients in `KIRC`/`OV`), **`CIROP`** (`715 aa` `[21–735]`, `74.4 TPM`, `17` anonymous `MENINGIOMA` samples), and **`BTN1A1`** (`216 aa` immune checkpoint `[27–242]`, `427.5 TPM`, `6` patients, `20` HPA tumor protein stains, already in clinical trials as antibody `hSTC810` `NCT05231746` [33]).
2. **Paralog-cautioned, low-count (`2–4` tumors), and single-tumor (`n = 1`) hits (`13` targets):**
   - **Paralog caution (`CRIPTO3` / `TDGF1P3`):** Even though `CRIPTO3` reaches `71.2 TPM` in `12` witnesses (`11` `TGCT` patients), it shares **`71.1%` exact 9-mer identity (`0` safe `≥2-mm` 9-mers)** with `Unsafe` somatic `CRIPTO` (`TDGF1`). Any drug targeting `CRIPTO3` needs long-read verification and careful counter-screening against `TDGF1`.
   - **Modest replication (`2–4` tumors):** `ERVV-1` (`300 aa`, `4` `KIRP` patients), `LYPD4` (`199 aa` `GPI`, `4` `BRCA` patients), `SLC36A3` (`32 aa` loop / `112 aa` total, `3` `B_ALL` patients), `TMEM89` (`39 aa`, `3` `NEC_MERKEL` samples), and `ZAN` (`2,740 aa`, `10.5 TPM` in `2` `TGCT` patients).
   - **Single-tumor (`n = 1`) exploratory hits (`7` targets):** `PKDREJ` (`1,165 aa`, `NEC_MERKEL`), `ANTXRL` (`326 aa`, `OV`), `FAM187B` (`318 aa`, `BRCA`), `LRRC52` (`221 aa`, `SKCM`), `TMEM95` (`129 aa`, `NEC_MERKEL`), `CLDN34` (`48 aa` claudin loop, `NEC_MERKEL`), and `CXorf66` (`28 aa`, `BRCA`). Only **`8 / 24`** surface candidates have HPA tumor antibody staining (`5` positive: `FMR1NB`, `BTN1A1`, `TMEM89`, `ADAM2`, `PKDREJ`; `3` undetected in 12-patient arrays: `FAM187B`, `SPACA1`, `ZP4`), while **`16 / 24`** have no HPA tumor staining at all. Direct flow cytometry and surface binding tests on live tumor cells are essential before moving any RNA-predicted surface hit forward.

---

## 7. Pan-Cancer CTA Population Addressability, Coverage, and Checkpoint Complementarity

To connect OncoRef's safety-screened human `CTAs` (**`335`** released PEGs / **`371`** coding gene loci collapsed to **`338`** cDNA-identical RNA features) to patient-level epidemiology and checkpoint immunotherapy, we built a reproducible **153-figure** pan-cancer landscape suite (`scripts/build_cta_landscape_figures.py`; [full topic-organized figure outline](../cta-landscape-figures/index.md)) spanning `10,796` tumors across `93` per-sample RNA-seq cohorts (`source-v5.22.16`), curated `TMB` and `ICI`/`anti-PD-1` trial outcomes, and `ACS`/`GLOBOCAN` incidence and mortality weights. **The estimated share of US cancer mortality represented by tumors with at least one RNA-positive `CTA` was `37.0%` at `≥p90` (`~31–37 TPM`) and `27.6%` at `≥p95` (`~65–76 TPM`)** (`41.2%` and `31.1%` of US cancer incidence). These RNA-level figures quantify transcriptomic prevalence rather than direct clinical eligibility, which additionally depends on patient `HLA` genotype, tumor epitope processing and presentation, and protein confirmation. Because within-sample percentiles are computed across all `~34,000` annotated genes, we default to `≥p90` in the main text—avoiding slicing through median `PRAME` expression (`43.3 TPM` in `OV`)—and report `≥p95` counterparts alongside and in **Appendix C (`Figs. S8–S11`)**. Six representative figures are highlighted below:

### 7.1 Population-Weighted Addressable Incidence and Mortality

![Annual US cancer deaths represented by CTA-positive tumors](figures/fig13-cta-addressable-us-mortality.png)

*Figure 13.* Estimated share of annual US cancer deaths represented by tumors with `≥1` RNA-positive CTA (top 40 individual CTAs colored by expressed cancer categories, plus whole-panel union) at `≥90th` within-sample percentile (`~31–37 TPM`; **All CTAs: 37.0%** across `83.8%` of US cancer deaths; **33.5%** excluding `MAGE-A/B/C`; stricter `≥p95` companion: **27.6%**, Appendix C Fig. S8). Clinical eligibility additionally depends on patient `HLA` type and peptide presentation.

![Annual US cancer incidence represented by CTA-positive tumors](figures/fig14-cta-addressable-us-incidence.png)

*Figure 14.* Companion estimated share of annual US cancer incidence represented by tumors with `≥1` RNA-positive CTA at `≥90th` within-sample percentile (**All CTAs: 41.2%** across `90.1%` of US incidence; **38.0%** excluding `MAGE-A/B/C`; stricter `≥p95` companion: **31.1%**, Appendix C Fig. S9). **`PRAME`** leads both US incidence (**15.7%**) and `≥p90` deaths (**12.9%**), while **`XAGE1A/B`** leads `≥p95` US deaths (**10.2%**) via lung adenocarcinoma.

### 7.2 Per-Cancer Greedy CTA Coverage Composition

![Per-cancer greedy CTA coverage top 20](figures/fig15-cta-stacked-coverage-top20.png)

*Figure 15.* Co-occurrence-aware greedy CTA coverage across the top 20 cancer types (`≥90th` within-sample percentile; stricter `≥p95` companion in Appendix C Fig. S10). Each horizontal bar adds previously uncovered patients in order of marginal gain, showing that compact antigen combinations cover `75%–100%` of patients in endometrial subtypes (`UCEC_CNL`/`CNH`/`UCEC`), `DSRCT` (`HMGB1P1`), chordoma (`SARC_CHOR`, `TBXT`), synovial sarcoma (`SARC_SYN`), melanoma (`SKCM`, `PRAME`), uterine carcinosarcoma (`UCS`), testicular germ-cell tumors (`TGCT`, `DPPA5`/`DPPA3`/`CER1`), ovarian cancer (`OV`, `77.0%`, led by `PRAME` + `PAGE2` + `NY-ESO-1`), and lung cancer (`LUAD` `76.7%`, `NSCLC` `75.8%`, led by `XAGE1A/B` + `PRAME` + `MAGE-A4`/`A6`).

### 7.3 Recapitulating TMB–Checkpoint Response and Mapping the Mutation-Poor CTA Quadrant

![TMB vs immune-checkpoint objective response rate recapitulation](figures/fig16-tmb-vs-ici-recapitulation.png)

*Figure 16.* Recapitulation of the established pan-cancer gradient between curated median `TMB` and clinical immune-checkpoint (`ICI`) objective response rate across **61** curated cancer types (`min-n ≥ 20` filter where an ancestor covers thin subtypes; marker opacity encodes evaluable trial `n`, double circles mark dual `ipi+nivo` fallbacks). Across cohorts, `TMB` strongly tracks response (**Spearman ρ = +0.68** for strict anti-PD-1 monotherapy; **+0.67** for broad `ICI`), validating the curated clinical reference layer.

![Per-cancer CTA patient coverage vs curated TMB](figures/fig17-cta-coverage-vs-tmb.png)

*Figure 17.* Per-cancer CTA patient coverage (`≥90th` within-sample percentile; stricter `≥p95` companion in Appendix C Fig. S11) versus curated median `TMB` (`n = 67` cohorts). Shaded upper-left quadrant (**`antigen-rich / mutation-poor`**, `TMB ≤ 3 mut/Mb` and `≥50%` patient coverage) highlights malignancies—including chordoma (`SARC_CHOR`), synovial sarcoma (`SARC_SYN`), `DSRCT`, embryonal/alveolar rhabdomyosarcoma (`SARC_RMS_ERMS`/`ARMS`), Ewing sarcoma (`SARC_EWS`), osteosarcoma (`SARC_OS`), germ-cell tumors (`TGCT`), `UCEC_CNL`/`CNH`, ovarian (`OV`, `77.0%`), triple-negative/basal breast (`BRCA_TNBC` `64.3%`, `BRCA_Basal` `69.2%`), uveal melanoma (`UVM`), and prostate (`PRAD`)—where shared CTAs provide high RNA-level patient prevalence despite low mutational neoantigen burden.

![Antigen and immune-exclusion associations with anti-PD-1 and broad ICI response](figures/fig18-ici-causal-factor-contributions.png)

*Figure 18.* Cross-cancer Spearman ρ of non-circular antigen features (`median TMB`, six per-sample CTA coverage/count/9-mer payload metrics, and `viral status`) and immune-exclusion signatures (`TGF-β` and `Wnt` pathways plus secreted genes) against strict anti-PD-1 monotherapy versus broad `ICI` objective response rate. `TMB` (**ρ = +0.68 / +0.67**) and `viral status` (**ρ = +0.32 / +0.30**) show the strongest positive associations with checkpoint response, whereas CTA metrics show modest positive associations (**ρ = +0.13 / +0.14** at `≥p90` coverage) and `TGF-β`/`Wnt` exclusion signatures trend negatively (**ρ = -0.15** and **-0.12**). These cross-cancer correlations support the hypothesis that CTA-directed therapies may complement high-TMB checkpoint blockade rather than duplicate it (5-factor cross-cancer OLS `R² = 0.57`, Spearman `ρ = +0.68`, `n = 44`; `83.9%` of cancer types carry an elevated antigen or immune-exclusion signature).

---

## 8. Limitations and Open Data

By keeping **healthy-tissue safety (`Stage 1`)**, **coverage checks (`Stage 2`)**, **10-fold tumor and reproductive enrichment (`Stage 3`)**, **patient-specific organ protection (`HostContext`)**, and **surface-versus-intracellular routing** cleanly separated, `OncoRef` replaces static, conflicting CTA gene lists with an auditable framework across humans, dogs, and mice.

Six practical limitations should guide anyone using these results in the lab: *(i)* **Bulk tumor purity and single-sample hits:** while OncoRef's segregated **1,037**-line pure malignant human cancer cell-line panel (`HPA v23` + `DepMap 24Q4`, `human.cell_lines()`) corroborates **`122/257` (`47.5%`)** of replicated human `CTAs` at `≥10× H₀` versus **`6/78` (`7.7%`)** of single-sample `CTAs`, cell-line-silent bulk tumor peaks still require tumor single-cell or spatial staining (`IHC`/`RNAscope` [34]) to rule out infiltrating normal stromal or immune cells (as happened with osteoclast `OCSTAMP`); *(ii)* **Quiet RNA does not guarantee `pMHC` presentation or rule out distant peptide mimicry**, so immunopeptidomics (`MS/MS`), processing tests (`WT1`), and receptor-level cross-reactivity screens (`MAGEA3 → TTN`, plus optional somatic ncORF subtraction via `PeptideIndex.with_somatic_ncorfs()`) remain mandatory; *(iii)* **Strict 20-amino-acid canonical grouping** currently holds out `563` zero-sequence human `PEGs` (selenoproteins and non-AUG starts), motivating a move to full 21-amino-acid, all-isoform modeling; *(iv)* **Raw counts across species depend on cohort size and atlas depth**, so baseline totals (`335` human vs. `98` dog vs. `194` mouse) must be read alongside cohort-matched expansion (`8 → 194` mouse CTAs; `14` dog cohorts / `706` tumors) and replication counts; *(v)* **Pregnancy safety fails closed (`pregnant=True`)** because early-embryo datasets do not cover mid-to-late fetal organs (while `pediatric_caution` and `n = 1` adult inner-ear `niche_caution` flags alert users to postnatal tooth-enamel and vestibular niches); and *(vi)* **Predicted surface topology reflects the canonical protein**, requiring live-cell flow cytometry, shedding tests, and paralog checks (`CRIPTO3` vs. `TDGF1`).

**Data and Code Availability:** All catalogs, SHA-256 provenance files, `PeptideIndex` self-subtraction tools, `oncoref.species_synonyms` cross-assembly crosswalks, and build scripts (`scripts/build_ca_only_functional_review.py`, `scripts/promote_integrated_human_catalog.py`, `scripts/build_antigen_preprint.py`, `scripts/plot_almost_cta_appendix.py`, `scripts/build_antigen_whitepaper_pdf.py`) are open-source under Apache 2.0 at `https://github.com/pirl-unc/oncoref` (PyPI: `pip install oncoref==1.65.0`).

---

## Appendix A. Symmetric Enrichment Threshold Sensitivity

To confirm that OncoRef's `10 × H₀` tumor and reproductive enrichment cutoff sits on a smooth curve rather than an unstable cliff, we swept the symmetric multiplier from `2×` to `50× H₀` strictly from raw expression ratios (`tumor_fold ≥ m` with `home_tissue != olfactory epithelium`, `reproductive_fold ≥ m`) across all `806` expression-compared human protein groups, without carrying forward released labels (**Fig. S1**, **Table S1**). At `10× H₀`, the direct native-TPM symmetric rule reproduces **330** `CTAs`, and adding the 3 protamine-diluted germline factors (`FOXR2`, `PPP4R3C`, `SPATA31A3`) plus the 2 fetal-organogenesis `UMI-CPM` promotions (`AMELX`, `HOXB1`; Section 2) recovers all **335** released `CTAs` directly from evidence.

![Symmetric enrichment threshold sensitivity curve](figures/figS1-threshold-sensitivity.png)

*Figure S1.* Evidence-derived shift in `CTA`, `CA only`, `RA only`, and `Other:Expression` counts across symmetric enrichment cutoffs from `2×` to `50× H₀` (`n = 806` expression-compared human PEGs; star marks the released `10× H₀` catalog of **335** = **330** direct `≥10× H₀` + **3** protamine-diluted germline + **2** fetal UMI-CPM).

*Table S1.* Exact counts from raw expression evidence at `5×`, `10×` (direct and released with the 3 protamine-diluted germline + 2 fetal UMI-CPM promotions), and `20× H₀` across all `806` expression-compared human protein groups.

| Symmetric Enrichment Cutoff | CTA | CA only | RA only | Other:Expression |
| --- | --- | --- | --- | --- |
| 5x H0 (direct) | 414 | 68 | 108 | 216 |
| 10x H0 (direct) | 330 | 45 | 171 | 260 |
| 10x H0 + protamine-diluted & fetal UMI-CPM (released) | 335 | 40 | 174 | 257 |
| 20x H0 (direct) | 227 | 39 | 224 | 316 |

---

## Appendix B. Safety Evidence for "Almost-CTAs" With Subtle Normal-Tissue Liabilities

When older unscreened CTA surveys are filtered through OncoRef's multi-modal healthy-tissue screen, ovarian (`OV`) and triple-negative breast (`BRCA_TNBC`) coverage drops relative to unscreened lists because several widely cited "OV/TNBC CTAs" carry genuine normal-tissue liabilities. Below we audit six high-interest excluded candidates (`PRSS21`, `BIRC5`, `LY6K`, `XAGE2`, `ROPN1`, `HORMAD1`) pillar-by-pillar (**Table S2**, **Figs. S2–S7**) and clarify when neighboring-gene readthrough is—and is not—disjoint from translation.

*Table S2.* Pillar-by-pillar adjudication of six prominent "almost-CTA" candidates excluded by OncoRef's TCR-grade safety screen.

| Gene | Tumor Footprint | Load-Bearing Normal-Tissue Evidence | Key Technical Nuance | Call |
| --- | --- | --- | --- | --- |
| PRSS21 (ESP-1) | 30.3% OV (p95) / 57.3% (p90) | HPA IHC Medium in lung macrophages; eosinophils 33.0 / basophils 16.2 nTPM; Monaco HSPCs 10.0 TPM; salivary 15.9-20.1; bone marrow 7.4 | Originally cloned from eosinophils (ESP-1); fails 5 independent somatic pillars | Unsafe |
| BIRC5 (Survivin) | 12.1% TNBC (p95) / 51.0% (p90) | 19 Enhanced IHC somatic tissues; colon crypts 199, tongue basal 221, marrow progenitors 122-155 nCPM, marrow bulk 35.8, cornea limbal 6.7% | Archetypal mitotic cell-cycle false positive across dividing adult stem niches | Unsafe |
| LY6K | 8.3% TNBC (p95) / 27.4% (p90) | HPA esophageal apical 278 nCPM; tongue keratinocytes 51-106 nTPM; esophagus bulk 12.0 nTPM (GTEx 9.4 TPM). CELLxGENE peak population: 184/1,246 conjunctival epithelial cells (14.8% >=2-UMI) in the top donor. Multi-molecule eye replication spans 9 donors across 2 studies and 4 eye cell types | Replicated squamous mucosal & ocular-surface liability; not TCR-safe | Unsafe |
| XAGE2 | 3.8% TNBC (p95) / 8.3% (p90) | HPA lung AT2 49.9 nTPM; HPA bulk lung 5.3 nTPM (GTEx 2.2 TPM). CELLxGENE peak population: 1,254/10,205 pulmonary AT1 cells (12.3% >=2-UMI) in the top donor. Multi-molecule lung replication spans 39 donors across 8 studies and 4 lung cell types | Zero paralog bleed (XAGE1A/1B/3/5 silent in lung) & no readthrough partner | Unsafe |
| ROPN1 | 7.0% TNBC (p95) / 21.7% (p90) | HPA heart cardiomyocytes 13.0 nTPM & salivary serous 32.9 nTPM; 96% identical paralog ROPN1B Unsafe in heart (36.8), brain L2/3, salivary, cornea | Modest ROPN1 bulk RNA, but 96% identity (~9/212 aa divergent) blocks gene-level CTA | Unsafe |
| HORMAD1 | 2.5% TNBC (p95) / 11.5% (p90) | HPA tongue basal 14.8 nTPM; skin 6.4 nTPM; Collin cornea basal/limbal 9.2-9.5% HORMAD1+. CELLxGENE peak population: 966/2,848 eye basal cells (33.9% >=2-UMI) in the top donor. Multi-molecule eye replication spans 7 donors across 3 studies and 6 eye cell types | Distinct peak clusters vs. upstream CTSS, but within-cluster CTSS co-detection exceeds baseline (24% vs 20%, 16% vs 8.7%); somatic origin unresolved | Unsafe |

### B.1 Individual Candidate Forensic Evidence

Honoring OncoRef's native-unit policy (`Section 2.2`), **Figures S2–S6** separate `GTEx`/`Monaco`/`DICE` (`TPM`), `HPA` bulk/immune consensus (`nTPM`), and `HPA` single-cell tissue clusters (`nTPM`) onto independent axes with tier ceilings drawn only where each assay's native policy applies, while reporting `IHC`, donor-resolved single-cell UMI, and descriptive `nCPM` separately.

![PRSS21 normal-tissue safety evidence](figures/figS2-almost-cta-prss21.png)

*Figure S2.* **`PRSS21` (*Testisin / ESP-1*) — `Unsafe`.** Originally cloned from human eosinophils (`ESP-1`), `PRSS21` reaches `30.3%` of `OV` at `≥p95` (`57.3%` at `≥p90`) but fails five independent normal-tissue pillars, plotted in separate native-unit panels: `GTEx`/`Monaco`/`DICE` (`TPM`: salivary `15.9`, basophils `14.9`, hematopoietic progenitors `10.0`, activated CD8 T cells `5.9`), `HPA` bulk/immune (`nTPM`: eosinophils `33.0`, salivary `20.1`, basophils `16.2`, bone marrow `7.4`), and `HPA` tissue clusters (`nTPM`: pancreas/lung macrophages `32.9`/`32.2`, salivary serous `28.1`), corroborated by HPA `Enhanced` IHC (`Medium` in lung macrophages) and descriptive `HPA` cell-type megakaryocyte–erythroid progenitors (`9.7 nCPM`).

![BIRC5 normal-tissue safety evidence](figures/figS3-almost-cta-birc5.png)

*Figure S3.* **`BIRC5` (*Survivin*) — `Unsafe`.** Archetypal mitotic proliferation gene (`51.0%` of `TNBC` at `≥p90`) active across dividing adult stem/progenitor niches, separated by native assay scale: `GTEx`/`Monaco` (`TPM`: plasmablasts `11.7`, esophagus `10.3`, small intestine `4.3`), `HPA` bulk/immune (`nTPM`: bone marrow `35.8`, lymph node `15.1`, T-regs `14.1`, esophagus `12.6`), and `HPA` single-cell tissue clusters (`nTPM`: tongue basal `221.1`, erythroid progenitors `216.8`, colon undifferentiated crypts `199.0`), corroborated by HPA `Enhanced` IHC across `19` non-reproductive tissues, Collin corneal limbal progenitors (`6.7% ≥2-UMI`), and descriptive `HPA` cell-type counts (`122–169 nCPM`).

![LY6K normal-tissue safety evidence](figures/figS4-almost-cta-ly6k.png)

*Figure S4.* **`LY6K` — `Unsafe` (for TCR-T).** Expressed in `27.4%` of `TNBC` at `≥p90`, with replicated squamous mucosal and ocular-surface expression separated by native assay scale: `GTEx` bulk (`TPM`: esophagus `9.4`, skin `5.9`, retina `3.2`), `HPA` bulk (`nTPM`: esophagus `12.0`, skin `6.4`, skeletal muscle `5.0`), and `HPA` tissue clusters (`nTPM`: tongue keratinocytes `51.0–106.2`, esophagus squamous `43.4`, skin `42.4`). In `CELLxGENE`, peak ocular signal reaches `184/1,246` conjunctival epithelial cells (`14.8% ≥2-UMI`; `27.2%` detected) in the highest-signal donor population. Across the atlas, multi-molecule eye replication spans `9` donors across `2` studies and `4` eye cell types, alongside Collin adult cornea (`2.1%–5.9% ≥2-UMI`) and descriptive `HPA` esophageal apical cells (`278.0 nCPM`).

![XAGE2 vs XAGE1A/1B/3/5 in healthy adult human lung](figures/figS5-almost-cta-xage2-vs-xage1.png)

*Figure S5.* **`XAGE2` vs. `XAGE1A/1B/3/5` in healthy adult human lung — `Unsafe`.** Separated across three native-unit panels (`HPA` lung AT2 clusters `nTPM`, `HPA` healthy bulk lung `nTPM`, and `GTEx` healthy bulk lung `TPM`), `XAGE1A/1B`, `XAGE3`, and `XAGE5` remain silent (`0.0–1.6 nTPM`) whereas `XAGE2` breaches `HPA` AT2 clusters (`49.9 nTPM`) and `HPA` bulk lung (`5.3 nTPM`; `GTEx 2.2 TPM`), with no upstream readthrough partner. In `CELLxGENE` (whole-cell + nucleus UMI), peak lung signal reaches `1,254/10,205` pulmonary alveolar type 1 (`AT1`) cells (`12.3% ≥2-UMI`; `15.2%` detected) in the highest-signal donor population. Across the atlas, multi-molecule lung replication spans `39` healthy donors across `8` studies and `4` lung cell types.

![ROPN1 vs ROPN1B 96%-identical paralog safety profile](figures/figS6-almost-cta-ropn1-vs-ropn1b.png)

*Figure S6.* **`ROPN1` & `ROPN1B` (96%-identical paralogs) — `Unsafe` / paralog-blocked.** Separated into `HPA` single-cell tissue clusters and `HPA` bulk consensus (`nTPM` log scale). While `ROPN1`'s own bulk somatic RNA is modest (`HPA` salivary `5.8`, heart `0.6 nTPM`; `GTEx` salivary `2.2`, heart `0.3 TPM`), `HPA` tissue clusters detect `ROPN1` in heart cardiomyocytes (`13.0 nTPM`) and salivary serous cells (`32.9 nTPM`), and its `96%`-identical paralog `ROPN1B` (`~9 / 212 aa` divergent) is unambiguously `Unsafe` in heart cardiomyocytes (`36.8 nTPM`), cortical L2/3 projection neurons, salivary gland (`13.7 nTPM`), and corneal melanocytes (`17.7% ≥2-UMI`).

![HORMAD1 vs upstream CTSS in adult human cornea](figures/figS7-almost-cta-hormad1-vs-ctss.png)

*Figure S7.* **`HORMAD1` vs. upstream `CTSS` — `Unsafe` (somatic transcript origin unresolved).** `CTSS` (*Cathepsin S*) sits `9.18 kb` upstream on the `-` strand (`2,483–5,082 nTPM` in monocytes/macrophages), making readthrough a plausible contributor to `HORMAD1`'s `DICE` monocyte signal (`10.2 TPM`). Across cell types in adult human cornea (`Collin et al.`), `HORMAD1` peaks in corneal basal epithelium (`9.5%`) and limbal neural crest progenitors (`9.2%`) while `CTSS` peaks in superficial conjunctiva/limbus (`84%–85%`). Within both `HORMAD1`-enriched clusters, however, `CTSS` co-detection exceeds the cluster background rate (`24%` of `HORMAD1+` cells vs. `20.0%` of all cells in corneal basal epithelium; `16%` vs. `8.7%` in limbal progenitors), and `10x` dropout cannot exclude upstream readthrough. The somatic transcript's origin therefore remains **unresolved**. Independently in `CELLxGENE`, peak ocular signal reaches `966/2,848` eye basal cells (`33.9% ≥2-UMI`; `61.2%` detected) in the highest-signal donor population; multi-molecule eye replication spans `7` donors across `3` studies and `6` eye cell types, alongside `HPA` tongue basal keratinocytes (`14.8 nTPM`) and bulk skin (`6.4 nTPM`), justifying keeping `HORMAD1` conservatively `Unsafe`.

### B.2 When Is Transcriptional Readthrough Disjoint From Translation?

A critical practical question raised by loci like `CTSS → HORMAD1` is whether transcriptional readthrough can be dismissed as non-translated. **The answer is no, except in one narrow nuclear-retained regime:**

1. **Nuclear-retained, unspliced Pol II run-on (`nuclear_only` DoGs):** When RNA Pol II runs past Gene A's poly(A) site into unspliced introns of Gene B and remains trapped in the nucleus (degraded by the nuclear exosome, with **zero** poly(A)+ bulk/cytoplasmic mRNA and negative protein staining), the transcript never reaches cytoplasmic ribosomes. Only this strictly `snRNA-seq`-only regime is effectively disjoint from translation—and only this regime is cleared as `nuclear_only` by OncoRef (`PABIR2 → PLAC1`, `EPO → ZAN`, `NOP10 ↔ NUTM1`).
2. **Spliced, polyadenylated, or cytoplasmic readthrough (visible in bulk poly(A)+ RNA-seq or whole-cell scRNA):** **Not disjoint from translation or MHC-I presentation.** Cis-spliced readthrough chimeras (`cis-SAGe`) frequently splice out Gene A's stop codon to translate in-frame through Gene B, and even bicistronic transcripts with an intact upstream stop codon produce downstream peptides via translation reinitiation, leaky scanning, and pioneer-round translation coupled to nonsense-mediated decay (`NMD`)—whose short-lived nascent products (`DRiPs`) feed preferentially into the proteasome → TAP → **MHC-I immunopeptidome**. Because a high-affinity `TCR-T` fires on `~1–10` pMHC copies per cell, any spliced or cytoplasmic readthrough signal must be treated as potentially presented unless disproven directly by immunopeptidomics or primary-cell cytotoxicity assays.

---

## Appendix C. Strict Within-Sample `≥p95` (`~65–76 TPM`) Landscape Companions

For direct comparability with strict top-5% expression thresholds (`~65–76 TPM`), **Figures S8–S11** provide the exact `≥p95` counterparts to main Section 7's `≥p90` (`~31–37 TPM`) figures (`Figs. 13–15, 17`).

![Annual US cancer deaths addressable by CTA at >=p95](figures/figS8-cta-addressable-us-mortality-p95.png)

*Figure S8.* Strict `≥95th` within-sample percentile (`~65–76 TPM`) US cancer deaths addressable by CTA (**All CTAs: 27.6%**; **24.6%** excluding `MAGE-A/B/C`; **`XAGE1A/B`** leads at **10.2%**).

![Annual US cancer incidence addressable by CTA at >=p95](figures/figS9-cta-addressable-us-incidence-p95.png)

*Figure S9.* Strict `≥95th` within-sample percentile US cancer incidence addressable by CTA (**All CTAs: 31.1%**; **28.5%** excluding `MAGE-A/B/C`; **`PRAME`** leads at **10.5%**).

![Per-cancer greedy CTA coverage top 20 at >=p95](figures/figS10-cta-stacked-coverage-p95-top20.png)

*Figure S10.* Strict `≥95th` within-sample percentile greedy CTA coverage composition across the top 20 cancer types.

![Per-cancer CTA coverage vs curated TMB at >=p95](figures/figS11-cta-coverage-vs-tmb-p95.png)

*Figure S11.* Strict `≥95th` within-sample percentile per-cancer CTA patient coverage versus curated median `TMB` (`n = 67` cohorts, matching Fig. 17; measured zero-coverage cohorts such as `HEPB` are plotted at `0%` rather than omitted).

---

## References

1. D'Angelo SP et al. Antitumor activity associated with prolonged persistence of adoptively transferred NY-ESO-1 c259T cells in synovial sarcoma. *Cancer Discov.* 2018;8(8):944–957 (PMID:29891538).
2. D'Angelo SP et al. Afamitresgene autoleucel for advanced synovial sarcoma and myxoid round cell liposarcoma (SPEARHEAD-1). *Lancet.* 2024;403(10435):1460–1471 (PMID:38554725).
3. D'Angelo SP et al. Letetresgene autoleucel in advanced/metastatic myxoid/round cell liposarcoma. *J Clin Oncol.* 2025;43(15):1777–1788 (doi:10.1200/JCO-24-01466; PMID:39836945).
4. Wermke M et al. Autologous T cell therapy for PRAME+ advanced solid tumors in HLA-A*02+ patients: a phase 1 trial (IMA203). *Nat Med.* 2025;31(7):2365–2374 (doi:10.1038/s41591-025-03650-6; PMID:40205198).
5. Hamid O et al. Clinical activity of brenetafusp (IMC-F106C), a PRAME × CD3 ImmTAC bispecific, across cutaneous and uveal melanoma. *J Clin Oncol / ESMO.* 2024.
6. Morgan RA et al. Cancer regression and neurological toxicity following anti-MAGE-A3 TCR gene therapy. *J Immunother.* 2013;36(2):133–151 (PMID:23377668).
7. Linette GP et al. Cardiovascular toxicity and titin cross-reactivity of affinity-enhanced T cells in myeloma and melanoma. *Blood.* 2013;122(6):863–871 (PMID:23770775); Cameron BJ et al. Identification of a Titin-derived HLA-A1-presented peptide as a cross-reactive target for engineered MAGE A3-directed T cells. *Sci Transl Med.* 2013;5(197):197ra103 (PMID:23926201).
8. Parkhurst MR et al. T cells targeting carcinoembryonic antigen can mediate regression of metastatic colorectal cancer but induce severe transient colitis. *Mol Ther.* 2011;19(3):620–626 (PMID:21157437).
9. Johnson LA et al. Gene therapy with human and mouse T-cell receptors mediates cancer regression and targets normal tissues expressing cognate antigen. *Blood.* 2009;114(3):535–546 (PMID:19451549).
10. Almeida LG et al. CTdatabase: a knowledge-base of high-throughput and curated data on cancer-testis antigens. *Nucleic Acids Res.* 2009;37:D816–D819 (PMID:18838390).
11. Wang C et al. Systematic identification of genes with a cancer-testis expression pattern in 19 cancer types. *Nat Commun.* 2016;7:10499 (doi:10.1038/ncomms10499; PMID:26813108).
12. da Silva VL et al. Genome-wide identification of cancer/testis genes and their association with prognosis in a pan-cancer analysis. *Oncotarget.* 2017;8(54):92966–92977 (PMID:29190970).
13. Bruggeman JW et al. Massive expression of germ cell-specific genes is a hallmark of cancer and a potential target for novel treatment development. *Oncogene.* 2018;37(42):5694–5707 (doi:10.1038/s41388-018-0357-2; PMID:29907769).
14. Carter JA et al. Identification of pan-cancer/testis genes and validation of therapeutic targeting in triple-negative breast cancer: Lin28a- and Withaferin A-mediated regulation. *J Immunother Cancer.* 2023;11(12):e007935 (doi:10.1136/jitc-2023-007935; PMID:38135347).
15. Van den Eynde B et al. Presence on a murine mastocytoma of an antigen regulated by a gene of the X chromosome (`P1A` / `Trap1a`). *J Exp Med.* 1991;173(6):1373–1384 (PMID:1903428); Sarma S et al. *J Exp Med.* 1999;189:811–820.
16. Tadross JA et al. A comprehensive spatio-cellular map of the human hypothalamus (`HYPOMAP`). *Nature.* 2025;639(8055):708–716 (doi:10.1038/s41586-024-08504-8; PMID:39910307).
17. Cowan CS et al. Cell types of the human retina and its organoids at single-cell resolution. *Cell.* 2020;182(6):1623–1640 (PMID:32946783).
18. Johnston A et al. IL-1F5, -F6, -F8, and -F9 (`IL-36`) are induced in human keratinocytes and skin lesions. *J Immunol.* 2011;186(4):2613–2622 (PMID:21242515).
19. Davies PA et al. A novel class of ligand-gated ion channel is activated by Zn²⁺ (`ZACN`). *J Biol Chem.* 2003;278(2):712–717 (PMID:12381728).
20. Masjkur J et al. Hes3 is expressed in adult human pancreatic islets and regulates insulin release. *J Biol Chem.* 2014;289(51):35503–35516 (PMID:25371201).
21. Khan UA et al. OC-STAMP is essential for human osteoclast multinucleation. *J Cell Biochem.* 2013;114(8):1772–1781 (PMID:23444125).
22. Lin DC et al. Identification and molecular characterization of two closely related G protein-coupled receptors activated by prokineticins/EG-VEGF (`PROKR1`). *J Biol Chem.* 2002;277(22):19276–19280 (PMID:11886876).
23. van der Valk WH et al. A single-cell level comparison of human inner ear organoids with the human cochlea and vestibular organs. *Cell Rep.* 2023;42(6):112623 (PMID:37289589).
24. Liang X et al. CIB2 and CIB3 are auxiliary subunits of the mechanotransduction channel of hair cells. *Neuron.* 2021;109(13):2131–2149.e15 (doi:10.1016/j.neuron.2021.05.007; PMID:34089643).
25. Tu YH et al. An evolutionarily conserved gene family encodes proton-selective ion channels (`OTOP1`). *Science.* 2018;359(6379):1047–1050 (PMID:29371428).
26. Lindahl M et al. Human glial cell line-derived neurotrophic factor receptor alpha 4 (`GFRA4`) is predominantly expressed in thyroid parafollicular C-cells. *J Biol Chem.* 2001;276(12):9344–9351 (PMID:11116144).
27. Bhoj VG et al. Adoptive T cell immunotherapy for medullary thyroid carcinoma targeting GDNF family receptor alpha 4. *Mol Ther Oncolytics.* 2021;20:387–398 (doi:10.1016/j.omto.2021.01.012; PMID:33614919).
28. Baudat F et al. PRDM9 is a major determinant of meiotic recombination hotspots in humans and mice. *Science.* 2010;327(5967):836–840 (PMID:20044539).
29. Salido EC et al. The human enamel protein gene amelogenin (`AMELX`) is expressed from both the X and the Y chromosomes. *Am J Hum Genet.* 1992;50(2):303–316 (PMID:1734713); Apps JR et al. Tumour compartment transcriptomics demonstrates the activation of inflammatory and odontogenic programmes in human adamantinomatous craniopharyngioma. *Acta Neuropathol.* 2018;135(5):757–777 (doi:10.1007/s00401-018-1830-2; PMID:29541918).
30. Pierani A et al. Control of interneuron fate in the developing spinal cord by the progenitor homeodomain protein Dbx1. *Neuron.* 2001;29(2):367–384 (PMID:11239429).
31. Chapuis AG et al. T cell receptor gene therapy targeting WT1 prevents acute myeloid leukemia relapse post-transplant. *Nat Med.* 2019;25(7):1064–1072 (PMID:31235963).
32. Lu YC et al. Treatment of patients with metastatic cancer using a major histocompatibility complex class II-restricted T-cell receptor targeting MAGE-A3 (`NCI 6F9`). *J Clin Oncol.* 2017;35(29):3322–3329 (PMID:28809608).
33. Kim YS et al. BTN1A1 is a novel immune checkpoint mutually exclusive to PD-L1 (`hSTC810`). *J Immunother Cancer.* 2024;12(3):e008303 (doi:10.1136/jitc-2023-008303; PMID:38485289).
34. Marcinkowski B et al. Cancer targeting by T cell receptor (TCR) gene-engineered T cells directed against Kita-Kyushu Lung Cancer Antigen-1 (`CT83` / `KK-LC-1`). *J Immunother Cancer.* 2019;7(1):229 (PMID:31455429).
