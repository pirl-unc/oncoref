# A Multi-Modal, Anatomy-Aware Definition of Safe Cancer–Testis Antigens Across Humans, Dogs, and Mice

**Alex Rubinsteyn**

*Department of Genetics, Computational Medicine Program, and Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA*
Correspondence: alex.rubinsteyn@unc.edu

*Working Draft (WIP) · Preprint · December 2026 · [Download PDF](oncoref-antigen-preprint.pdf) · [LaTeX source](oncoref-antigen-preprint.tex) · [Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md) · [Technical Report PDF](../antigen-whitepaper/oncoref-antigen-technical-report.pdf) · [Surface topology CSV](tables/candidate-surface-topology.csv)*

> **Work in Progress (WIP):** This preprint is an active working draft synchronized to OncoRef v1.66.2. Numbers, figures, and text remain subject to revision prior to bioRxiv submission.

## Abstract

Cancer–testis antigens (CTAs) are proteins restricted to germline, placental, or early-embryonic tissues in healthy adults and reactivated in tumors, making them attractive targets for T-cell receptor therapies (TCR-T), soluble TCR bispecifics (ImmTACs), and cancer vaccines. Across 149 published studies nominating 2,233 human protein groups, prior CTA catalogs disagree widely because whole-organ bulk RNA misses rare somatic cell types, reproductive expression is treated without regard to patient sex, multi-copy paralogs are listed as independent gene symbols, and human gene lists are copied onto animal models. We built OncoRef to define Cancer Antigens (CA), Reproductive and Developmental Antigens (RA), and Cancer–Testis Antigens (CTA = CA ∩ RA) natively in humans, domestic dogs, and laboratory mice. Identical-sequence paralogs are collapsed into protein groups, and bulk organ RNA, donor-resolved single-cell UMI counts, corneal and fetal atlases, resting and stimulated immune subsets, and immunohistochemistry are gated in their native units without manual exclusion lists. Across 19,893 human, 20,082 canine, and 21,433 murine protein groups, OncoRef identifies 335 human (371 loci; 257 replicated), 98 canine (57 replicated), and 194 murine (148 replicated) CTAs, alongside separate CA-only (40 human) and RA-only (174 human) sets. In humans, 78.8% (1,760/2,233) of published nominations fail somatic safety, including *MAGEA3*, *WT1*, *BIRC5*, *PRSS21*, *LY6K*, *XAGE2*, *ROPN1*, *HORMAD1*, *CLDN6*, *DDX43*, *AFP*, and *IGF2BP1*. Across 17 curated clinical TCR-T and ImmTAC regimens, OncoRef flags both fatal *MAGEA3* cross-reactivity trials and all four non-CTA on-target toxicity targets while retaining all 5/5 active, safe solid-tumor CTA regimens. Replicated human CTAs validate 6.2-fold more often than single-sample CTAs across 1,037 pure malignant cancer cell lines. Across 10,796 human tumors weighted by US cancer statistics, CTA-positive tumors account for 37.0% of cancer mortality (41.2% of incidence) at ≥p90 and are largely independent of tumor mutational burden and checkpoint-blockade response (ρ = 0.131–0.140, versus ρ = 0.675 for TMB). Most safe human cancer antigens (84.0%) are intracellular, 202/335 safe CTAs share at least one 9-mer with an Unsafe somatic protein, and 34 symbol-matched orthologs qualify as CTAs in at least two mammals (including *CSN2*, *DMRT1*, *LUZP4* in all three).

---

## 1. Introduction

The safety margin of targeted cancer immunotherapy depends on how tightly a target is excluded from healthy adult tissues. Unlike antibodies, antibody–drug conjugates (ADCs), and CAR-T cells that bind extracellular domains, TCR-T cells and soluble TCR bispecifics (ImmTACs) recognize processed intracellular peptides on MHC molecules (pMHC). Because an engineered T cell can lyse a target displaying fewer than ten pMHC copies, TCR-directed therapies against MAGEA4 (afami-cel), NY-ESO-1/CTAG2 (lete-cel), and PRAME (IMA203, brenetafusp) have produced durable solid-tumor regressions [1–5]. That same sensitivity makes trace normal-tissue expression or peptide cross-reactivity dangerous: two affinity-enhanced anti-MAGEA3 TCR-T trials were fatal through cross-recognition of *MAGEA12* in rare brain neurons [6] and *TTN* in heart muscle [7], while on-target trials against *CEACAM5*, *MLANA*, and *PMEL* caused severe colitis, uveitis, and hearing loss [8, 9]. Single-cell analysis of brain mural cells similarly explained CD19 CAR-T neurotoxicity that bulk brain RNA-seq had missed [48].

Cancer–testis antigens (CTAs), restricted to germline, placental, or early embryonic tissues in healthy adults and reactivated in tumors, have long been sought as safer immunotherapy targets [10–14, 43, 44]. Prior compendia, from *CTDatabase* [11] and bulk TCGA/GTEx screens [12–14, 43] to *CTexploreR* [44] and *TANTIGEN 2.0* [45], mainly asked which genes are enriched in bulk tumors and testis relative to whole-organ averages. Pooling 149 published CTA, oncofetal, zygotic genome activation (ZGA), and placental studies nominates 2,233 human protein groups with little agreement. Whole-organ bulk RNA dilutes rare vital populations (cerebellar neurons, lung pneumocytes, corneal stem cells, pancreatic ductal cells, renal podocytes) below standard cutoffs. Testis-only lists also miss embryonic, placental, and spermatogenic-stage genes while treating reproductive expression as sex-blind, even though a non-pregnant female patient has no testis or prostate and a male patient has no ovary, uterus, or placenta. In addition, flat gene-symbol lists double-count identical paralogs without mismatch-aware peptide subtraction against somatic isoforms or non-canonical ORFs (*nuORFdb* [47]), collapse rejected genes into one undifferentiated bucket, rarely benchmark rules against clinical TCR-T toxicity or pure cancer cell lines, and cover humans only.

We developed OncoRef to address these gaps across humans, domestic dogs, and laboratory mice [15–26, 34–41]. Each evidence assay is gated in its native units without manual gene blacklists, and each species' proteome is partitioned into five mutually exclusive classes (CTA, CA-only, RA-only, Other, and Unsafe). We benchmark the human catalog against 17 clinical TCR-T/ImmTAC regimens and 1,037 pure malignant cell lines, estimate US population reach relative to tumor mutational burden (TMB) and checkpoint blockade, compare intracellular and cell-surface targets alongside peptide subtraction, and map conserved mammalian CTA orthologs. Full accession ledgers, threshold sweeps, and gene-level audits are provided in the companion [Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md).

## 2. Results

### 2.1 A native-unit, four-stage screen partitions the human proteome into 335 safe CTAs

OncoRef screens each species' coding proteome in four stages (Figure 1a). Tandem paralogs that encode identical proteins (*CTAG1A*/*CTAG1B* for NY-ESO-1, *MAGEA2*/*MAGEA2B*, *SSX2*/*SSX2B*, *XAGE1A*/*XAGE1B*, and *GAGE*, *SPANX*, and *CT45A* clusters) are merged into single protein groups, with member RNA counts summed within each sample before donor aggregation. All annotated splice isoforms (245,535 human, 45,036 canine, and 66,037 murine) are scanned so that any candidate sharing ≥95% of its 9-mers with an Unsafe protein is held out. Before scoring, upstream QC removes single-donor index hopping, separates strictly nuclear unspliced readthrough (*PABIR2* → *PLAC1*, *EPO* → *ZAN*, *ARHGAP6* → *AMELX*, *NOP10* ↔ *NUTM1*) from mature cytoplasmic mRNA, and drops tumor libraries with >2.5% olfactory-receptor gDNA contamination.

Healthy anatomical compartments are grouped into four clinical risk tiers: Vital (brain, heart, lung, liver, kidney, adrenal gland, marrow, gastrointestinal mucosa, eye), Protected (pancreas, endocrine, sensory, peripheral nerve, salivary, activated immune cells), Manageable (thyroid, adipose, mature keratinocytes), and Disposable (hair follicle, cutaneous melanocytes, gallbladder, tonsil, appendix). Adult thymus is held in a separate thymic scope outside *N* and *D*, and reproductive or pregnancy compartments are evaluated independently. Bulk organ RNA [15, 16], sorted and stimulated immune subsets [19, 20], donor-resolved single-cell UMI atlases [18], adult corneal scRNA, single-cell tissue clusters [17], and immunohistochemistry or proteomics [16] are each gated in their native units. Any replicated somatic breach in a Vital, Protected, or Manageable organ marks a protein group Unsafe, and Disposable tissues are capped at ≤32 TPM.

![Framework and human proteome partition](figures/fig-main-1-framework-and-partition.png)

**Figure 1 | Multi-modal antigen screening framework and human proteome partition.** **a**, Four-stage native-unit screening architecture from protein-group consolidation and artifact hygiene (Stage 0) through multi-modal healthy-tissue safety gating (Stage 1), symmetric 10 × H₀ tumor and reproductive/developmental enrichment (Stages 2–3), and patient-anatomy routing with self-peptide subtraction (Stage 4). **b**, Five-way human proteome partition (19,893 protein groups; 18,256 Unsafe, 1,637 somatic-safe) and 2D Tumor × Reproductive enrichment quadrant yielding 335 CTAs, 40 CA-only, 174 RA-only, and 1,088 Other protein groups.

Of 19,893 human Ensembl 115 protein groups (20,099 coding loci), 18,256 (91.8%) fail healthy somatic safety, leaving 1,637 somatic-safe candidates (Figure 1b). Each safe candidate is scored symmetrically at ≥10 × H₀ above its somatic baseline $H_0 = \max(N, D, 1\text{ TPM})$ in QC-passing in vivo patient tumors (135 cohorts [21]; cell lines excluded from calling) and across adult germline, placental, preimplantation embryo, fetal trophoblast, and sorted spermatogenic or oocyte datasets [23–26]. This yields five mutually exclusive classes: 335 CTAs (371 loci; 257 in ≥2 tumor observations, 225 in ≥2 identified patients; 96.4% ectopic), 40 CA-only (tumor-enriched without adult reproductive expression, such as sensory-niche or developmental genes), 174 RA-only (germline or placental genes without ≥10 × H₀ tumor expression), 1,088 Other, and 18,256 Unsafe. Within the 335 CTAs, 330 pass both native-TPM 10 × H₀ routes directly; five qualify through two explicitly labeled boundary rules: 3 protamine-diluted germline transcription factors (*FOXR2*, *PPP4R3C*, *SPATA31A3*, diluted to 5.8–8.9× in bulk testis by late-spermatid *PRM1*/*PRM2* mRNA) and 2 replicated fetal UMI-CPM genes (*AMELX* in fetal ameloblasts, flagged with a pediatric enamel caution, and *HOXB1* in embryonic spinal cord).

### 2.2 Most published CTA nominations fail somatic safety

Auditing 2,233 human protein groups nominated across 149 published CTA, oncofetal, ZGA, and placental papers shows that 1,760 (78.8%) fail healthy-tissue safety, including 73% of *CTDatabase* [11] and >90% of Bruggeman et al. [13] (Figure 2a). Only 253 published nominations qualify as safe CTAs, while multi-cohort tumor and developmental screening adds 82 CTAs not present in those lists.

Evaluating reproductive restriction across adult gonads, placenta, and early embryo while keeping patient sex separate exposes a 19.1:1 male-to-female skew (Figure 2b): 229 male-restricted (CTA-M), 12 female-restricted (CTA-F: *ACCSL*, *CPSF4L*, *CSN2*, *DPPA3*, *IZUMO1R*, *KHDC3L*, *LALBA*, *PRR23E*, *TBXT*, *VRTN*, *ZAR1L*, *ZP4*), 54 pregnancy- or lactation-restricted (CTA-P), and 40 dual-sex (CTA-MF) antigens. In non-pregnant, non-lactating adult female hosts, 283 human CTAs (CTA-M + CTA-P) lack any adult target organ (271 also keep a ≥10× tumor margin over every protected female organ). In adult male hosts, 66 (CTA-F + CTA-P) lack a target organ (62 at ≥10× protected male margin). Table 1 summarizes twenty prominent human CTAs alongside their top pure malignant cancer cell-line models.

![Published CTA literature audit and sex-restriction asymmetry](figures/fig-main-2-literature-and-sex-asymmetry.png)

**Figure 2 | Audit of published CTA nominations and physiological sex-restriction asymmetry.** **a**, Disposition of 2,233 human protein groups nominated across 149 published studies: 78.8% (1,760) fail somatic safety while 253 survive alongside 82 newly surfaced CTAs. **b**, Four-way sex- and pregnancy-restriction partition (229 CTA-M, 54 CTA-P, 40 CTA-MF, 12 CTA-F; 19.1:1 male:female ratio) and resulting patient-level host eligibility.

**Table 1 | Twenty prominent human CTAs in OncoRef.** Biological sex class, independent tumor patients at ≥10 × H₀, peak in vivo tumor cohort (TPM), top pure malignant cancer cell-line model (nTPM), and notes.

| CTA | Sex Class | Patients (≥10×) | Peak Tumor (TPM) | Top Pure Cell Line (nTPM) | Notes |
| --- | --- | --- | --- | --- | --- |
| PRAME | CTA-MF | 1,206 | SCLC (3,692) | K-562 (651) | Most prevalent solid-tumor CTA; IMA203 (52.5% ORR) and brenetafusp |
| NY-ESO-1 | CTA-M | 552 | SARC_SYN (944) | LCLC-103H (626) | Benchmark TCR-T target (57.9% ORR in synovial sarcoma; CTAG1A/CTAG1B) |
| MAGEA4 | CTA-M | 745 | SCLC (3,202) | C-33 A (1,322) | First FDA-approved solid-tumor TCR-T (afami-cel, 36.5% ORR) |
| CTAG2 | CTA-MF | 375 | OV (604) | HuH28 (455) | LAGE-1 homolog co-targeted with NY-ESO-1 (30.0% ORR); 0 healthy MS hits |
| XAGE1A/B | CTA-M | 988 | BRCA (4,069) | NCI-H1355 (2,525) | Top US mortality-weighted CTA in lung adenocarcinoma and breast cancer |
| MAGEA6 | CTA-M | 1,545 | SCLC (539) | DMS 454 (341) | Highest patient count across pan-cancer cohorts; shares 71.9% 9-mers with MAGEA3 |
| MAGEA1 | CTA-M | 697 | SCLC (346) | NCI-H1930 (202) | Early MAGE antigen expressed in SCLC, melanoma, and HNSCC |
| MAGEA10 | CTA-M | 287 | SCLC (511) | NCI-H446 (179) | Clinical TCR-T target in lung, urothelial, and head-and-neck tumors |
| MAGEC2 | CTA-M | 557 | NET_LUNG (682) | Hs 695T (488) | Frequent reactivation in melanoma, lung, and neuroendocrine tumors |
| CSAG1 | CTA-M | 960 | THCA (891) | CAL-78 (238) | Broad Xq28 antigen across thyroid, sarcoma, and melanoma |
| SSX1 | CTA-M | 241 | SARC_OS (267) | SNU-738 (358) | Synovial sarcoma and osteosarcoma cancer-germline target |
| SSX2/B | CTA-M | 31 | KIRC (340) | KM-H2 (314) | Identical-sequence paralog pair (SSX2/SSX2B); renal and melanoma expression |
| PAGE2 | CTA-M | 483 | NBL (1,466) | U266B1 (751) | High-abundance neuroblastoma, lung, and multiple myeloma antigen |
| CT83 | CTA-M | 22 | CESC (193) | NCI-H1869 (195) | KK-LC-1; Phase 1 TCR-T target in gastric, cervical, lung, and TNBC tumors |
| PLAC1 | CTA-M | 50 | WILMS (153) | KMS-20 (39) | Secreted trophoblast antigen reactivated in Wilms and epithelial tumors |
| TBXT | CTA-F | 6 | SARC_CHOR (1,126) | NCI-H460 (983) | Brachyury; chordoma driver and female-restricted CTA-F target |
| DUX4 | CTA-P | 2 | B_ALL (28) | KMS-27 (82) | Cleavage-stage ZGA transcription factor in B-ALL and solid tumors |
| ADAM2 | CTA-M | 54 | BRCA (100) | HUTU80 (8) | Cell-surface metalloprotease (512 aa ectodomain) in breast and lung cancer |
| FMR1NB | CTA-M | 49 | MM (363) | HuH28 (208) | Cell-surface ectodomain CTA (94 aa) in myeloma, melanoma, and sarcoma |
| BTN1A1 | CTA-P | 6 | BRCA (428) | DMS 53 (19) | Lactation-restricted surface checkpoint (CTA-P); Phase 1 mAb hSTC810 |

Twelve widely studied literature near-CTAs (*IGF2BP1*, *ROPN1*, *CLDN6*, *PRSS21*, *WT1*, *DDX43*, *XAGE2*, *MAGEA3*/*MAGEA12*, *LY6K*, *HORMAD1*, *BIRC5*, and *AFP*) all fail somatic safety on replicated healthy-tissue evidence (Table 2; full assay details in Technical Report Appendix G).

**Table 2 | Why twelve literature near-CTAs fail somatic safety.** Peak breach ratios use the same native-unit safety scale as Table 3.

| Near-CTA | OncoRef Call (Peak Breach) | Healthy Somatic Evidence | Summary |
| --- | --- | --- | --- |
| IGF2BP1 | Unsafe (1.73x) | Kidney collecting ducts (Medium Enhanced IHC; 4 clusters 7.0–8.7 nTPM), bronchus (Low Enhanced IHC; 8.4 nTPM); 0 healthy MS | Closest boundary case; concordant IHC and scRNA in two Vital organs |
| ROPN1 | Unsafe (4.11x) | Cardiomyocytes (13.0 nTPM), salivary serous (32.9 nTPM); 96%-identical ROPN1B in heart (36.8 nTPM), cortex, cornea | Cardiomyocyte expression and heart/brain paralog; 35 nTPM ceiling admits 193 Unsafe genes |
| CLDN6 | Unsafe (8.10x) | Pancreas ductal clusters (64.8 / 39.9 / 15.3 nTPM vs. 8 Protected ceiling), bulk pancreas, basal ganglia; 0 healthy MS | Unsafe for intracellular TCR-T; CAR-T/ADC may rely on buried tight junctions |
| PRSS21 (ESP-1) | Unsafe (8.25x) | Eosinophils (33.0 nTPM), HSPCs (10.0 TPM), lung macrophages (Medium Enhanced IHC), salivary, marrow | Originally cloned from eosinophils; fails five somatic assays |
| WT1 | Unsafe (9.91x) | Mesothelial cells (79.3 nTPM vs. 8 Protected ceiling), renal podocytes (High IHC), marrow; 7 healthy MS peptides | Renal and serosal expression seen across scRNA, IHC, and MHC-IP MS |
| DDX43 | Unsafe (11.6x) | Lung macrophages (Medium Enhanced IHC), kidney/liver/vascular clusters, Monaco/DICE immune, CELLxGENE UMI | Five Vital-organ and immune gates fail despite zero healthy MS hits |
| XAGE2 | Unsafe (12.5x) | Pulmonary AT1 (12.3% UMI, 39 donors / 8 studies), AT2 clusters (49.9 nTPM); bulk lung 5.3 nTPM | Alveolar pneumocyte expression (XAGE1A/B are silent in lung) |
| MAGEA3 / MAGEA12 | Unsafe (13.3x) | Colon scRNA (53.1 nTPM), rare CNS neurons (MAGEA12), cardiac titin (TTN); 0 healthy MS | Fatal CNS and cardiac TCR-T trials; 55 nTPM ceiling admits 223 Unsafe genes |
| LY6K | Unsafe (14.8x) | Conjunctiva (14.8% UMI, 9 donors), adult cornea, esophagus (12.0 nTPM), tongue (106 nTPM) | Replicated ocular-surface and squamous mucosal expression |
| HORMAD1 | Unsafe (33.9x) | Eye/corneal basal epithelium (33.9% UMI, 7 donors / 3 studies; Collin cornea 9.5%), tongue, skin, DICE monocytes | Multi-study corneal and mucosal expression not explained by CTSS readthrough |
| BIRC5 (Survivin) | Unsafe (54.2x) | 19 Enhanced IHC organs; colon crypts (199 nTPM), marrow progenitors, cornea; 12 healthy MS peptides | Mitotic gene active across dividing adult stem compartments |
| AFP | Unsafe (98.3x) | Kidney proximal tubular clusters (393.0 nTPM vs. 4 Vital ceiling), cornea (0.052 CP10K), adult hepatic bulk/IHC | Adult renal and hepatic baseline fails general TCR-T safety |

These exclusions highlight two practical boundaries. First, intracellular pMHC targeting and extracellular antibody or CAR-T targeting do not share the same safety window. For example, *CLDN6* is expressed in adult pancreatic ductal single-cell clusters (64.8 / 39.9 / 15.3 nTPM vs. an 8 nTPM Protected ceiling; 8.10× breach) as well as bulk pancreas and basal ganglia, making it Unsafe for intracellular TCR-T. By contrast, CAR-T cells or ADCs binding an extracellular claudin-6 loop buried inside intact normal tight junctions may tolerate low somatic transcription [27]. Keeping gene-level TCR rules strict prevents antibody-tolerant targets from being moved blindly into TCR-T trials.

Second, donor-resolved scRNA-seq and bulk MHC-immunoprecipitation mass spectrometry (MHC-IP MS, including the HLA Ligand Atlas [46]) measure different things. Across 5.92 million endogenous MHC-eluted peptides, *IGF2BP1*, *CLDN6*, *ROPN1*, *DDX43*, *XAGE2*, *LY6K*, *HORMAD1*, and *MAGEA3* all have zero detected healthy somatic peptides, even though *MAGEA3* caused fatal CNS toxicity in patients [6]. Bulk MHC-IP MS pools tens of millions of cells and misses rare (<1–5%) somatic subpopulations that scRNA-seq detects across donors. Tumor MHC-IP MS instead confirms processing and presentation for safe CTAs such as PRAME (26 ex vivo / 97 total tumor peptides), MAGEA4 (15 / 51), and NY-ESO-1 (5 / 9), with zero healthy somatic peptides for CTAG2. Raising the single-cell cluster ceiling to rescue *ROPN1* (35 nTPM) admits 193 Unsafe somatic genes, and raising it to 55 nTPM (*MAGEA3*) admits 223 Unsafe genes while breaking clinical toxicity recall (Technical Report Appendix G).

### 2.3 Clinical TCR-T trials and pure cancer cell lines validate somatic gating

We benchmarked OncoRef against 17 curated clinical TCR-T and ImmTAC trial regimens (Figure 3a,b, Table 3) and cross-checked all 335 human CTAs in 1,037 verified malignant cancer cell lines [22] (Figure 3c). Two CTA trials (MAGEA1 IMA202 with 0% ORR and CT83 with a pending Phase 1 readout [30]) are retained as CTA by OncoRef but held out of the toxicity-calibration denominator (15 active regimens) because an inactive or unreported product does not test whether cytolytic engagement spares normal organs.

![Clinical TCR-T and ImmTAC safety and efficacy calibration](figures/fig-main-3-clinical-tcr-benchmark.png)

**Figure 3 | Calibration against 17 clinical TCR-T and ImmTAC trial regimens and 1,037 pure malignant cancer cell lines.** **a**, Maximum healthy-tissue safety breach ratio (proxy / limit) across clinical targets and known off-target cross-reactive partners; all fatal off-target and severe non-CTA on-target toxicity targets exceed 1.0× (Unsafe), whereas all active safe CTA trials remain below 1.0×. **b**, Curated clinical trial objective response rate (ORR, %) versus CTCAE specificity SAE severity (left) and trial-outcome distribution across all five OncoRef categories (CTA, Unsafe, CA only, RA only, Other; right). **c**, Pure malignant cancer cell-line corroboration across 1,037 DepMap/HPA lines (47.5% of replicated vs. 7.7% of single-sample CTAs; 6.2× purity separation) and peak expression of prominent clinical CTAs.

**Table 3 | Calibration of OncoRef against curated human clinical TCR-T and ImmTAC regimens.**

| Target (-> Cross-Reactivity) | Regimen (HLA) | Activity / ORR | Observed Clinical Toxicity | OncoRef Call (Peak Breach) |
| --- | --- | --- | --- | --- |
| NY-ESO-1 | 1G4-a95:LY / lete-cel (HLA-A*02:01) | n=38, 57.9% ORR | CRS/cytopenias; no attributed solid-organ destruction | CTA (0.062x) |
| CTAG2 | lete-cel / NY-ESO-1-LAGE-1a c259 (HLA-A*02:01) | n=20, 30% ORR | CRS/cytopenias; zero pulmonary or urothelial toxicity | CTA (0.778x) |
| MAGEA4 | afami-cel / c1032 (HLA-A*02:01) | n=52, 36.5% ORR | CRS/cytopenias; zero MAGEA4-directed organ injury | CTA (0.013x) |
| PRAME | anzu-cel / IMA203 (HLA-A*02:01) | n=40, 52.5% ORR | Mostly Gr1–2 CRS; zero renal or adrenal toxicity | CTA (0.75x) |
| MAGEA10 | ADP-A2M10 / c796 SPEAR T-cells (HLA-A*02:01) | n=11, 9.1% ORR | CRS (27%); zero MAGEA10-directed solid-organ toxicity | CTA (0.3x) |
| NY-ESO-1 | TBI-1301 (HLA-A*02:01) | n=9, 33.3% ORR | 1 steroid-responsive Gr3 lung infiltrate (capillary leak vs. peptide) | CTA (0.062x) |
| CEACAM5 | NCI murine anti-CEA(691-699) TCR-T (HLA-A*02:01) | n=3, 33.3% ORR | Severe colitis in 3/3 patients (Gr2–3 diarrhea) | Unsafe (562.9x) |
| MLANA | NCI DMF5 anti-MART-1 TCR-T (HLA-A*02:01) | n=20, 30% ORR | Severe skin rash, ocular uveitis, and Gr3 hearing loss | Unsafe (451.343x) |
| PMEL | NCI murine anti-gp100(154) TCR-T & tebentafusp (HLA-A*02:01) | n=16, 18.8% ORR | Skin rash (15/16), uveitis (4/16), and Gr3 hearing loss | Unsafe (889.104x) |
| TYR | TIL1383I CD8-independent anti-tyrosinase TCR-T (HLA-A*02:01) | n=3, 33.3% ORR | On-target melanocyte destruction (vitiligo); no SAEs | Unsafe (75.25x) |
| MAGEA3 -> MAGEA12;EPS8L2 | NCI murine anti-MAGE-A3(112-120) TCR-T (HLA-A*02:01) | n=9, 55.6% ORR | 2/9 fatal necrotizing leukoencephalopathy (CNS MAGEA12) | Unsafe (13.275x) |
| MAGEA3 -> TTN | Affinity-enhanced anti-MAGE-A3 a3a TCR-T (HLA-A*01:01) | n=2, lethal d4-5 | 2/2 fatal cardiogenic shock days 4–5 (cardiac TTN) | Unsafe (13473.4x) |
| MAGEA3 | NCI 6F9 patient-Treg-derived CD4+ TCR-T (HLA-DPB1*04:01) | n=17, 23.5% ORR | Transient CRS; zero neuro- or cardiotoxicity (MHC-II CD4+) | Unsafe (13.275x) |
| AFP | ADP-A2AFP SPEAR TCR-T (HLA-A*02:01) | n=21, 9.5% ORR | Manageable CRS; no primary autoimmune hepatitis | Unsafe (98.25x) |
| WT1 | TTCR-C4 EBV-specific CD8+ TCR-T (HLA-A*02:01) | n=12, 100% RFS | No WT1-attributed toxicity (prophylactic post-HCT AML) | Unsafe (9.912x) |
| MAGEA1 | IMA202 (HLA-A*02:01) | n=16, 0% ORR | Cytopenias/CRS; 0% ORR precludes cytolytic safety inference | CTA (0x) |
| CT83 | NCI / Rutgers anti-KK-LC-1 TCR-T (HLA-A*01:01) | Phase 1 pending | Phase 1 clinical readout pending | CTA (0.325x) |

Among the 15 clinically active regimens, OncoRef retains all 5/5 active, safe solid-tumor CTA regimens below 1.0× somatic breach: NY-ESO-1 (lete-cel, 57.9% ORR in synovial sarcoma [2, 3]), PRAME (IMA203, 52.5% ORR [4]; brenetafusp [5]), MAGEA4 (afami-cel, 36.5% ORR [1]), CTAG2 (co-targeted with NY-ESO-1, 30.0% ORR [3]), and MAGEA10 (9.1% ORR). OncoRef flags both (2/2) fatal *MAGEA3* trials through *MAGEA12* in brain neurons [6] and cardiac *TTN* (13,473× breach) [7] as well as *MAGEA3* itself (13.3×), and flags all four (4/4) non-CTA on-target toxicity targets: *CEACAM5* (563×; colitis [8]), *MLANA* (451×; uveitis and grade 3 hearing loss [9]), *PMEL* (889×; uveitis and ototoxicity [9]), and *TYR* (75×; vitiligo). Overall, OncoRef flags 6/7 specificity-toxic regimens; the exception is one steroid-responsive grade 3 lung infiltrate in an independent NY-ESO-1 trial (TBI-1301, 33.3% ORR) attributed mainly to cytokine-driven capillary leak [31].

Three clinically active regimens classified as Unsafe did not cause severe organ failure in their specific settings: prophylactic post-transplant *WT1* TCR-T in AML (100% relapse-free survival [28]), low-avidity *AFP* TCR-T in hepatocellular carcinoma (9.5% ORR), and MHC class II-restricted CD4+ *MAGEA3* TCR-T (NCI 6F9, 23.5% ORR [29]). Prophylactic dosing, low avidity, immunoproteasome dependence, or MHC-II restriction can narrow toxicity for a specific receptor, but a general gene-level screen stays conservative for high-affinity MHC-I killing. Separately, across 1,037 pure malignant cell lines (excluding normal and immortalized lines, and unused during tumor calling), 122/257 (47.5%) of replicated CTAs reach ≥10 × H₀ versus 6/78 (7.7%) of single-sample CTAs (6.2-fold separation; Figure 3c), supporting autonomous tumor-cell expression for replicated CTAs.

### 2.4 Safe CTAs span 37% of US cancer mortality and are orthogonal to TMB and checkpoint-blockade response

To estimate clinical reach, we mapped the 335 human CTAs (371 loci) across 10,796 tumors in 68 cancer cohorts weighted by annual US cancer mortality and incidence (Figure 4). At ≥p90 within-sample expression (~31–37 TPM, top 10% of coding transcripts), tumors expressing at least one safe CTA represent 37.0% of US cancer mortality (27.6% at ≥p95, ~65–76 TPM) and 41.2% of US cancer incidence (31.1% at ≥p95; Figure 4a,b). *XAGE1A*/*XAGE1B* leads mortality coverage (12.9% at ≥p90; 10.2% at ≥p95) and *PRAME* leads incidence coverage (15.7% at ≥p90; 10.5% at ≥p95). Removing all MAGE-A, -B, and -C genes still leaves 33.5% of US mortality and 38.0% of US incidence covered. A small greedy panel (*PRAME*, *XAGE1A*/*B*, *MAGEA4*, *MAGEA6*, *NY-ESO-1*, *CSAG1*, *MAGEC2*, and *CTAG2*) accounts for most RNA-positive tumors across lung, melanoma, sarcoma, ovarian, esophageal, head-and-neck, and bladder cohorts (Figure 4c).

![US population mortality and incidence reach of safe CTAs](figures/fig-main-4-population-reach.png)

**Figure 4 | Population-scale US cancer mortality and incidence reach of safe OncoRef CTAs.** **a**, Share of annual US cancer mortality represented by tumors expressing ≥1 CTA at ≥p90 (37.0% overall; 33.5% excluding MAGE-A/B/C; 27.6% at ≥p95). **b**, Share of annual US cancer incidence (41.2% at ≥p90; 31.1% at ≥p95), led by *PRAME*. **c**, Greedy multi-antigen portfolio coverage across the top 20 cancer types (≥p90).

As a positive control, we correlated median TMB with published clinical anti-PD-1 and pooled ICI response rates across 61 cancer types [32]. Median TMB correlated strongly with anti-PD-1 response (Spearman ρ = 0.675) and pooled ICI response (ρ = 0.669; Figure 5a), with viral status adding an independent signal (ρ = 0.321–0.298; multivariate model $R^2 = 0.566$, ρ = 0.677 across 44 cohorts; Figure 5c).

![TMB positive control and CTA orthogonality to TMB and ICI response](figures/fig-main-5-tmb-and-ici-orthogonality.png)

**Figure 5 | Positive-control TMB recapitulation and orthogonality of CTA burden to TMB and checkpoint-blockade response.** **a**, Median TMB strongly predicts clinical anti-PD-1 and pooled ICI response across 61 cancer types (ρ = 0.675 / 0.669). **b**, Per-cancer CTA coverage (≥p90) versus median TMB across 67 cohorts, highlighting low-TMB, ICI-refractory cancers in the upper-left quadrant. **c**, Comparative correlation of TMB, viral etiology, and CTA burden with clinical ICI response (CTA ρ = 0.131–0.140).

Per-cancer CTA coverage showed little correlation with median TMB (n = 67 cohorts; Figure 5b) or checkpoint-blockade response (ρ = 0.131 anti-PD-1; ρ = 0.140 pooled ICI; Figure 5c). Several low-TMB, ICI-refractory cancers sit in the high-CTA, low-TMB quadrant, including synovial sarcoma, uveal melanoma (*PRAME*), ovarian carcinoma, neuroblastoma, and multiple myeloma. Because endogenous T cells rarely clear unmutated germline antigens under PD-1 blockade alone, engineered TCR-T, ImmTAC, and CTA vaccine approaches address a largely non-overlapping patient population.

### 2.5 Most safe Cancer Antigens are intracellular, separating TCR-T from antibody and CAR-T target space

We mapped UniProt transmembrane topology and signal-peptide cleavage across all 375 safe human Cancer Antigens (335 CTAs and 40 CA-only [42]; Figure 6a,b). Most (315, 84.0%) are intracellular or internal-organelle proteins requiring pMHC recognition; 36 (9.6%) are secreted or extracellular-matrix proteins (including *PLAC1*), and 24 (6.4%: 19 with ≥50 aa ectodomains and 5 with 15–49 aa loops) expose cell-surface ectodomains.

![Subcellular localization and cell-surface ectodomain map](figures/fig-main-6-modality-routing.png)

**Figure 6 | Subcellular localization, cell-surface ectodomain map, and paralog-aware peptide subtraction.** **a**, Subcellular routing across all 375 safe human CAs (84.0% intracellular, 9.6% secreted/ECM, 6.4% cell-surface ectodomains) contrasted with 24/24 conventional ADC/CAR-T/RLT targets failing TCR-level safety. **b**, Mature extracellular domain length, tumor expression, and replication across the 24 surface-exposed human Cancer Antigens. **c**, Unsafe somatic 9-mer overlap versus 2-mismatch-safe 9-mer peptides across all 335 safe human CTAs (median 220 safe 2-mm 9-mers; 202/335 share ≥1 Unsafe 9-mer).

All 24 conventional clinical ADC, CAR-T, and radioligand surface targets we tested (including *ERBB2*, *TACSTD2*, *FOLR1*, *NECTIN4*, *FOLH1*, *DLL3*, *CLDN18*, *MSLN*, and *CLDN6*) fail OncoRef's TCR-sensitivity healthy-tissue screen (Figure 6a), reflecting the distinct surfaceome margin used by antibody and combinatorial CAR-T designs [49]. Table 4 lists all 17 replicated (≥2 tumor samples) cell-surface ectodomain human Cancer Antigens, including *ADAM2* (512 aa ectodomain, 54 samples), *FMR1NB* (94 aa, 51 samples), *ADAM18* (503 aa, 40 samples), *CT83* (92 aa, 22 samples), *ERVV-2*, *IZUMO1R*, *CIROP*, *CRIPTO3*, *ZP4*, and the lactation-restricted checkpoint *BTN1A1* (216 aa; Phase 1 antibody hSTC810 [33]). Full coordinates for all 24 surface candidates appear in Supplementary Table S1 (`candidate-surface-topology.csv`).

Passing gene-level somatic safety does not guarantee peptide uniqueness (Figure 6c). Across all 335 safe human CTAs, 202 (60.3%) share at least one 9-mer with an Unsafe somatic protein and 51 share >20%, leaving a median of 220 2-mismatch-safe 9-mers per CTA after subtracting canonical somatic isoforms and somatic non-canonical ORFs (*nuORFdb* [47]). *PRAME* (457 safe 2-mm 9-mers), *DUX4* (367), *TBXT* (299), *PLAC1* (203), *MAGEA4* (201), *NY-ESO-1* (158), and *CTAG2* (154) retain large unique peptide spaces, whereas *MAGEA6* (71.9% overlap with Unsafe *MAGEA3*, leaving 16 safe 2-mm 9-mers) and tandem *GAGE*, *CT45A*, and *POTEH* members (0 safe 2-mm 9-mers) require strict sequence-level epitope filtering.

**Table 4 | Replicated (≥2 tumor samples) cell-surface ectodomain human Cancer Antigens (n = 17 of 24 total).** Complete coordinates for all 24 surface candidates appear in Supplementary Table S1 (`candidate-surface-topology.csv`).

| Protein | Class | Architecture | Max ECD (Total aa) | Peak Tumor (Cohort) | Samples | Safe 2-mm 9-mers |
| --- | --- | --- | --- | --- | --- | --- |
| ADAM2 | CTA-M | Single-pass Type I membrane | 512 (512) | 100.4 (BRCA) | 54 | 683 |
| FMR1NB | CTA-M | Multi-pass transmembrane (2 TM) | 94 (94) | 363.4 (MM) | 51 (49*) | 240 |
| ADAM18 | CTA-M | Single-pass Type I membrane | 503 (503) | 150.0 (LUSC) | 40 | 691 |
| CT83 | CTA-M | Single-pass Type II membrane | 92 (92) | 193.2 (CESC) | 22 | 102 |
| ERVV-2 | CTA-P | Multi-pass transmembrane (2 TM) | 300 (358) | 221.2 (KIRC) | 19 (13*) | 511 |
| IZUMO1R | CTA-F | GPI-anchored ectodomain | 209 (209) | 87.0 (MENINGIOMA) | 18 (0*) | 208 |
| CIROP | CTA-P | Single-pass Type I membrane | 715 (715) | 74.4 (MENINGIOMA) | 17 (0*) | 708 |
| CRIPTO3 | CTA-P | Glycosylated surface coreceptor | 188 (188) | 71.2 (TGCT) | 12 (11*) | 0 |
| ZP4 | CTA-F | Single-pass Type I membrane | 444 (444) | 74.4 (LUSC) | 11 | 518 |
| BTN1A1 | CTA-P | Single-pass Type I membrane | 216 (216) | 427.5 (BRCA) | 6 | 444 |
| SPACA1 | CTA-M | Single-pass Type I membrane | 192 (192) | 23.6 (KIRC) | 5 (4*) | 280 |
| ERVV-1 | CTA-P | Single-pass Type I membrane | 300 (300) | 236.4 (KIRP) | 4 | 457 |
| LYPD4 | CTA-MF | GPI-anchored ectodomain | 199 (199) | 73.7 (BRCA) | 4 | 234 |
| ZAN | CTA-M | Single-pass Type I membrane | 2740 (2740) | 10.5 (TGCT) | 2 | 2,529 |
| KCNU1 | CTA-M | Multi-pass transmembrane (7 TM) | 24 (65) | 43.4 (LIHC) | 10 | 1,077 |
| TMEM89 | CTA-M | Single-pass Type I membrane | 39 (39) | 125.8 (NEC_MERKEL) | 3 (0*) | 141 |
| SLC36A3 | CTA-M | Multi-pass transmembrane (11 TM) | 32 (112) | 79.4 (B_ALL) | 3 | 351 |

### 2.6 Native screening in dogs and mice removes manual exclusion lists and maps conserved CTA orthologs

Applying the same native-unit screen to domestic dog (CanFam3.1, 20,082 protein groups across Bgee, BarkBase, 38-tissue proteomics, 8 healthy 10x scRNA-seq atlases, stimulated PBMC/T-cell panels, and 14 spontaneous tumor cohorts / 706 patients [34, 35, 41]) and laboratory mouse (GRCm39, 21,433 protein groups across Bgee, ImmGen, WT IL-2/IL-15 CD8+ CTLs, 5.09 million adult somatic single cells across 26 organs, and 32 in vivo tumor cohorts / 599 tumors [34, 36, 37, 40]) yields 98 canine CTAs (57 replicated; 94.9% ectopic) and 194 murine CTAs (148 replicated; 89.7% ectopic; Figure 7a, Table 5).

![Multi-species candidate yields and mammalian CTA orthology](figures/fig-main-7-mammalian-orthology.png)

**Figure 7 | Native tri-species screening and mammalian CTA orthology.** **a**, Genome-wide candidate yields and sex-restriction composition across human (335 CTAs), dog (98 CTAs), and mouse (194 CTAs) under identical native-unit screening. **b**, Cross-species symbol-matched mammalian CTA conservation (34/589 ≥2-species groups; 3 conserved across all three species: *CSN2*, *DMRT1*, *LUZP4*).

**Table 5 | Unified genome-wide OncoRef screening yields across human, domestic dog, and laboratory mouse.**

| Species (Taxon) | Reference | Protein Groups (Loci) | Tumor & Cell-Line Scope | CTA (Sex Classes) | CA only | RA only | Other | Unsafe |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Homo sapiens (9606) | Ensembl 115 (GRCh38) | 19,893 (20,099) | 135 cohorts + 1,037 lines | 335 (229 M / 54 P / 12 F / 40 MF) | 40 | 174 | 1,088 | 18,256 |
| Canis lupus familiaris (9615) | Ensembl 98 (CanFam3.1) | 20,082 (20,199) | 14 cohorts (706 pts) + 12 lines | 98 (63 M / 7 P / 4 F / 24 MF) | 89 | 375 | 2,294 | 17,226 |
| Mus musculus (10090) | Ensembl 115 (GRCm39) | 21,433 (21,760) | 32 cohorts (599 tumors) + 7 lines | 194 (121 M / 29 P / 18 F / 26 MF) | 91 | 989 | 2,344 | 17,815 |

Adding species-native stimulated immune RNA-seq removed the need for manual immune exclusion lists in all three species. In dog, paired resting and PHA-stimulated healthy PBMCs plus activated untransduced T cells (GSE226767, GSE247355 [41]) flag *PDCD1*, *TNFRSF4*, *IFNG*, *IL17A*, *IL17F*, *CD70*, *TNFRSF8*, *SIGLEC15*, and nine immune-infiltrate CA-only genes directly from measured expression, while *CTCFL* moves into RA-only. In mouse, WT IL-2/IL-15 effector and memory CD8+ CTLs (GSE261667 [40]) directly flag IL-2-inducible granzymes (*Gzmd*, *Gzme*, *Gzmf*, *Gzmg*; 16–749 TPM), and 5.09 million adult somatic single cells remove 72 somatic-niche false positives, including cerebellar Purkinje-cell *Sycp1*, intestinal-crypt *Hmga2*, and sensory-neuron *Dll3* and *Drgx*.

Dropping single-paper qualitative RT-PCR overrides [39] also resolves murine *P1A* (*Trap1a* [38]). On quantitative data, *Trap1a* passes adult somatic safety in bulk (peak adult somatic organ: 0.74 TPM in bone, setting $H_0 = 1.0$ TPM) and 5.09 million-cell scRNA atlases, reaches 1,023.5× reproductive enrichment (1,023 TPM placenta, 93.6 TPM embryo, 24.4 TPM testis), and reaches 811 TPM in the DBA/2 P815 cell line, yet peaks at only 6.26 TPM (6.26× $H_0$, in CT26) across 32 in vivo mouse cohorts (none of which is an in vivo P815 graft). It therefore classifies as Reproductive Antigen only, illustrating why cell lines are kept separate from in vivo tumor calling.

Cross-species orthology shows how poorly human CTA lists transfer directly to animal models (Figure 7b). Primate-expanded X-linked families (*MAGEA*, *NY-ESO-1*, *SSX*, *GAGE*, *SPANX*, *XAGE*) lack 1:1 mouse orthologs. Across 589 symbol-matched ortholog groups, 34 qualify as CTAs in at least two mammals: 3 in all three (*CSN2*, *DMRT1*, *LUZP4*), 21 human–mouse pairs (including *BTN1A1*, *PLAC1*, *TBXT*, *TEX19*, *ESX1*, and *HOXB1*), and 14 human–dog pairs (preserving *PRAME*, *PASD1*, *PRDM14*, *DPPA5*, and *KHDC3L*, where mice amplified *Pramef*/*Pramel* clusters). Companion dogs therefore provide a spontaneous model for *PRAME* targeting, while mice retain syngeneic models for *BTN1A1*, *TBXT*, and *PLAC1* (Technical Report Appendices H–J).

## 3. Discussion

Prior CTA compendia largely framed target selection as a bulk discovery problem: finding genes enriched in testis and tumor biopsies relative to whole-organ averages (Table 6). Early curated lists (*CTDatabase* [11]) and bulk TCGA/GTEx surveys [12, 13, 43] predated single-cell normal atlases, and newer human tools such as *CTexploreR* [44] and *TANTIGEN 2.0* [45] remain single-species, omit multi-donor rare-cell UMI and corneal safety gates, do not collapse paralogs into protein groups with canonical and *nuORFdb* [47] peptide subtraction, and do not calibrate cutoffs against clinical TCR-T outcomes. Complementary datasets such as the *HLA Ligand Atlas* [46], single-cell neurotoxicity studies [48], and combinatorial surfaceome screens [49] each address one piece of target safety; OncoRef combines them into a single multi-species, configurable screening package.

**Table 6 | Comparison of OncoRef with prior cancer–testis and tumor-antigen resources.**

| Resource | Species & Scope | Healthy-Tissue Safety Gate | Developmental & Sex Axis | Paralog & Peptide Handling | Clinical Validation & Software |
| --- | --- | --- | --- | --- | --- |
| CTDatabase [11] | Human only (~276 genes) | RT-PCR / EST curation (frozen 2009) | Testis-focused; gender-blind | Gene symbols only | None; static web table |
| Wang 2016 / da Silva 2017 [12, 43] | Human only (~1,019 bulk CT) | Bulk GTEx / TCGA only (no scRNA/IHC) | Bulk testis; gender-blind | Gene symbols only | None; static supplement |
| Bruggeman 2018 [13] | Human only (756 germ-cell) | Bulk microdissected testis/somatic | Male germ cells only | Gene symbols only | None (>90% fail rare-cell safety) |
| CTexploreR (Loriot 2025) [44] | Human only (R/Bioconductor) | Bulk GTEx/HPA/CCLE/TCGA; no rare-cell UMI gate | Testis + somatic bulk summary | Gene-level; no peptide subtraction | None; R exploration package |
| TANTIGEN 2.0 [45] | Human only (epitope DB) | Literature-compiled; no proteome safety gate | Mixed tumor/self antigens | Known epitopes only | Literature citations; web DB |
| HLA Ligand Atlas / nuORFdb [46, 47] | Human benign / tumor MS | Bulk MHC-IP MS (blind to <1% somatic niches) | Organ-level ligandome / ncORFs | Peptide-level MS evidence | Complementary positive MS / ncORF layer |
| Dannenfelser 2020 [49] | Human surfaceome CAR-T | Bulk GTEx/HPA surfaceome pairs | Extracellular binders only | Surface-protein pairs | Combinatorial CAR-T logic; no pMHC |
| OncoRef (this work) | Human (335), Dog (98), Mouse (194) | Bulk + donor scRNA UMI + cornea + IHC + stimulated immune | Germline + embryo + placenta; CTA-M/F/P/MF host routing | ProteinGroups + 0/1/2-mm canonical & ncORF subtraction | 17 clinical TCR-T regimens + 1,037 cell lines; parameterizable Python API |

Combining donor-resolved scRNA-seq with endogenous immunopeptidomics clarifies how to use both assays in target vetting. Healthy bulk MHC-IP MS detected zero somatic peptides for *IGF2BP1*, *CLDN6*, *ROPN1*, *XAGE2*, *LY6K*, *HORMAD1*, and *MAGEA3*, meaning healthy-organ MS alone would not have prevented the fatal *MAGEA3* CNS trial [6]. Bulk immunoprecipitation averages tens of millions of cells and misses rare vital subpopulations (<1% of an organ), whereas scRNA-seq cannot verify proteasomal processing or HLA presentation. The two assays work best in sequence: donor-resolved scRNA-seq filters out rare somatic expression, and tumor MHC-IP MS confirms that somatic-safe candidates are actually presented on tumor HLA.

Two findings bear directly on therapeutic strategy. First, intracellular TCR targets and extracellular antibody or CAR-T targets occupy nearly disjoint gene sets: 84.0% of safe human cancer antigens are intracellular, while all 24 clinical ADC, CAR-T, and radioligand benchmarks fail TCR-level transcriptional silence. Extracellular binders rely on density thresholds, internalization, or tight-junction shielding (as in *CLDN6* [27]) that do not protect normal cells from MHC-I T-cell killing. Second, CTA prevalence across cancers is nearly independent of TMB and anti-PD-1 response (ρ = 0.131–0.140, versus ρ = 0.675 for TMB), covering 37.0% of US cancer mortality at ≥p90 and concentrating in low-TMB, checkpoint-refractory tumors such as synovial sarcoma, uveal melanoma, ovarian cancer, neuroblastoma, and myeloma.

This screening catalog has four main limitations. Tumor RNA expression does not prove HLA-specific presentation, so clinical candidates still require allele-level binding validation, 0/1/2-mismatch self-peptide subtraction across all splice isoforms, and primary-cell cytotoxicity testing against distant mimicry such as *TTN* [7]. Single-sample (n = 1) CTAs show 6.2-fold lower support in pure cancer cell lines than replicated CTAs and warrant independent cohort confirmation before prioritization. Current normal atlases still under-sample small sensory niches (olfactory epithelium, taste buds, inner-ear hair cells), and pediatric applications must respect postnatal developmental windows flagged in the catalog (such as *AMELX* in developing tooth enamel). Because every threshold, replication floor, and tissue-tier rule is exposed via configurable criteria in OncoRef, users can adjust safety margins for their specific modality, patient anatomy, and species without rebuilding the underlying evidence tables.

## 4. Methods

**Reference proteomes, protein groups, and isoform 9-mer overlap.** Coding proteomes were anchored to Ensembl 115 (GRCh38) for human (19,893 protein groups; 20,099 coding loci; 245,535 splice isoforms), Ensembl 98 (CanFam3.1) for dog (20,082 groups; 20,199 loci; 45,036 isoforms), and Ensembl 115 (GRCm39) for mouse (21,433 groups; 21,760 loci; 66,037 isoforms). Genes encoding identical canonical amino-acid sequences within a species were merged into deterministic protein groups keyed by sequence SHA-256, and member RNA counts or TPMs were summed within each sample prior to cohort aggregation. Every annotated splice isoform of a candidate was checked against 9-mers from Unsafe proteins; groups with ≥95% 9-mer overlap against Unsafe sequences were excluded, and 563 human selenocysteine or non-AUG-initiated groups remain held pending full 21-amino-acid modeling.

**Artifact filtering.** Three sequencing artifacts were filtered before enrichment scoring: multi-donor replication guards in healthy bulk and single-cell atlases to remove single-flowcell index hopping; bulk-versus-snRNA and IHC/MS checks to separate strictly nuclear unspliced readthrough (*PABIR2* → *PLAC1*, *EPO* → *ZAN*, *ARHGAP6* → *AMELX*, *NOP10* ↔ *NUTM1*) from mature cytoplasmic mRNA; and a ≤2.5% olfactory-receptor read-share filter to exclude gDNA-contaminated tumor libraries.

**Organ-tier taxonomy, healthy-tissue screening, and calibrated rules.** Healthy somatic compartments across all three mammals were mapped to Vital (brain, heart, lung, liver, kidney, adrenal, marrow, GI mucosa, eye; bulk ceiling ≤4 TPM), Protected (pancreas, endocrine, sensory, peripheral nerve, salivary, activated immune; ≤8 TPM), Manageable (thyroid, adipose, mature keratinocytes; ≤16 TPM hold / ≤128 TPM Unsafe), or Disposable (hair follicle, cutaneous melanocytes, gallbladder, tonsil, appendix; ≤32 TPM) tiers. Adult thymus was held in thymic scope outside *N* and *D*, and reproductive, accessory-tract, placental, mammary, and embryonic compartments were segregated for Stage 3 and host routing. Healthy-tissue datasets were gated in their native units: bulk RNA (GTEx v11 [15], HPA [16], Bgee 15.2 [34], BarkBase [35]), sorted resting and stimulated immune panels (human DICE [19], Monaco [20], HPA blood; mouse ImmGen [37], BMDM, splenic NK, WT IL-2/IL-15 CD8+ CTLs [40]; dog PHA-stimulated PBMCs and activated T cells [41]), donor-resolved single-cell UMI atlases (≥1% ≥2-UMI across ≥2 studies and ≥10 cells, or ≥5% in one study; Tabula Sapiens [18], CZ CELLxGENE Census, Tabula Muris [36], and eight canine 10x atlases), adult human cornea scRNA (0.04 CP10K Vital cutoff), HPA single-cell clusters [17], and normal IHC or proteomics [16]. Finite-sample donor upper bounds used min(quantile 0.95, second-highest biological replicate) across groups with ≥2 donors. Confirmed negative HPA IHC in a compartment raises its RNA ceiling by 2× (Uncertain), 4× (Supported), or 8× (Enhanced), retrospectively calibrated on *PRAME* IMA203 safety [4]. *CTAG2* lung/bladder clearance is scoped to the LAGE-1a isoform (ENST00000369585, retrospectively calibrated on lete-cel c259 [3]) while leaving LAGE-1b unverified, and *DUX4* sums its multicopy D4Z4 loci with nuclear snRNA spillover checks.

**Symmetric 10 × H₀ enrichment and sensitivity sweeps.** For each somatic-safe protein group, the baseline was $H_0 = \max(N, D, 1\text{ TPM})$, where $N$ is peak non-disposable somatic bulk TPM and $D$ is peak disposable bulk TPM. CA admission required ≥10 × H₀ in at least one QC-passing in vivo patient tumor (135 human, 14 canine, and 32 murine cohorts; pure cell lines (1,037 human [22], 12 canine, 7 murine) were used only for purity checks). RA admission required ≥10 × H₀ in adult germline, placenta, or native-TPM preimplantation embryo and sorted spermatogenic datasets [23–26]. CTAs were defined as CA ∩ RA, with five explicit human boundary rescues (3 protamine-diluted germline TFs and 2 replicated fetal UMI-CPM genes) recorded in decision metadata. All thresholds, replication floors, tissue ceilings, and tissue sets are configurable for sensitivity sweeps (Technical Report Appendix G, Fig. S1).

**Host anatomy routing, peptide subtraction, clinical benchmark, and topology.** Sex restriction partitions CTAs into CTA-M, CTA-F, CTA-P, and CTA-MF, which are filtered against patient anatomy (sex, pregnancy, lactation, or resection) while enforcing a ≥10× tumor margin over protected host organs. Peptide subtraction indexes all 8–11-mers across Unsafe isoforms, host-excluded isoforms, and somatic non-canonical ORFs (*nuORFdb* [47]) for 0/1/2-mismatch Hamming filtering. Clinical calibration compared 17 human TCR-T and ImmTAC regimens [1–9, 28–31] against peak healthy-tissue breach ratios for each target and known cross-reactive partner. US mortality and incidence reach were computed across 10,796 tumors in 68 cohorts at ≥p90 and ≥p95 cutoffs and correlated against median TMB, viral status, and anti-PD-1 / pooled ICI ORR [32]. Subcellular localization and mature ectodomain bounds were extracted from pinned UniProt annotations across 375 human CAs and 24 clinical surface benchmarks [42]. Cross-species orthology compared symbol-matched CTA calls across human, dog, and mouse.

## 5. Data and Code Availability

Catalog tables, provenance receipts, Python/CLI software (`pip install oncoref`, v1.66.2, policy `oncoref.target-selection.2026-12-08.2`), the interactive Antigen Explorer (`docs/antigen-explorer.html`), build scripts, and the [Comprehensive Technical Report (Appendices A–J)](../antigen-technical-report.md) are available under the Apache-2.0 license at [https://github.com/pirl-unc/oncoref](https://github.com/pirl-unc/oncoref). Cross-species queries, alias resolution, custom criteria, and peptide subtraction are exposed via `oncoref.antigens` (`resolve`, `table`, `explain`, `evaluate`, `sweep`, and `subtract`).

## References

1. D'Angelo SP, Araujo DM, Abdul Razak AR, et al. Afamitresgene autoleucel for advanced synovial sarcoma and myxoid round cell liposarcoma (SPEARHEAD-1): an international, open-label, phase 2 trial. *Lancet* 403, 1460–1471 (2024).
2. Robbins PF, Kassim SH, Tran TL, et al. A pilot trial using lymphocytes genetically engineered with an NY-ESO-1-reactive T-cell receptor: long-term follow-up and correlates with response. *Clin. Cancer Res.* 21, 1019–1027 (2015).
3. D'Angelo SP, Melchiori L, Merchant MS, et al. Antitumor activity associated with prolonged persistence of adoptively transferred NY-ESO-1 c259T cells in synovial sarcoma. *Cancer Discov.* 8, 944–957 (2018).
4. Wermke M, Araujo DM, Chatterjee M, et al. Autologous T cell therapy for PRAME+ advanced solid tumors in HLA-A*02+ patients: a phase 1 trial. *Nat. Med.* 31, 2365–2374 (2025).
5. Hamid O, Sato T, Davar D, et al. Results from phase 1 dose escalation of IMC-F106C (brenetafusp), a PRAME × CD3 ImmTAC bispecific, in advanced solid tumors. *Nat. Med.* 31, 1188–1199 (2025).
6. Morgan RA, Chinnasamy N, Abate-Daga D, et al. Cancer regression and neurological toxicity following anti-MAGE-A3 TCR gene therapy. *J. Immunother.* 36, 133–151 (2013).
7. Linette GP, Stadtmauer EA, Maus MV, et al. Cardiovascular toxicity and titin cross-reactivity of affinity-enhanced T cells in myeloma and melanoma. *Blood* 122, 863–871 (2013).
8. Parkhurst MR, Yang JC, Langan RC, et al. T cells targeting carcinoembryonic antigen can mediate regression of metastatic colorectal cancer but induce severe transient colitis. *Mol. Ther.* 19, 620–626 (2011).
9. Johnson LA, Morgan RA, Dudley ME, et al. Gene therapy with human and mouse T-cell receptors mediates cancer regression and targets normal tissues expressing cognate antigen. *Blood* 114, 535–546 (2009).
10. van der Bruggen P, Traversari C, Chomez P, et al. A gene encoding an antigen recognized by cytolytic T lymphocytes on a human melanoma. *Science* 254, 1643–1647 (1991).
11. Almeida LG, Sakabe NJ, deOliveira AR, et al. CTdatabase: a knowledge-base of high-throughput and curated data on cancer-testis antigens. *Nucleic Acids Res.* 37, D816–D819 (2009).
12. Wang C, Gu Y, Zhang K, et al. Systematic identification of genes with a cancer-testis expression pattern in 19 cancer types. *Nat. Commun.* 7, 10499 (2016).
13. Bruggeman JW, Koster J, Lodder P, Repping S, Hamer G. Massive expression of germ cell-specific genes is a hallmark of cancer and a potential target for cancer treatment. *Oncogene* 37, 5694–5700 (2018).
14. Carter JA, Matta B, Battaglia J, et al. Identification of pan-cancer/testis genes and validation of therapeutic targeting in triple-negative breast cancer. *Cancer Immunol. Res.* 11, 435–448 (2023).
15. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 369, 1318–1330 (2020).
16. Uhlén M, Fagerberg L, Hallström BM, et al. Tissue-based map of the human proteome. *Science* 347, 1260419 (2015).
17. Karlsson M, Zhang C, Méar L, et al. A single-cell type transcriptomics map of human tissues. *Sci. Adv.* 7, eabh2169 (2021).
18. Tabula Sapiens Consortium. The Tabula Sapiens: a multiple-organ, single-cell transcriptomic atlas of humans. *Science* 376, eabl4896 (2022).
19. Schmiedel BJ, Singh D, Madrigal A, et al. Impact of genetic polymorphisms on human immune cell gene expression (DICE). *Cell* 175, 1701–1715 (2018).
20. Monaco G, Lee B, Xu W, et al. RNA-seq signatures normalized by mRNA abundance allow absolute deconvolution of human immune cell types. *Cell Rep.* 26, 1627–1640 (2019).
21. Cancer Genome Atlas Research Network. The Cancer Genome Atlas Pan-Cancer analysis project. *Nat. Genet.* 45, 1113–1120 (2013).
22. Ghandi M, Huang FW, Jané-Valbuena J, et al. Next-generation characterization of the Cancer Cell Line Encyclopedia. *Nature* 569, 503–508 (2019).
23. Yan L, Yang M, Guo H, et al. Single-cell RNA-seq profiling of human preimplantation embryos and embryonic stem cells. *Nat. Struct. Mol. Biol.* 20, 1131–1139 (2013).
24. Xue Z, Huang K, Cai C, et al. Genetic programs in human and mouse early embryos revealed by single-cell RNA sequencing. *Nature* 500, 593–597 (2013).
25. Wang M, Liu X, Chang G, et al. Single-cell RNA sequencing analysis reveals sequential cell fate transition during human spermatogenesis. *Cell Stem Cell* 23, 599–614 (2018).
26. Gong S, Gaccioli F, Dopierala J, et al. The RNA landscape of the human placenta in health and disease. *Nat. Commun.* 12, 2639 (2021).
27. Mackensen A, Haanen JBAG, Koenecke C, et al. CLDN6-specific CAR-T cells plus amplifying RNA vaccine in relapsed or refractory solid tumors: the phase 1 BNT211-01 trial. *Nat. Med.* 29, 2844–2853 (2023).
28. Chapuis AG, Egan DN, Bar M, et al. T cell receptor gene therapy targeting WT1 prevents acute myeloid leukemia relapse post-transplant. *Nat. Med.* 25, 1064–1072 (2019).
29. Lu YC, Parker LL, Lu T, et al. Treatment of patients with metastatic cancer using a major histocompatibility complex class II-restricted T-cell receptor targeting the cancer germline antigen MAGE-A3. *J. Clin. Oncol.* 35, 3322–3329 (2017).
30. Marcinkowski B, Stevanović S, Helman SR, et al. Cancer targeting by TCR gene-engineered T cells directed against Kita-Kyushu lung cancer antigen-1. *J. Immunother. Cancer* 7, 229 (2019).
31. Ishihara M, Kitano S, Kageyama S, et al. NY-ESO-1-specific redirected T cells with endogenous TCR knockdown mediate tumor response and cytokine release syndrome. *J. Immunother. Cancer* 10, e003811 (2022).
32. Yarchoan M, Hopkins A, Jaffee EM. Tumor mutational burden and response rate to PD-1 inhibition. *N. Engl. J. Med.* 377, 2500–2501 (2017).
33. Kim YS, Lin Q, Glazer PM, et al. BTN1A1 is a novel immune checkpoint mutually exclusive to PD-L1 and targetable with the humanized antibody hSTC810. *J. Immunother. Cancer* 12, e008303 (2024).
34. Bastian FB, Roux J, Niknejad A, et al. The Bgee suite: integrated curated expression atlas and comparative transcriptomics in animals. *Nucleic Acids Res.* 49, D831–D847 (2021).
35. Megquier K, Genereux DP, Hekman J, et al. BarkBase: epigenomic annotation of canine genomes. *Genes* 10, 433 (2019).
36. Tabula Muris Consortium. Single-cell transcriptomics of 20 mouse organs creates a Tabula Muris. *Nature* 562, 367–372 (2018).
37. Yoshida H, Lareau CA, Ramirez RN, et al. The cis-regulatory atlas of the mouse immune system (ImmGen). *Cell* 176, 897–912 (2019).
38. Van den Eynde B, Lethé B, Van Pel A, De Plaen E, Boon T. The gene coding for a major tumor rejection antigen of tumor P815 is identical to the normal gene of syngeneic DBA/2 mice. *J. Exp. Med.* 173, 1373–1384 (1991).
39. Sarma S, Guo Y, Guilloux Y, Lee C, Bai XF, Liu Y. Cytotoxic T lymphocytes to an unmutated tumor rejection antigen P1A: normal development but restrained effector function in vivo. *J. Exp. Med.* 189, 811–820 (1999).
40. Marchingo JM, Sinclair LV, Howden AJM, Cantrell DA. Pim1 and Pim2 kinases regulate CD8+ T cell expansion and effector differentiation in response to IL-2 and IL-15 (GSE261667). *eLife* 14, RP103069 (2025).
41. Gingrich AA, Reiter TE, Judge SJ, et al. Comparative immunogenomics of canine and human activated leukocytes and CAR-T cells (GSE226767; GSE247355). *Mol. Ther. Oncol.* 32, 200790 (2024).
42. UniProt Consortium. UniProt: the universal protein knowledgebase in 2025. *Nucleic Acids Res.* 53, D609–D617 (2025).
43. da Silva VL, Fonseca AF, Fonseca M, et al. Genome-wide identification of cancer/testis genes and their association with prognosis in a pan-cancer analysis. *Oncotarget* 8, 92966–92977 (2017).
44. Loriot A, Devis J, Gatto L, De Smet C. CTexploreR: a Bioconductor package for the systematic exploration of cancer-testis genes. *PLOS Genet.* 21, e1011734 (2025).
45. Zhang G, Chitkushev L, Olsen LR, Keskin DB, Brusic V. TANTIGEN 2.0: a knowledge base of tumor T cell antigens and epitopes. *BMC Bioinformatics* 22(Suppl 8), 40 (2021).
46. Marcu A, Bichmann L, Kuchenbecker L, et al. HLA Ligand Atlas: a benign reference of HLA-presented peptides to improve T-cell-based cancer immunotherapy. *J. Immunother. Cancer* 9, e002071 (2021).
47. Ouspenskaia T, Law T, Clauser KR, et al. Unannotated proteins expand the MHC-I-restricted immunopeptidome in cancer. *Nat. Biotechnol.* 40, 209–217 (2022).
48. Parker KR, Migliorini D, Perkey E, et al. Single-cell analyses identify brain mural cells expressing CD19 as potential off-tumor targets for CAR-T immunotherapies. *Cell* 183, 126–142 (2020).
49. Dannenfelser R, Allen GM, VanderSluis B, et al. Discriminatory power of combinatorial antigen recognition in cancer T cell therapies. *Cell Syst.* 11, 215–228 (2020).
