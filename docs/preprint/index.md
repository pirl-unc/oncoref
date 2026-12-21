# Defining cancer–testis antigens and mapping their expression across cancers

**Alex Rubinsteyn**

*Department of Genetics, Computational Medicine Program, and Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA*

[alex.rubinsteyn@unc.edu](mailto:alex.rubinsteyn@unc.edu)

Preprint · 20 December 2026 · OncoRef v1.67.36

[Download PDF](oncoref-antigen-preprint.pdf) · [LaTeX source](oncoref-antigen-preprint.tex) · [Technical report](../antigen-technical-report.md) · [Report PDF](../antigen-whitepaper/oncoref-antigen-technical-report.pdf) · [Supplementary Table S1](tables/candidate-surface-topology.csv) · [Table S2](tables/checkpoint-sources.csv) · [Table S3](tables/checkpoint-estimates.csv) · [Human candidates](tables/human-candidates.csv) · [Paired coverage](tables/definition-coverage.csv) · [Additional coverage](tables/additional-coverage.csv) · [Mouse models](tables/mouse-tumor-support.csv) · [Canine cancers](tables/dog-tumor-support.csv) · [Animal cohorts](tables/animal-cohorts.csv) · [Nomination sources](tables/nomination-sources.csv) · [Species inputs](tables/species-inputs.csv)

## Abstract

We define a cancer–testis antigen (CTA) as an eligible protein group enriched in both tumors and reproductive or developmental tissues, relative to a common healthy-tissue baseline. Eligibility requires adequate measurements, limited expression in other healthy tissues and acceptable sequence specificity. We apply a default tenfold threshold within each species, with documented single-cell and protamine-dilution qualification routes. Of 335 human CTAs, 225 showed tumor enrichment only outside their mapped tissue lineages, 12 only within them and 98 in both settings. Of 2,233 protein groups nominated by 11 sources, 253 qualified. Among 10,796 tumor specimens, 4,171 expressed at least one nominated CTA in the top tenth of their RNA expression distribution. Adding the 82 CTAs outside the nomination set raised this count to 4,467. Of the 296 additional specimens, 245 showed only mapped lineage matches (including 240 prostate tumors) and 51 expressed a candidate outside its mapped lineage. Treating *TBXT* as a chordoma lineage marker, consistent with its notochordal biology, reduced those outside-lineage gains from 51 to 36 without changing membership. We applied the same definition to mouse tumor models and spontaneous cancers in dogs. Separating CTA membership from tissue lineage distinguishes mapped lineage matches from ectopic expression without equating a tissue-map match with demonstrated cellular origin.

## 1. Introduction

When a prostate tumor expresses a gene that is abundant in healthy prostate, does that gene count as a cancer–testis antigen (CTA)? The original concept linked tumors to germ cells [10–14]. Extending it to pregnancy, lactation and development captures other restricted expression patterns. It also raises a second question. Does a tumor express the gene outside its usual lineage, or does it retain a feature of its tissue of origin?

A tumor antigen can be abundant in cancer and still pose a risk if a small population of healthy cells expresses it. T cells engineered with a T-cell receptor (TCR-T cells) recognize peptides displayed by human leukocyte antigen (HLA) molecules. These peptides can come from intracellular proteins as well as surface proteins.

Trials targeting MAGEA4, NY-ESO-1 and PRAME reported responses in solid tumors [1–5]. Two MAGEA3-directed trials reported fatal events. In one, the receptor cross-reacted with a peptide from cardiac titin [7]. In the other, the peptide responsible for neurologic injury remains unresolved [6, 50]. Trials targeting CEACAM5, MLANA and PMEL also reported injury to healthy tissues [8, 9].

Whole-organ RNA measurements can dilute signals from rare cells. For example, single-cell analysis identified CD19 in cells surrounding brain blood vessels. The finding suggests a possible mechanism for neurotoxicity after CD19-directed chimeric antigen receptor (CAR) T-cell therapy [48].

We separated the rule for membership from the interpretation of expression in each cancer. We compared the resulting catalog with curated nominations [12–14, 30, 43, 44] and measured the contribution of lineage retention in the same tumors. We then used species-specific data to identify mouse models expressing each candidate and to describe spontaneous cancers in dogs [34–41].

## 2. Results

### 2.1 A quantitative definition of cancer–testis antigens

**A CTA is an eligible protein group enriched in both tumors and reproductive or developmental tissues, relative to a common healthy-tissue baseline.** We group genes encoding identical canonical proteins and sum their RNA measurements within each specimen. Eligibility requires adequate data, expression below the applicable limits in other healthy tissues and enough sequence distinct from excluded proteins (Methods).

Among eligible groups, tumor enrichment defines a cancer antigen (CA). Reproductive or developmental enrichment defines a reproductive antigen (RA). **CTA = CA ∩ RA.** Both comparisons use the same healthy baseline (H₀) for that group in that species. The default threshold is ten times H₀. One qualifying tumor suffices, whereas a cultured cell line alone cannot establish tumor enrichment. Healthy prostate is classified as a male accessory reproductive gland alongside seminal vesicle and epididymis, so 21 human CTAs include prostate among their qualifying compartments; eligible proteins reaching 10 × H₀ in healthy prostate (for example, *TGM4*, *SEMG2* and *PATE1*) qualify as RAs without testis or embryonic expression.

In humans, 20,099 protein-coding loci formed 19,893 groups (Figure 1). For example, CTAG1A and CTAG1B encode the same NY-ESO-1 protein. We excluded 18,256 groups on healthy-tissue evidence (Unsafe). Passing this step alone cannot establish clinical safety.

![A common rule for each species](figures/fig1-pipeline-architecture.png)

**Figure 1a | A common rule for each species.** Each species supplies its own proteome, healthy baseline, reproductive data and tumors. We apply both expression criteria after the eligibility checks.

The 335 human CTAs represent 371 loci. Another 40 groups met only the tumor criterion and 174 met only the reproductive criterion. The remaining 1,088 groups were ineligible or lacked sufficient evidence for either designation.

![Classification of human proteins](figures/fig2-human-proteome-partition.png)

**Figure 1b | Classification of human proteins.** Each group contributes to one category. The horizontal axis is logarithmic.

Of 335 human CTAs, 330 met both tenfold thresholds directly in bulk or full-length TPM data. The remaining 5 qualified through two documented reproductive routes (Methods, Table S4, Table S12). First, 3 germ-cell candidates (*FOXR2*, *PPP4R3C* and *SPATA31A3*) met the protamine-dilution rule in bulk testis (5–10 × H₀ with near-zero somatic baseline, replicated testis donors and germ-cell single-cell RNA support). Second, 2 met developmental UMI single-cell pseudobulk criteria: *AMELX* in fetal tooth ameloblasts across two developmental age groups [57] and *HOXB1* in an early-organogenesis embryo [56].

**Where does a CTA appear?** We use **lineage retention** when the cancer arises in a tissue associated with the protein. We call expression outside the mapped lineage **ectopic**. At the tumor enrichment threshold, 225 CTAs showed ectopic expression only, 12 showed lineage retention only and 98 showed both. These labels describe observations after classification. Neither pattern changes whether a group qualifies.

Tier 1 comprises 257 CTAs with at least two qualifying tumor observations. We count each identified patient once and each sample without a patient identifier once. For 225 CTAs we could confirm expression in at least two distinct patients. For the other 32, the available identifiers do not establish this. Tier 2 comprises the 78 CTAs supported by a single sample.

Lowering the enrichment threshold to fivefold increased the total to 422, with 259 in Tier 1. Raising it to twentyfold reduced the total to 232, with 212 in Tier 1. At twentyfold, NY-ESO-1 and CTAG2 no longer qualified. The full sensitivity analysis appears in Appendix G of the technical report.

### 2.2 Which nominated proteins meet the definition?

The 11 sources in our comparison nominated 2,233 distinct protein groups (Table S11). Of these, 1,760 (78.8%) exceeded a healthy-tissue limit and 220 fell outside the definition for other reasons. The remaining 253 qualified as CTAs (Figure 2a).

![Classification of nominated protein groups](figures/fig6-published-cta-nominations.png)

**Figure 2a | Classification of nominated protein groups.** Each of the 2,233 groups counts once across sources. The 82 CTAs without a nomination fall outside this denominator.

Another 82 CTAs had no nomination in this set. OncoRef links 75 of them to publications in other roles. For example, *TGM4* was already described as a prostate antigen [51]. We use nomination status solely to define the comparison.

Of those 82 groups, 65 showed only ectopic expression, 15 showed both patterns and 2 showed lineage retention alone. In non-prostate tumors, 81 of the 82 reached the enrichment threshold. Only *SEMG2* reached it exclusively in prostate tumors.

We found repeated tumor observations for 63 of the 82 groups. We also checked an independent panel of malignant cell lines. At least one line reached 10 × H₀ for 17/82 candidates, including 16/63 in Tier 1. Among the 17, the three with the most tumor observations were MBD3L2 (EW8, 30.3 nTPM), MBD3L3 (EW8, 1,031.1 nTPM) and TSPY8 (U266B1, 15.0 nTPM).

Some candidates showed a different pattern in culture. KHDC3L reached the threshold in 106 patients and ERVV-2 in 13 identified patients. Neither reached its threshold in any cell line.

We grouped candidates by the reproductive tissues in which they were expressed (Figure 2b). Male-restricted CTAs (CTA-M, 229) outnumbered female-restricted CTAs (CTA-F, 12) by 19.1 to one. The latter were *ACCSL*, *CPSF4L*, *CSN2*, *DPPA3*, *IZUMO1R*, *KHDC3L*, *LALBA*, *PRR23E*, *TBXT*, *VRTN*, *ZAR1L*, *ZP4*. Another 54 belonged to the pregnancy or lactation class (CTA-P), and 40 showed reproductive expression in both sexes (CTA-MF).

The organs present in a given patient determine which normal tissues require review. In the model for nonpregnant, nonlactating female adults, 283 candidates lacked an exposed reproductive organ and 271 also met the tenfold margin over protected organs. For male adults the corresponding counts were 66 and 62. Table 1 lists examples across the four classes.

![Reproductive expression classes](figures/fig7-sex-restriction-asymmetry.png)

**Figure 2b | Reproductive expression classes.** Stacked bars show the counts of human CTAs (335) and RA-only groups (174) in each reproductive expression class. The inset summarizes how many CTAs meet the tenfold margin over protected organs present under each anatomical assumption.

**Table 1 | Twenty human CTAs.** Patients are distinct identified individuals with a tumor at or above 10 × H₀ (cohorts without resolved patient identifiers, such as the 20 chordoma specimens for TBXT, are excluded from this count; Table S4). Peak values show the highest tumor expression in TPM and the highest cell-line expression in normalized TPM (nTPM), even when the cell line falls below threshold.

| CTA | Class | Patients | Peak tumor (TPM) | Top line (nTPM) | Notes |
| --- | --- | --- | --- | --- | --- |
| PRAME | CTA-MF | 1,206 | SCLC (3,692) | K-562 (651) | IMA203 confirmed responses in 11/38 patients (28.9%) [4] |
| NY-ESO-1 | CTA-M | 552 | SARC_SYN (944) | LCLC-103H (626) | 1G4 responses in 11/18 synovial sarcomas and 11/20 melanomas [2] |
| MAGEA4 | CTA-M | 745 | SCLC (3,202) | C-33 A (1,322) | Afami-cel pooled 19/52 (36.5%) ORR in SPEARHEAD-1 [1] |
| CTAG2 | CTA-MF | 375 | OV (604) | HuH28 (455) | LAGE-1a shares the NY-ESO-1 epitope targeted by lete-cel [5] |
| XAGE1A/B | CTA-M | 988 | BRCA (4,069) | NCI-H1355 (2,525) | Highest mortality-weighted RNA coverage at the 95th percentile (10.2%) |
| MAGEA6 | CTA-M | 1,545 | SCLC (539) | DMS 454 (341) | Shares 71.9% of its nine-residue peptides with MAGEA3 |
| MAGEA1 | CTA-M | 697 | SCLC (346) | NCI-H1930 (202) | Early MAGE antigen expressed in SCLC, melanoma, and HNSCC |
| MAGEA10 | CTA-M | 287 | SCLC (511) | NCI-H446 (179) | Clinical TCR-T target in lung, urothelial, and head-and-neck tumors |
| MAGEC2 | CTA-M | 557 | NET_LUNG (682) | Hs 695T (488) | Frequent reactivation in melanoma, lung, and neuroendocrine tumors |
| CSAG1 | CTA-M | 960 | THCA (891) | CAL-78 (238) | Broad Xq28 antigen across thyroid, sarcoma, and melanoma |
| SSX1 | CTA-M | 241 | SARC_OS (267) | SNU-738 (358) | Synovial sarcoma and osteosarcoma cancer-germline target |
| SSX2/B | CTA-M | 31 | KIRC (340) | KM-H2 (314) | SSX2 and SSX2B encode identical proteins |
| PAGE2 | CTA-M | 483 | NBL (1,466) | U266B1 (751) | High-abundance neuroblastoma, lung, and multiple myeloma antigen |
| CT83 | CTA-M | 22 | CESC (193) | NCI-H1869 (195) | Also known as KK-LC-1 [30] |
| PLAC1 | CTA-M | 50 | WILMS (153) | KMS-20 (39) | Secreted trophoblast antigen reactivated in Wilms and epithelial tumors |
| TBXT | CTA-F | 6 | SARC_CHOR (1,126) | NCI-H460 (983) | Brachyury, a notochord transcription factor in chordoma [52] |
| DUX4 | CTA-P | 2 | B_ALL (28) | KMS-27 (82) | Early embryonic transcription factor in B-ALL and solid tumors |
| ADAM2 | CTA-M | 54 | BRCA (100) | HUTU80 (8) | Cell-surface metalloprotease (512 aa ectodomain) in breast and lung cancer |
| FMR1NB | CTA-M | 49 | MM (363) | HuH28 (208) | Cell-surface ectodomain CTA (94 aa) in myeloma, melanoma, and sarcoma |
| BTN1A1 | CTA-P | 6 | BRCA (428) | DMS 53 (19) | Lactation-associated antibody target [33] |

The reasons for exclusion differed by tissue and assay (Table 2, showing eight excluded proteins from the 11-source CTA nomination set and four widely studied tumor antigens outside it). For example, pancreatic duct cells expressed CLDN6 at up to 64.8 nTPM, above the 8 nTPM limit. CLDN6 has also been studied as a CAR T-cell target [27]. Surface accessibility matters for a CAR, whereas a TCR can recognize a processed peptide even if the intact protein is inaccessible.

**Table 2 | Twelve widely studied candidates that exceeded healthy-tissue limits.** Eight proteins appear in the 11-source CTA nomination set (Table S11); † marks four widely studied tumor antigens outside that set (CLDN6, WT1, XAGE2 and AFP). The ratio is the highest measured signal divided by the corresponding assay limit; a ratio above one exceeds that limit. Each row lists selected observations.

| Protein | Ratio | Healthy tissue evidence | Interpretation |
| --- | --- | --- | --- |
| IGF2BP1 | 1.73× | Kidney collecting ducts (7.0–8.7 nTPM) and bronchus (8.4 nTPM) | Staining and single-cell RNA agree in both organs |
| ROPN1 | 4.11× | Cardiomyocytes (13.0 nTPM) and salivary cells (32.9 nTPM) | The related protein ROPN1B is also expressed in heart and brain |
| CLDN6† | 8.10× | Pancreatic duct cells (up to 64.8 nTPM), whole pancreas and basal ganglia | Pancreatic expression exceeds the 8 nTPM limit |
| PRSS21 | 8.25× | Eosinophils (33.0 nTPM), progenitor cells (10.0 TPM) and lung macrophages | Five assays flag expression in healthy tissues |
| WT1† | 9.91× | Mesothelial cells (79.3 nTPM), renal podocytes and marrow | Mass spectrometry detected seven peptides in healthy tissue |
| DDX43 | 11.6× | Lung macrophages, kidney, liver, vascular cells and immune cells | Five assays flag expression despite no detected healthy-tissue peptides |
| XAGE2† | 12.5× | Type I and II alveolar cells (up to 49.9 nTPM) and whole lung (5.3 nTPM) | Type I cell signal across 39 donors in eight studies |
| MAGEA3 | 13.3× | Colonic cells (53.1 nTPM). The ratio refers to MAGEA3 alone | The neurologic trial did not establish which peptide caused injury [6, 50] |
| LY6K | 14.8× | Conjunctiva, cornea, esophagus (12.0 nTPM) and tongue (106 nTPM) | Nine donors contributed conjunctival evidence |
| HORMAD1 | 33.9× | Corneal basal cells, tongue, skin and monocytes | Seven donors across three studies contributed ocular evidence |
| BIRC5 | 54.2× | Colon crypts (199 nTPM), marrow progenitors and cornea | Mass spectrometry detected 12 peptides in healthy tissue |
| AFP† | 98.3× | Kidney proximal tubules (393 nTPM), cornea and adult liver | Renal expression exceeds the 4 nTPM limit |

Bulk mass spectrometry and single-cell RNA measurements address different questions. We found no healthy-tissue peptides from IGF2BP1, CLDN6, ROPN1, DDX43, XAGE2, LY6K, HORMAD1 or MAGEA3 in the surveyed mass spectrometry data [46]. The RNA criteria flagged all eight. Rare cell populations may contribute too little material for detection in whole organs.

### 2.3 How much tumor expression reflects tissue lineage?

We compared protein sets in the same 10,796 tumor specimens. We counted each specimen once if at least one member of a set reached the 90th percentile (p90) of RNA abundance in that specimen. The tenfold rule measures enrichment over healthy tissue. The percentile measures abundance relative to other transcripts in a tumor.

Every specimen expressed at least one of the 2,233 nominated groups at p90 (Table 3). Excluding groups classified as Unsafe left 473 groups and 4,391 specimens. The 253 nominated groups that qualified as CTAs reached p90 in 4,171 specimens. The full catalog reached p90 in 4,467 (41.4%).

**Table 3 | RNA coverage under alternative definitions.** All rows use the same 10,796 specimens. The first three rows apply successive restrictions to the nominated groups. The final three rows count specimens with at least one CTA expressed outside its mapped lineage, including a sensitivity row treating TBXT in chordoma as a lineage match. Group membership stays fixed.

| Protein set | Groups | At p90 | At p95 |
| --- | --- | --- | --- |
| All nominated groups | 2,233 | 10,796 (100.0%) | 10,796 (100.0%) |
| After removing Unsafe groups | 473 | 4,391 (40.7%) | 3,236 (30.0%) |
| Nominated groups meeting all criteria | 253 | 4,171 (38.6%) | 3,075 (28.5%) |
| Full CTA catalog | 335 | 4,467 (41.4%) | 3,311 (30.7%) |
| Requiring qualifying testis expression | 228 | 4,043 (37.4%) | 2,963 (27.4%) |
| Requiring two tumor observations | 257 | 4,462 (41.3%) | 3,309 (30.7%) |
| Requiring two identified patients | 225 | 4,462 (41.3%) | 3,309 (30.7%) |
| Nominated CTAs, ectopic expression | 253 | 4,026 (37.3%) | 2,941 (27.2%) |
| Full catalog, ectopic expression | 335 | 4,077 (37.8%) | 2,978 (27.6%) |
| Full catalog, ectopic (TBXT lineage in chordoma) | 335 | 4,062 (37.6%) | 2,961 (27.4%) |

Among the 4,467 specimens, 4,016 expressed only ectopic CTAs at p90, 390 only lineage-matched CTAs and 61 both types (Figure 3). Counting only expression outside the mapped lineage reduced the fraction from 41.4% to 37.8%.

The 82 CTAs outside the nomination set reached p90 in 537 specimens. Of these, 241 also expressed a nominated CTA at p90. The remaining 296 comprised 245 with lineage retention alone and 51 with ectopic expression alone. At p95, the corresponding counts were 199 and 37.

![Expression inside and outside the mapped tissue lineage](figures/fig-definition-gains.png)

**Figure 3 | Expression inside and outside the mapped tissue lineage.** Bars partition specimens expressing a CTA at p90. A specimen with both patterns contributes only to the middle segment. Counts at right give all positive specimens and those with lineage matches alone. We show the eight cohorts with the largest increases over the nominated CTAs, breaking ties by cancer code (Tables S5 and S6).

Prostate adenocarcinoma accounted for 240 of the 296 additional specimens. Four genes expressed in healthy prostate accounted for the entire increase from 29 to 269 of 496 tumors. Across the prostate cohort, *RLN1*, *TGM4*, *SEMG2* and *PATE1* reached p90 in 157, 117, 12 and 2 specimens, respectively. In the other 10,300 tumors the counts were 1, 4, 3 and 0. Gene counts overlap. *SEMG2* reached p90 outside prostate cancer without meeting the tenfold enrichment threshold there. Similar sequences complicate assignment of reads to *RLN1*.

Outside prostate cancer, 41 of the 82 groups reached p90 in at least one tumor. Together they accounted for 279 specimens, including 56 without a nominated CTA at p90. Excluding candidates with qualifying expression in healthy prostate from the 82 left 49 such specimens. These can include lineage matches in other organs.

Chordoma accounted for another 16 of the 296 additional specimens, raising coverage from 4 to 20 of 20 tumors. All 16 additional chordomas expressed *TBXT* at p90. The default map labels this pairing ectopic because embryonic expression maps only to germ cell tumors. Yet *TBXT* encodes brachyury, a regulator of notochord development and a diagnostic lineage marker of chordoma [52]. In a sensitivity analysis treating *TBXT* in chordoma as a lineage match, CTA membership (335) and total specimen gains (296 at p90, 236 at p95) did not change, while additional specimens with outside-lineage expression fell from 51 to 36 at p90 (one of the 16 gained chordomas also expressed *BTN1A1*) and from 37 to 20 at p95. Across all specimens, outside-lineage coverage shifted from 4,077 (37.8%) to 4,062 (37.6%) at p90 and from 2,978 (27.6%) to 2,961 (27.4%) at p95 (Table 3, Table S5).

Requiring testis evidence retained 228 of 335 groups and removed 424 covered specimens at p90. By contrast, restricting the catalog to the 225 groups supported in at least two identified patients removed 5 specimens. Repeated observations therefore made a large difference to the size of the list and a small difference to its combined coverage.

The counts above give each specimen equal weight. For a population perspective, we also weighted cancer types by their US burden. Weighting by annual deaths gave an estimated RNA coverage of 37.0%. Weighting by incidence gave 41.2%. At the 95th percentile (p95), these estimates fell to 27.6% and 31.1% (Figure S3). These estimates precede HLA filtering. They do not measure treatment eligibility or deaths prevented.

PRAME had the highest mortality-weighted coverage at p90 (12.9%). PRAME also led by incidence (15.7%). At p95, XAGE1A/B led by mortality (10.2%). Excluding all MAGE-A, MAGE-B and MAGE-C genes left p90 coverage of 33.5% by mortality and 38.0% by incidence.

We also compared RNA coverage with checkpoint inhibitor response across cancer types (Supplementary Analysis 1). These cohort comparisons cannot establish which individual patients might benefit from either treatment.

### 2.4 Protein location and peptide similarity narrow the candidate list

Of 375 human cancer antigens, 315 (84.0%) were intracellular or on internal membranes. Another 36 (9.6%) were secreted or associated with the extracellular matrix. Only 24 (6.4%) exposed a domain on the cell surface (Figure 4a). All 24 reference targets for antibodies, CAR T cells or radioligands exceeded at least one healthy-tissue limit under the TCR criteria.

Among the 24 surface candidates, 19 had a continuous extracellular domain of at least 50 amino acids and 5 had shorter segments of 15–49 amino acids (Figure 4b). Table 4 lists the 17 with repeated tumor observations, including the lactation-associated protein BTN1A1 [33]. Supplementary Table S1 gives coordinates for all surface candidates.

![Predicted protein location](figures/fig11-cancer-antigen-localization.png)

**Figure 4a | Predicted protein location.** Bars separate CTAs from other cancer antigens. Percentages refer to all human cancer antigens.

![Surface candidates](figures/fig12-surface-ectodomain-map.png)

**Figure 4b | Surface candidates.** Circle size reflects the number of identified patients. Diamonds mark reference targets at a fixed height independent of their expression.

**Table 4 | Surface candidates with at least two tumor observations.** ECD gives the longest continuous extracellular domain in amino acids, followed by the total exposed length. Peak is tumor TPM. Samples count all qualifying specimens. Observations count each identified patient once plus each anonymous sample. The patient count excludes anonymous samples. The final column counts nine-residue peptides remaining after the catalog sequence filter (CRIPTO3 clears the <95% exact overlap limit at 71.1% with TDGF1, leaving 52 exact unique 9-mers, but 0 survive the ≤2-mismatch filter).

| Protein | Class | Architecture | ECD | Peak | Samples | Obs. | Patients | 9-mers |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ADAM2 | CTA-M | Single-pass Type I membrane | 512 (512) | 100.4 | 55 | 54 | 54 | 683 |
| FMR1NB | CTA-M | Multi-pass transmembrane (2 TM) | 94 (94) | 363.4 | 51 | 51 | 49 | 240 |
| ADAM18 | CTA-M | Single-pass Type I membrane | 503 (503) | 150.0 | 40 | 40 | 40 | 691 |
| CT83 | CTA-M | Single-pass Type II membrane | 92 (92) | 193.2 | 22 | 22 | 22 | 102 |
| ERVV-2 | CTA-P | Multi-pass transmembrane (2 TM) | 300 (358) | 221.2 | 19 | 19 | 13 | 511 |
| IZUMO1R | CTA-F | GPI-anchored ectodomain | 209 (209) | 87.0 | 18 | 18 | 0 | 208 |
| CIROP | CTA-P | Single-pass Type I membrane | 715 (715) | 74.4 | 17 | 17 | 0 | 708 |
| CRIPTO3 | CTA-P | Glycosylated surface coreceptor | 188 (188) | 71.2 | 12 | 12 | 11 | 0 |
| ZP4 | CTA-F | Single-pass Type I membrane | 444 (444) | 74.4 | 11 | 11 | 11 | 518 |
| BTN1A1 | CTA-P | Single-pass Type I membrane | 216 (216) | 427.5 | 6 | 6 | 6 | 444 |
| SPACA1 | CTA-M | Single-pass Type I membrane | 192 (192) | 23.6 | 5 | 5 | 4 | 280 |
| ERVV-1 | CTA-P | Single-pass Type I membrane | 300 (300) | 236.4 | 4 | 4 | 4 | 457 |
| LYPD4 | CTA-MF | GPI-anchored ectodomain | 199 (199) | 73.7 | 4 | 4 | 4 | 234 |
| ZAN | CTA-M | Single-pass Type I membrane | 2740 (2740) | 10.5 | 2 | 2 | 2 | 2,529 |
| KCNU1 | CTA-M | Multi-pass transmembrane (7 TM) | 24 (65) | 43.4 | 10 | 10 | 10 | 1,077 |
| TMEM89 | CTA-M | Single-pass Type I membrane | 39 (39) | 125.8 | 3 | 3 | 0 | 141 |
| SLC36A3 | CTA-M | Multi-pass transmembrane (11 TM) | 32 (112) | 79.4 | 3 | 3 | 3 | 351 |

Distinct proteins can give rise to the same nine-residue peptide (9-mer). Of 335 human CTAs, 202 shared at least one 9-mer with a protein classified as Unsafe. For 51, the overlap exceeded 20%. Removing sequences that matched a reference peptide with at most two substitutions left a median of 220 peptides per CTA (Figure 4c).

Adding noncanonical translation products from nuORFdb [47] reduced the counts for 46 CTAs. For PRAME, the count fell from 457 to 454. We used this expanded reference for HLA predictions.

Across six HLA class I alleles, 320/335 CTAs had at least one predicted binder at ≤500 nM, including 243/257 in Tier 1. For HLA-A\*02:01 alone the count was 305. Using a separate presentation rank cutoff of 2% gave 321 CTAs, including 244 in Tier 1 (median 39 peptides per CTA). These predictions require experimental confirmation.

![Peptides remaining after sequence filtering](figures/fig20-peptide-subtraction-landscape.png)

**Figure 4c | Peptides remaining after sequence filtering.** The horizontal axis shows the fraction of 9-mers shared with proteins classified as Unsafe. The vertical axis shows the count remaining after removing matches within two substitutions, before adding noncanonical sequences. We added one to each count to display zeros.

### 2.5 Clinical outcomes and evidence from malignant cell lines

We compared the classification retrospectively with 17 clinical examples (Figure 5, Table 5). The toxicity analysis included 15 regimens. We excluded IMA202 [64] because it produced no objective responses and the CT83 trial because the benchmark had no clinical readout [30].

OncoRef retained 5 of 5 active CTA examples with tolerable toxicity. Of these, 2 informed the criteria. The other 3 targeted NY-ESO-1, MAGEA4 or MAGEA10. This retrospective comparison cannot establish clinical safety.

![Healthy-tissue expression by regimen](figures/fig9-clinical-tcr-proxy-ratios.png)

**Figure 5a | Healthy-tissue expression by regimen.** Each bar shows the highest signal relative to its tissue limit for the target or a potential cross-reactive protein. The vertical line marks the limit.

![Clinical activity and reported toxicity](figures/fig10-clinical-tcr-concordance.png)

**Figure 5b | Clinical activity and reported toxicity.** The objective response rate (ORR) for IMA203 includes unconfirmed responses, and afami-cel plots pooled SPEARHEAD-1 Cohort 1 (19/52, 36.5% [1]) rather than the FDA synovial sarcoma analysis (43.2%, n = 44 [60]). Regimens without a supported RECIST ORR, including TBI-1301 [31] and the pending CT83 trial [30], appear above the scale. The right panel groups regimens by the classification of their targets.

**Table 5 | Clinical benchmarks by regimen.** Arrows indicate known or proposed cross-reactivity. † PRAME and CTAG2 informed calibration. * We examined titin (TTN) after the cardiac events; MAGEA3 alone exceeded its limit by a factor of 13.3. ‡ Relapse-free survival (RFS) after transplant. § Ishihara et al. [31] reported >30% tumor regression in 3 of 7 patients with measurable lesions among 9 treated, without establishing a RECIST ORR. The afami-cel row reports pooled SPEARHEAD-1 Cohort 1 (19/52, 36.5% [1]); the FDA accelerated approval evaluated 44 synovial sarcoma patients separately (43.2% ORR [60]). CRS denotes cytokine release syndrome.

| Target | Regimen (HLA) | Activity | Reported toxicity | Class (ratio) |
| --- | --- | --- | --- | --- |
| NY-ESO-1 | 1G4-a95:LY [2] (HLA-A\*02:01, A\*02:05, A\*02:06) | n=38, 57.9% ORR, synovial sarcoma and melanoma | CRS and cytopenias. No attributed solid-organ destruction | CTA (0.062×) |
| CTAG2† | lete-cel [5] (HLA-A\*02:01, A\*02:05, A\*02:06) | n=20, 30.0% ORR, MRCLS | CRS and cytopenias. No attributed lung or bladder injury | CTA (0.78×) |
| MAGEA4 | afami-cel / c1032 [1] (HLA-A\*02:01, A\*02:02, A\*02:03, A\*02:06) | n=52, 36.5% ORR, pooled SPEARHEAD-1 | CRS and cytopenias. No MAGEA4-directed organ injury | CTA (0.013×) |
| PRAME† | IMA203 [4] (HLA-A\*02:01) | n=40, 52.5% ORR including unconfirmed, 11/38 confirmed (28.9%) | Mostly grade 1–2 CRS, one reversible grade 4 transaminitis | CTA (0.75×) |
| MAGEA10 | ADP-A2M10 / c796 SPEAR T-cells [61] (HLA-A\*02:01, A\*02:06) | n=11, 9.1% ORR | CRS (27%). No MAGEA10-directed solid-organ toxicity | CTA (0.30×) |
| NY-ESO-1 | TBI-1301 [31] (HLA-A\*02:01, A\*02:06) | n=9 (7 measurable), 3 >30% regression§ | 1 steroid-responsive grade 3 lung infiltrate (capillary leak vs. peptide) | CTA (0.062×) |
| CEACAM5 | NCI murine anti-CEA(691-699) TCR-T [8] (HLA-A\*02:01) | n=3, 33.3% ORR | Severe colitis in 3/3 patients (grade 2–3 diarrhea) | Unsafe (563×) |
| MLANA | NCI DMF5 anti-MART-1 TCR-T [9] (HLA-A\*02:01) | n=20, 30.0% ORR | Severe skin rash, ocular uveitis, and grade 3 hearing loss | Unsafe (451×) |
| PMEL | gp100 TCR-T [9] (HLA-A\*02:01) | n=16, 18.8% ORR | Skin rash (15/16), uveitis (4/16), and grade 3 hearing loss | Unsafe (889×) |
| TYR | TIL1383I CD8-independent anti-tyrosinase TCR-T [62] (HLA-A\*02:01) | n=3, 33.3% ORR | On-target melanocyte destruction (vitiligo). No serious events | Unsafe (75.3×) |
| MAGEA3 → MAGEA12, EPS8L2 | NCI murine anti-MAGE-A3(112-120) TCR-T [6, 50] (HLA-A\*02:01) | n=9, 55.6% ORR | 2/9 fatal CNS events, causal peptide unresolved [50] | Unsafe (13.3×) |
| MAGEA3 → TTN* | Affinity-enhanced anti-MAGE-A3 a3a TCR-T [7] (HLA-A\*01:01) | n=2, ORR unavailable | 2/2 fatal cardiogenic shock days 4–5 (cardiac TTN) | Unsafe (13,473×) |
| MAGEA3 | NCI 6F9 patient-Treg-derived CD4+ TCR-T [29] (HLA-DPB1\*04:01) | n=17, 23.5% ORR | Transient CRS. No neuro- or cardiotoxicity (MHC-II CD4+) | Unsafe (13.3×) |
| AFP | ADP-A2AFP SPEAR TCR-T [63] (HLA-A\*02:01) | n=21, 9.5% ORR | Manageable CRS. No primary autoimmune hepatitis | Unsafe (98.3×) |
| WT1 | TTCR-C4 EBV-specific CD8+ TCR-T [28] (HLA-A\*02:01) | n=12, 100% RFS‡ | No WT1-attributed toxicity (prophylactic post-HCT AML) | Unsafe (9.91×) |
| MAGEA1 | IMA202 [64] (HLA-A\*02:01) | n=16, 0% ORR | Cytopenias and CRS. No objective responses | CTA (0×) |
| CT83 | NCI / Rutgers anti-KK-LC-1 TCR-T [30] (HLA-A\*01:01) | Phase 1 pending | Phase 1 clinical readout pending | CTA (0.33×) |

In the MAGEA4 SPEARHEAD-1 trial, afami-cel produced 19/52 objective responses (36.5%) in pooled Cohort 1 across synovial sarcoma (17/44) and myxoid/round cell liposarcoma (MRCLS, 2/8) [1]; the subsequent FDA accelerated approval evaluated 44 synovial sarcoma patients separately and reported a 43.2% ORR [60]. In the PRAME trial, IMA203 produced 21/40 responses including unconfirmed responses (52.5%) and 11/38 confirmed responses (28.9%) [4]. Lete-cel targets a peptide shared by NY-ESO-1 and the LAGE-1a isoform of CTAG2. Two cohorts with MRCLS had 2/10 and 4/10 responses [5]. The combined 6/20 (30.0%) cannot be attributed to CTAG2 alone.

In the NY-ESO-1 trial of 1G4, responses occurred in 11/18 patients with synovial sarcoma and 11/20 with melanoma (22/38 combined, 57.9%) [2]. A separate c259 study reported 6/12 confirmed responses in synovial sarcoma [3]. In the TBI-1301 trial, Ishihara et al. treated 9 patients, 7 with measurable lesions, and observed >30% tumor regression in 3 without establishing a RECIST ORR [31]; TBI-1301 is therefore plotted outside the ORR axis in Figure 5b and omitted from ORR-derived response strata.

The criteria flagged CEACAM5, MLANA, PMEL and TYR and both fatal MAGEA3-directed trials. One patient receiving TBI-1301 developed a steroid-responsive grade 3 lung infiltrate [31]. If the event was target-related, the criteria flagged six of seven regimens associated with tissue injury. If it resulted from capillary leak, the criteria flagged all six.

Three other regimens flagged by the criteria caused no reported severe organ failure in the settings studied. These were prophylactic WT1 therapy after transplantation [28], low-avidity AFP therapy [63] and a class II-restricted MAGEA3 receptor [29]. For WT1 the study measured relapse-free survival, so its outcome cannot be compared directly with ORR.

We used 1,037 malignant cell lines [22] to check whether tumor cells could express the candidates in culture. At least one line reached 10 × H₀ for 122/257 Tier 1 CTAs (47.5%) and 6/78 Tier 2 CTAs (7.7%). The proportion was 6.2 times as high in Tier 1 (Figure 5c).

![Expression in malignant cell lines](figures/fig19-malignant-cell-line-purity.png)

**Figure 5c | Expression in malignant cell lines.** The left panel shows the fraction of CTAs that reached 10 × H₀ in at least one of 1,037 lines. The right panel identifies the highest-expressing line for each selected antigen.

### 2.6 Which mouse models express a candidate antigen?

We used mouse reference tissues, including testis, accessory reproductive tracts and preimplantation and gastrulating embryos, to classify mouse proteins before examining their human orthologs. Of 194 mouse CTAs, 181 met both tenfold thresholds directly in TPM data and 13 qualified through single-cell UMI-CPM evidence (12 in adult mouse testis scRNA-seq [58] and 1, *Gsc*, in mouse gastrulation scRNA-seq [59]; Methods, Table S7, Table S12). Of 335 human CTAs, 229 had annotated mouse orthologs and 43 had one that also met the mouse criteria, mapping onto 33 mouse CTAs across paralogous families (Figure S2). We tabulated expression in 599 tumors from 32 cohorts; 148 mouse CTAs had repeated tumor observations.

Among 4 MC38 colon tumors, 16 CTAs reached the tenfold threshold in at least one specimen, and 10 (including *Tex13b* and *Luzp4*) reached it in all 4/4. In CT26 colon tumors, 5 CTAs met the threshold. In B16-F10 melanoma, only *Luzp4* qualified, in 3/3 specimens (Figure 6). Its bulk testis enrichment fell just below the tenfold cutoff (9.48× H₀), and it met the reproductive criterion through mouse testis single-cell evidence (GSE109033 [58]). These small series describe the sampled tumors. They do not establish stable expression across passages or laboratories.

![Antigen expression in mouse tumors](figures/fig-mouse-models.png)

**Figure 6 | Antigen expression in mouse tumors.** Rows show CTAs reaching the threshold in at least two specimens of any one of seven selected graft models. Counts give specimens reaching ten times the mouse healthy baseline out of all specimens in each cohort. Shading shows the fraction. A dash means no recorded threshold crossing, which can also reflect incomplete measurement. Table S7 covers all models.

At least one of the 33 mouse CTAs with a qualifying human ortholog reached the expression threshold in 19 of 32 cohorts. For example, *PLAC1* and *Plac1* form a one-to-one ortholog pair. Mouse *Plac1* qualified in 6/6 neuroblastoma grafts and 2/4 MC38 tumors. This observation narrows the choice of models for an expression study. Peptide presentation requires separate evidence.

The mouse antigen P1A (*Trap1a*) illustrates why cell lines alone cannot qualify a CTA [38, 39]. Reproductive expression reached 1,023.5 times baseline. The P815 cell line expressed 811 TPM, but the highest value in the 32 tumor cohorts was only 6.26 times baseline, in CT26. None of these cohorts contained a P815 graft. OncoRef therefore classified P1A as Reproductive Antigen only in this dataset.

### 2.7 Spontaneous cancers in companion dogs

We used canine tissue atlases, oocytes, placenta, embryonic gonad, prenatal brain and normal mammary tissue to evaluate spontaneous cancers in dogs. Applying the definition to canine tissues and 826 tumor specimens from 24 cohorts identified 102 CTAs, all 102 meeting both tenfold thresholds directly in TPM data (Table S8, Table S12). Of these, 59 had repeated tumor observations. We evaluated cultured lines separately.

In the largest osteosarcoma cohort, *IGF2BP1* reached the canine threshold in 90/198 specimens and *HORMAD1* in 49/198. In a mammary tumor cohort, *CSN2* reached it in 28/113 specimens. The canine mammary tissue reference also showed *CSN2* expression. As in prostate cancer, a tumor can retain expression associated with its tissue of origin. Both osteosarcoma candidates exceeded healthy tissue limits in humans (Table 2). This difference could reflect either biology or differences in tissue sampling. Table S8 reports specimen counts for each cancer cohort. The same dog may contribute more than one specimen.

## 3. Discussion

The same protein can retain its usual expression in one cancer and appear outside that lineage in another. *TGM4* illustrates why we classify the tumor and protein together. The prostate observations fit the expression pattern of the healthy gland. The rare signals in other tumors warrant independent confirmation. Bulk RNA alone cannot tell which cells produced the transcript or establish reactivation of a silenced gene.

Of the 82 CTAs outside the comparison set, 40 belonged to the pregnancy or lactation class. The choice of reference tissues and the scope of each source influence which groups qualify (Table 6). A catalog can expand considerably while adding few tumors with expression outside the mapped lineage.

**Table 6 | Sources of evidence for antigen selection.** The comparisons describe the cited studies and resource versions.

| Resource | Scope | Evidence | Main use |
| --- | --- | --- | --- |
| CTDatabase [11] | Curated human genes | RT-PCR and expressed sequence tags | Testis expression and published tumor observations |
| Wang and da Silva [12, 43] | Human gene surveys | GTEx and TCGA bulk RNA | Testis enrichment and tumor activation |
| Bruggeman [13] | Human germ cells | Microdissected germ cells and somatic tissues | Expression during spermatogenesis |
| Loriot et al. (CTexploreR) [44] | Human genes | GTEx, HPA, CCLE and TCGA | Cancer-germline gene survey and exploration in R |
| TANTIGEN 2.0 [45] | Human epitopes | Published antigen and T-cell studies | Experimentally reported epitopes |
| HLA Ligand Atlas and nuORFdb [46, 47] | Human peptides | Mass spectrometry and ribosome profiling | Presented ligands and noncanonical translation products |
| Dannenfelser [49] | Human surface proteins | GTEx and HPA | Surface antigen pairs for combinatorial recognition |
| OncoRef | Human (335), Dog (102), Mouse (194) | Bulk, single-cell, immune and protein measurements | Healthy tissue expression, recurrence in tumors, anatomy and peptide similarity |

The cell line comparison supports prioritizing candidates with repeated tumor observations. A larger share of Tier 1 candidates also reached the threshold in cultured malignant cells. Culture conditions and the mix of cancer types represented in cell lines can influence this comparison. Evidence from additional patients would be particularly useful for single-sample candidates and cohorts without patient identifiers.

The clinical examples illustrate the limits of a gene-level classification. Three regimens showed activity without severe organ failure despite a flag for healthy-tissue expression. Receptor affinity, peptide presentation and the treatment setting all affect the risk of injury. Surface-directed therapies also depend on antigen density and accessibility [27, 49]. Prospective validation would require predefined rules and a new set of trials.

A tumor RNA signal alone cannot establish that the relevant HLA molecule presents a peptide. Mass spectrometry can supply direct evidence of presentation, while single-cell RNA data can reveal expression in rare healthy populations [46, 48]. Neither assay rules out cross-reactivity with a more distant sequence, as the cardiac titin case illustrates [7].

Healthy tissue atlases still sample sensory tissues unevenly. Among human CTAs, the catalog flags 1 developmental concern (AMELX in developing teeth) and 2 inner-ear findings (ADAD1 and CIMIP4); additional developmental and sensory cautions on non-CTA candidates are recorded in the technical report. The organs sampled also differ across species. A missing ortholog or a negative tumor cohort can reflect gaps in annotation or sampling.

The same definition has different uses across species. For an experiment, the relevant evidence is expression in the particular mouse tumor model. For a spontaneous canine cancer, the question is how often the signal recurs across specimens. Neither application substitutes for direct evidence in the species being studied.

## 4. Methods

**Applying the rule across species.** We evaluated eligibility and enrichment within each species. Table S12 lists the data sources, units and evidence criteria for each species. Tables S4, S7 and S8 give the reproductive evidence for each CTA.

**Protein groups.** We used Ensembl release 115 for humans (GRCh38) and mice (GRCm39). For dogs we used release 98 (CanFam3.1) to match the canine tissue and tumor datasets [34, 35]. Within each species we grouped genes by identical canonical amino acid sequence. We retained annotated splice isoforms for sequence comparisons.

**Quality control.** We required replication across healthy donors to limit the influence of isolated sequencing artifacts. We compared bulk RNA, nuclear RNA and protein data to identify transcriptional readthrough, including at PLAC1 and ZAN. We excluded tumor libraries in which more than 2.5% of measured olfactory receptor genes were expressed at 5 TPM or more, a marker of possible genomic DNA contamination.

**Healthy tissues.** We assessed bulk RNA from GTEx, the Human Protein Atlas (HPA), Bgee and BarkBase [15, 16, 34, 35]. Immune panels included DICE, Monaco and HPA blood for humans [19, 20], ImmGen and stimulated CD8+ cells for mice [37, 40], and resting and stimulated blood cells and activated T cells for dogs [41, 53]. We assessed each assay in its original units.

**Tissue limits.** For humans, baseline RNA limits were 4 TPM for Vital tissues (including brain and heart) and 8 TPM for Protected tissues (including pancreas and peripheral nerves). Manageable tissues such as thyroid had a review threshold of 16 TPM and an Unsafe threshold above 128 TPM. The Disposable tier, which includes hair follicles and gallbladder, had a 32 TPM cap. We applied the corresponding numerical limits to nTPM measurements separately.

**Rare cells.** We examined donor-level single-cell data from Tabula Sapiens, CELLxGENE, Tabula Muris and eight canine atlases [18, 36], alongside HPA clusters [17]. For human Vital tissues we required at least ten cells per donor and cell type. At least 1% of cells had to contain two or more unique molecular identifiers in each of two independent study groups, or at least 5% in one group. Protected tissues used twice these percentages. We evaluated adult cornea separately at 0.04 counts per 10,000.

**Retrospective calibration.** We used the PRAME trial [4] to calibrate how negative immunohistochemistry in the corresponding tissue modifies the human RNA limit. The multiplier depends on HPA antibody reliability (2× for Approved, 4× for Supported and 8× for Enhanced). For CTAG2, the lung and bladder assessment informed by lete-cel [5] applies only to LAGE-1a (ENST00000369585). LAGE-1b remains unverified.

**Enrichment.** Within each tissue with at least two donors we used the lower of the 95th percentile and the second-highest biological replicate. We took the maximum across nondisposable tissues (N) and separately across disposable tissues (D), excluding adult thymus and reproductive tissues. The healthy baseline H₀ was the largest of N, D and 1 TPM.

For CA status we required at least one qualifying tumor at or above 10 × H₀ (135 human, 24 canine and 32 murine cohorts). We evaluated 1,037 human [22], 19 canine and 7 murine cell lines separately. For RA status, the primary route required ≥10 × H₀ in native TPM across reproductive organs (including testis, ovary, placenta [26], lactating mammary tissue and male accessory glands such as prostate, seminal vesicle and epididymis) or full-length Smart-seq2 germ-cell and embryonic datasets [23–25, 54, 55] (for Petropoulos E-MTAB-3929 [54] and Tyser E-MTAB-9388 [55], requiring ≥20 cells with ≥5 positive and ≥10% positive in one embryo, or ≥5 cells with ≥50% positive across ≥2 embryos; in mouse preimplantation GSE66582, ≥2 of 7 developmental stages). Two documented exceptions handle assay dilution and droplet UMI atlases (Table S12). First, the human protamine-dilution route qualifies testis candidates with nondisposable somatic baseline N ≤ 0.10 TPM, bulk testis ≥5.0 TPM and ≥50 × N across ≥2 GTEx donors at ≥3.0 TPM, and HPA reproductive scRNA ≥1.0 nTPM with 0.0 somatic scRNA nTPM (assigned to the testis compartment; 3 human CTAs). Second, the single-cell UMI-CPM route qualifies clusters with pseudobulk ≥10 × H₀ UMI-CPM and ≥10% positive cells: in humans, ≥20 cells with ≥1 embryo or developmental age group of ≥10 cells meeting both cutoffs in GSE157329 [56] or GSE184749 [57] (embryo compartment; 2 CTAs); in mice, ≥20 cells across ≥2 of 3 replicates (≥10 cells each) in germ or Sertoli/Leydig stages of adult testis GSE109033 [58] (testis compartment; 12 CTAs, including *Luzp4*), or ≥2 embryo samples in non-hematopoietic, non-endothelial lineages of gastrulation E-MTAB-6967 [59] (embryo compartment; 1 CTA, *Gsc*). All 102 canine CTAs qualified by direct TPM enrichment. The anatomy filter then required a tenfold tumor margin over protected organs present in the modeled patient.

**Nominations.** We used sources with a recorded antigen nomination for at least one member gene. We counted identical proteins once across sources. A paper reporting expression, assay limitations or contrary evidence alone does not constitute a nomination. Table S11 lists sources and overlapping group counts. This comparison cannot establish priority.

**Lineage assignment.** We matched cancer types to each group’s qualifying reproductive compartments and annotated tissues of origin. Subtypes inherit the parent cancer mapping. For example, prostate (classified as a male accessory reproductive gland) maps to prostate adenocarcinoma, and testis, placenta and embryo map to testicular germ cell tumors. We call a match lineage retention and any other pairing ectopic. These are operational labels: a tissue-map match does not establish cellular origin, and the default map cannot resolve every developmental origin. We therefore ran a sensitivity analysis marking only *TBXT* in chordoma as a lineage match [52] without altering CTA membership.

For catalog summaries we classified each group across qualifying tumors. For RNA abundance we applied the same map separately to every group reaching the percentile cutoff in each specimen. A specimen could show both patterns through different groups. We checked overlapping diagnoses for consistent lineage assignments.

**Clinical comparisons.** For each target and recorded cross-reactive protein, we compared the largest healthy-tissue ratio with reported clinical outcomes [1–9, 28–31, 60–64]. Each benchmark preserves its source endpoint (objective response rate, tumor regression without RECIST ORR, prophylactic relapse-free survival, lethal in vivo cytolysis or pending readout); regimens without a supported RECIST ORR (including TBI-1301 [31]) are omitted from the ORR axis and ORR-derived response strata. For afami-cel, we plot pooled SPEARHEAD-1 Cohort 1 (19/52, 36.5% [1]) and report the FDA synovial sarcoma review (43.2%, n = 44 [60]) separately. We distinguished the two calibration examples and the retrospective titin comparison, and evaluated the uncertain TBI-1301 lung event under both possible attributions.

**Paired coverage.** We held the tumor matrices and sample-specific cutoffs fixed. The 89 cohorts included tumors from The Cancer Genome Atlas [21] and overlapping diagnostic groups. We identified specimens by source collection and sample identifier and counted each once in pooled totals. We kept the sample set used for the population analysis, which predates the restoration of the UNC NUT carcinoma cohort. We calculated p90 and p95 across measured expression features after grouping identical coding transcripts. For each candidate we summed measured loci encoding the same canonical protein and compared this sum with the sample cutoff. We did not impute missing measurements. A group without a measurement could not contribute a hit.

Between 322 and 335 CTAs were measured per specimen. For nominated groups this range was 2,211–2,232 of 2,233. A specimen contributed to the increase if a CTA outside the nomination set reached the cutoff and none of the nominated CTAs did. We separately restricted the full catalog by qualifying testis expression, repeated tumor observations or two identified patients. The coverage data contributed to candidate selection, so these are descriptive estimates within the study.

**Population weighting.** For the US estimates we used the original landscape analysis with 93 reporting groups, including pooled and subtype groups. We mapped 89 cohorts to 26 US cancer categories and weighted each category once by annual deaths or new cases.

**Animal cohorts.** We recomputed the healthy baseline and eligibility within each species. We counted each tumor specimen at or above its protein-specific threshold once per cohort. Table S9 gives accessions, host strains, model types and denominators. We checked each protein against the catalog totals for samples, cohorts and peak expression. Cell lines never contributed to the tumor counts.

**Surface domains and peptides.** We used UniProt topology and signal peptide annotations [42] to determine exposed domains. We excluded candidates sharing at least 95% of their 9-mers with proteins classified as Unsafe. For retained candidates we removed 9-mers that differed by zero, one or two residues from any peptide in the reference isoforms.

Before predicting HLA binding, we also filtered against noncanonical open reading frames from nuORFdb [47]. We scored the remaining canonical peptides with MHCflurry 2 for HLA-A\*02:01, A\*01:01, A\*03:01, A\*24:02, B\*07:02 and B\*08:01. We evaluated predicted binding affinity (≤500 nM) and presentation rank (top 2%) separately.

## 5. Data and Code Availability

The [OncoRef repository](https://github.com/pirl-unc/oncoref/tree/v1.67.36) provides the catalog, analysis scripts and Python package (v1.67.36, policy oncoref.target-selection.2026-12-08.2). The [technical report](https://github.com/pirl-unc/oncoref/blob/v1.67.36/docs/antigen-technical-report.md) includes source accessions, threshold analyses and individual gene assessments. [Table S1](https://github.com/pirl-unc/oncoref/blob/v1.67.36/docs/preprint/tables/candidate-surface-topology.csv) gives surface topology. [Table S2](https://github.com/pirl-unc/oncoref/blob/v1.67.36/docs/preprint/tables/checkpoint-sources.csv) lists the Figure S1 inputs and [Table S3](https://github.com/pirl-unc/oncoref/blob/v1.67.36/docs/preprint/tables/checkpoint-estimates.csv) reports the correlations. Tables S4–S9 give the human candidates, paired coverage, candidate contributions, mouse and dog tumor counts and cohort metadata (Table S10 appears in Supplementary Analysis 2). [Table S11](https://github.com/pirl-unc/oncoref/blob/v1.67.36/docs/preprint/tables/nomination-sources.csv) lists the nomination sources. [Table S12](https://github.com/pirl-unc/oncoref/blob/v1.67.36/docs/preprint/tables/species-inputs.csv) gives the species-specific inputs. The [tables directory](https://github.com/pirl-unc/oncoref/tree/v1.67.36/docs/preprint/tables) contains the downloadable files.

**Author Contributions.** A.R. designed the study, curated the datasets and clinical benchmarks, developed OncoRef, performed the analyses and wrote the manuscript.

**Competing Interests.** The author declares no competing financial interests beyond academic immunotherapy target-discovery software development at UNC Chapel Hill.

**Funding.** This work was supported by the Lineberger Comprehensive Cancer Center and the Department of Genetics at the University of North Carolina at Chapel Hill.

**Acknowledgments.** We thank study participants and the contributors to GTEx, the Human Protein Atlas, Tabula Sapiens, CELLxGENE, TCGA, DepMap, CCLE, BarkBase, Bgee, ImmGen, Tabula Muris, UniProt, the HLA Ligand Atlas and nuORFdb.

## References

1. D'Angelo SP, Araujo DM, Abdul Razak AR, et al. Afamitresgene autoleucel for advanced synovial sarcoma and myxoid round cell liposarcoma (SPEARHEAD-1): an international, open-label, phase 2 trial. *Lancet* 403, 1460–1471 (2024).
2. Robbins PF, Kassim SH, Tran TLN, et al. A pilot trial using lymphocytes genetically engineered with an NY-ESO-1-reactive T-cell receptor: long-term follow-up and correlates with response. *Clin. Cancer Res.* 21, 1019–1027 (2015).
3. D'Angelo SP, Melchiori L, Merchant MS, et al. Antitumor activity associated with prolonged persistence of adoptively transferred NY-ESO-1 c259T cells in synovial sarcoma. *Cancer Discov.* 8, 944–957 (2018).
4. Wermke M, Araujo DM, Chatterjee M, et al. Autologous T cell therapy for PRAME+ advanced solid tumors in HLA-A\*02+ patients: a phase 1 trial. *Nat. Med.* 31, 2365–2374 (2025).
5. D'Angelo SP, Druta M, Van Tine BA, et al. Letetresgene autoleucel in advanced/metastatic myxoid/round cell liposarcoma. *J. Clin. Oncol.* 43, 1777–1788 (2025).
6. Morgan RA, Chinnasamy N, Abate-Daga D, et al. Cancer regression and neurological toxicity following anti-MAGE-A3 TCR gene therapy. *J. Immunother.* 36, 133–151 (2013).
7. Linette GP, Stadtmauer EA, Maus MV, et al. Cardiovascular toxicity and titin cross-reactivity of affinity-enhanced T cells in myeloma and melanoma. *Blood* 122, 863–871 (2013).
8. Parkhurst MR, Yang JC, Langan RC, et al. T cells targeting carcinoembryonic antigen can mediate regression of metastatic colorectal cancer but induce severe transient colitis. *Mol. Ther.* 19, 620–626 (2011).
9. Johnson LA, Morgan RA, Dudley ME, et al. Gene therapy with human and mouse T-cell receptors mediates cancer regression and targets normal tissues expressing cognate antigen. *Blood* 114, 535–546 (2009).
10. van der Bruggen P, Traversari C, Chomez P, et al. A gene encoding an antigen recognized by cytolytic T lymphocytes on a human melanoma. *Science* 254, 1643–1647 (1991).
11. Almeida LG, Sakabe NJ, deOliveira AR, et al. CTdatabase: a knowledge-base of high-throughput and curated data on cancer-testis antigens. *Nucleic Acids Res.* 37, D816–D819 (2009).
12. Wang C, Gu Y, Zhang K, et al. Systematic identification of genes with a cancer-testis expression pattern in 19 cancer types. *Nat. Commun.* 7, 10499 (2016).
13. Bruggeman JW, Koster J, Lodder P, Repping S, Hamer G. Massive expression of germ cell-specific genes is a hallmark of cancer and a potential target for novel treatment development. *Oncogene* 37, 5694–5700 (2018).
14. Carter JA, Matta B, Battaglia J, et al. Identification of pan-cancer/testis genes and validation of therapeutic targeting in triple-negative breast cancer: Lin28a-based and Siglece-based vaccination induces antitumor immunity and inhibits metastasis. *J. Immunother. Cancer* 11, e007935 (2023).
15. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* 369, 1318–1330 (2020).
16. Uhlén M, Fagerberg L, Hallström BM, et al. Tissue-based map of the human proteome. *Science* 347, 1260419 (2015).
17. Karlsson M, Zhang C, Méar L, et al. A single-cell type transcriptomics map of human tissues. *Sci. Adv.* 7, eabh2169 (2021).
18. Tabula Sapiens Consortium. The Tabula Sapiens: a multiple-organ, single-cell transcriptomic atlas of humans. *Science* 376, eabl4896 (2022).
19. Schmiedel BJ, Singh D, Madrigal A, et al. Impact of genetic polymorphisms on human immune cell gene expression. *Cell* 175, 1701–1715 (2018).
20. Monaco G, Lee B, Xu W, et al. RNA-seq signatures normalized by mRNA abundance allow absolute deconvolution of human immune cell types. *Cell Rep.* 26, 1627–1640 (2019).
21. Cancer Genome Atlas Research Network. The Cancer Genome Atlas Pan-Cancer analysis project. *Nat. Genet.* 45, 1113–1120 (2013).
22. Ghandi M, Huang FW, Jané-Valbuena J, et al. Next-generation characterization of the Cancer Cell Line Encyclopedia. *Nature* 569, 503–508 (2019).
23. Yan L, Yang M, Guo H, et al. Single-cell RNA-seq profiling of human preimplantation embryos and embryonic stem cells. *Nat. Struct. Mol. Biol.* 20, 1131–1139 (2013).
24. Xue Z, Huang K, Cai C, et al. Genetic programs in human and mouse early embryos revealed by single-cell RNA sequencing. *Nature* 500, 593–597 (2013).
25. Wang M, Liu X, Chang G, et al. Single-cell RNA sequencing analysis reveals sequential cell fate transition during human spermatogenesis. *Cell Stem Cell* 23, 599–614 (2018).
26. Gonzalez TL, Wertheimer S, Flowers AE, et al. High-throughput mRNA-seq atlas of human placenta shows vast transcriptome remodeling from first to third trimester. *Biol. Reprod.* 110, 936–949 (2024).
27. Mackensen A, Haanen JBAG, Koenecke C, et al. CLDN6-specific CAR-T cells plus amplifying RNA vaccine in relapsed or refractory solid tumors: the phase 1 BNT211-01 trial. *Nat. Med.* 29, 2844–2853 (2023).
28. Chapuis AG, Egan DN, Bar M, et al. T cell receptor gene therapy targeting WT1 prevents acute myeloid leukemia relapse post-transplant. *Nat. Med.* 25, 1064–1072 (2019).
29. Lu YC, Parker LL, Lu T, et al. Treatment of patients with metastatic cancer using a major histocompatibility complex class II-restricted T-cell receptor targeting the cancer germline antigen MAGE-A3. *J. Clin. Oncol.* 35, 3322–3329 (2017).
30. Marcinkowski B, Stevanović S, Helman SR, et al. Cancer targeting by TCR gene-engineered T cells directed against Kita-Kyushu lung cancer antigen-1. *J. Immunother. Cancer* 7, 229 (2019).
31. Ishihara M, Kitano S, Kageyama S, et al. NY-ESO-1-specific redirected T cells with endogenous TCR knockdown mediate tumor response and cytokine release syndrome. *J. Immunother. Cancer* 10, e003811 (2022).
32. Yarchoan M, Hopkins A, Jaffee EM. Tumor mutational burden and response rate to PD-1 inhibition. *N. Engl. J. Med.* 377, 2500–2501 (2017).
33. Kim YS, Lee SH, Park AH, et al. BTN1A1 is a novel immune checkpoint mutually exclusive to PD-L1. *J. Immunother. Cancer* 12, e008303 (2024).
34. Bastian FB, Roux J, Niknejad A, et al. The Bgee suite: integrated curated expression atlas and comparative transcriptomics in animals. *Nucleic Acids Res.* 49, D831–D847 (2021).
35. Megquier K, Genereux DP, Hekman J, et al. BarkBase: epigenomic annotation of canine genomes. *Genes* 10, 433 (2019).
36. Tabula Muris Consortium. Single-cell transcriptomics of 20 mouse organs creates a Tabula Muris. *Nature* 562, 367–372 (2018).
37. Yoshida H, Lareau CA, Ramirez RN, et al. The cis-regulatory atlas of the mouse immune system. *Cell* 176, 897–912 (2019).
38. Van den Eynde B, Lethé B, Van Pel A, De Plaen E, Boon T. The gene coding for a major tumor rejection antigen of tumor P815 is identical to the normal gene of syngeneic DBA/2 mice. *J. Exp. Med.* 173, 1373–1384 (1991).
39. Sarma S, Guo Y, Guilloux Y, Lee C, Bai XF, Liu Y. Cytotoxic T lymphocytes to an unmutated tumor rejection antigen P1A: normal development but restrained effector function in vivo. *J. Exp. Med.* 189, 811–820 (1999).
40. Marchingo JM, Spinelli L, Pathak S, Cantrell DA. PIM kinase control of CD8 T cell protein synthesis and cell trafficking. *eLife* 13, RP98622 (2025).
41. Chow L, Wheat W, Ramirez D, Impastato R, Dow S. Direct comparison of canine and human immune responses using transcriptomic and functional analyses. *Sci. Rep.* 14, 2207 (2024).
42. UniProt Consortium. UniProt: the universal protein knowledgebase in 2025. *Nucleic Acids Res.* 53, D609–D617 (2025).
43. da Silva VL, Fonseca AF, Fonseca M, et al. Genome-wide identification of cancer/testis genes and their association with prognosis in a pan-cancer analysis. *Oncotarget* 8, 92966–92977 (2017).
44. Loriot A, Devis J, Gatto L, De Smet C. A survey of human cancer-germline genes: Linking X chromosome localization, DNA methylation and sex-biased expression in early embryos. *PLOS Genet.* 21, e1011734 (2025).
45. Zhang G, Chitkushev L, Olsen LR, Keskin DB, Brusic V. TANTIGEN 2.0: a knowledge base of tumor T cell antigens and epitopes. *BMC Bioinformatics* 22(Suppl 8), 40 (2021).
46. Marcu A, Bichmann L, Kuchenbecker L, et al. HLA Ligand Atlas: a benign reference of HLA-presented peptides to improve T-cell-based cancer immunotherapy. *J. Immunother. Cancer* 9, e002071 (2021).
47. Ouspenskaia T, Law T, Clauser KR, et al. Unannotated proteins expand the MHC-I-restricted immunopeptidome in cancer. *Nat. Biotechnol.* 40, 209–217 (2022).
48. Parker KR, Migliorini D, Perkey E, et al. Single-cell analyses identify brain mural cells expressing CD19 as potential off-tumor targets for CAR-T immunotherapies. *Cell* 183, 126–142 (2020).
49. Dannenfelser R, Allen GM, VanderSluis B, et al. Discriminatory power of combinatorial antigen recognition in cancer T cell therapies. *Cell Syst.* 11, 215–228 (2020).
50. Martin AD, Wang X, Sandberg ML, et al. Re-examination of MAGE-A3 as a T-cell therapeutic target. *J. Immunother.* 44, 95–105 (2021).
51. Lopez-Bujanda ZA, Obradovic A, Nirschl TR, et al. TGM4: an immunogenic prostate-restricted antigen. *J. Immunother. Cancer* 9, e001649 (2021).
52. Vujovic S, Henderson S, Presneau N, et al. Brachyury, a crucial regulator of notochordal development, is a novel biomarker for chordomas. *J. Pathol.* 209, 157–165 (2006).
53. Cao JW, Lake J, Impastato R, et al. Targeting osteosarcoma with canine B7-H3 CAR T cells and impact of CXCR2 co-expression on functional activity. *Cancer Immunol. Immunother.* 73, 77 (2024).
54. Petropoulos S, Edsgärd D, Reinius B, et al. Single-cell RNA-seq reveals lineage and X chromosome dynamics in human preimplantation embryos. *Cell* 165, 1012–1026 (2016).
55. Tyser RCV, Mahammadov E, Nakanoh S, Vallier L, Scialdone A, Srinivas S. Single-cell transcriptomic characterization of a gastrulating human embryo. *Nature* 600, 285–289 (2021).
56. Xu Y, Zhang T, Zhou Q, et al. A single-cell transcriptome atlas profiles early organogenesis in human embryos. *Nat. Cell Biol.* 25, 604–615 (2023).
57. Alghadeer A, Hanson-Drury S, Patni AP, et al. Single-cell census of human tooth development enables generation of human enamel. *Dev. Cell* 58, 2163–2180 (2023).
58. Hermann BP, Cheng K, Singh A, et al. The mammalian spermatogenesis single-cell transcriptome, from spermatogonial stem cells to spermatids. *Cell Rep.* 25, 1650–1667 (2018).
59. Pijuan-Sala B, Griffiths JA, Guibentif C, et al. A single-cell molecular map of mouse gastrulation and early organogenesis. *Nature* 566, 490–495 (2019).
60. U.S. Food and Drug Administration. FDA grants accelerated approval to afamitresgene autoleucel for unresectable or metastatic synovial sarcoma. 2 August 2024.
61. Blumenschein GR, Devarakonda S, Johnson M, et al. Phase I clinical trial evaluating the safety and efficacy of ADP-A2M10 SPEAR T cells in patients with MAGE-A10+ advanced non-small cell lung cancer. *J. Immunother. Cancer* 10, e003581 (2022).
62. Moore T, Wagner CR, Scurti GM, et al. Clinical and immunologic evaluation of three metastatic melanoma patients treated with autologous melanoma-reactive TCR-transduced T cells. *Cancer Immunol. Immunother.* 67, 311–325 (2018).
63. Meyer T, Finn RS, Borad M, et al. Phase I trial of ADP-A2AFP TCR T-cell therapy in patients with advanced hepatocellular or gastric hepatoid carcinoma. *J. Hepatol.* 84, 113–121 (2026).
64. Wermke M, Holderried TAW, Luke JJ, et al. First-in-human dose escalation trial to evaluate the clinical safety and efficacy of an anti-MAGEA1 autologous TCR-transgenic T cell therapy in relapsed and refractory solid tumors. *J. Immunother. Cancer* 12, e008668 (2024).

## Supplementary analyses

### 1. Checkpoint response across cancer types

**Correlations.** We compared tumor mutational burden (TMB) with response across cancer types [32], matching exact registry codes. We included source-checked TMB medians from exomes, genomes and targeted panels. We excluded proxy cohorts, means and unspecified statistics. Assay footprints, variant filters and patient populations differed across studies.

For response analyses we required a verified objective response rate (ORR) source and at least 20 patients in the response denominator. We selected anti-PD-1 first, then anti-PD-L1, then anti-PD-1 plus anti-CTLA-4. Figure S1c restricts each comparison to cancer types with both TMB and CTA coverage. The analyses are exploratory. Some categories include related subtypes.

We resampled cancer types with replacement 2,000 times, recomputing Spearman correlations with tied ranks in each sample. The 2.5th and 97.5th percentiles give the 95% intervals. Supplementary Tables S2 and S3 list the sources, exclusions and sensitivity analyses.

Cancer types with higher median tumor mutational burden (TMB) had higher objective response rates to immune checkpoint inhibitors (ICIs) (ρ = 0.653, 95% CI 0.40 to 0.82, n = 41, Figure S1a). The chordoma response count awaits confirmation in the full report. Including this series gave ρ = 0.633, 95% CI 0.39 to 0.80, n = 42.

![Median TMB and checkpoint response](figures/fig16-tmb-vs-ici-recapitulation.png)

**Figure S1a | Median TMB and checkpoint response.** Each point represents a cancer type with at least 20 patients in the response denominator. The dashed line shows a linear fit to log-transformed TMB.

CTA RNA coverage showed little association with median TMB (ρ = 0.081, 95% CI −0.17 to 0.35, n = 67, Figure S1b). The correlation between coverage and response was imprecise for anti-PD-1 monotherapy (ρ = 0.237, 95% CI −0.21 to 0.62, n = 29, Figure S1c). Adding the combination-therapy cohort gave a similar estimate (ρ = 0.241, 95% CI −0.20 to 0.64, n = 30). Patient-level overlap was not measured.

![CTA RNA coverage and median TMB](figures/fig17-cta-coverage-vs-tmb.png)

**Figure S1b | CTA RNA coverage and median TMB.** Shading marks cancer types with coverage above 40% and TMB below 3 mutations/Mb.

![Correlations with objective response](figures/fig18-matched-checkpoint-response.png)

**Figure S1c | Correlations with objective response.** Both features use the same cancer types within each analysis. The prioritized ICI series adds adrenocortical carcinoma treated with nivolumab and ipilimumab to the anti-PD-1 series. Bars show 95% bootstrap intervals.

### 2. Classification across species

**Orthology.** We matched gene symbols across all three species and used Ensembl Compara 115 for the human–mouse comparison. When a human CTA had multiple mouse orthologs, we counted it once, prioritizing a CTA match, then RA only, then any other classification. We counted individual ortholog pairs separately.

Of 594 groups compared by gene symbol, 33 qualified as CTAs in at least two species (Figure S2b). Only 3 qualified in all three (*CSN2*, *DMRT1*, *LUZP4*). Another 18 qualified in humans and mice, 10 in humans and dogs, and 2 in dogs and mice (*CHRNG*, *ENTHD1*).

Symbol matching can miss orthologs. For example, 25 canine and 28 murine CTAs carried provisional identifiers. Ensembl Compara identified mouse orthologs for 229 human CTAs. Of these, 43 had a mouse ortholog that also qualified as a CTA, compared with 21 by symbol alone. These links connected 33 mouse CTAs through 64 pairs, of which 15 were one-to-one.

Another 95 human CTAs had a mouse ortholog classified as RA only and 91 mapped to other categories. For 106, we found no mouse ortholog. The human catalog therefore offers limited guidance about which antigens will reproduce the same expression pattern in a mouse model.

In dogs, stimulated blood cells and activated T cells expressed PDCD1, IFNG and CD70 [41, 53]. In mice, stimulated CD8+ T cells expressed several granzymes [40]. Single-cell data from 26 mouse organs identified *Sycp1* in cerebellar Purkinje cells.

![Candidate counts and conservation across species](figures/fig-main-7-mammalian-orthology.png)

**Figure S2 | Candidate counts and conservation across species.** **a**. Protein groups meeting both expression criteria (CTA) or only one (CA only or RA only). **b**. Shared gene symbols across species (left) and the classifications of mouse orthologs for each human CTA in Ensembl Compara (right).

**Table S10 | Classification of protein groups in each species.** Loci appear in parentheses. Only tumor specimens contribute to the tumor criterion. The five rightmost columns are mutually exclusive.

| Species | Assembly | Groups (loci) | Tumors and cell lines | CTA | CA only | RA only | Other | Unsafe |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Human | GRCh38 | 19,893 (20,099) | 135 cohorts + 1,037 lines | 335 | 40 | 174 | 1,088 | 18,256 |
| Dog | CanFam3.1 | 20,082 (20,199) | 24 cohorts (826 specimens) + 19 lines | 102 | 99 | 371 | 2,284 | 17,226 |
| Mouse | GRCm39 | 21,433 (21,760) | 32 cohorts (599 tumors) + 7 lines | 194 | 91 | 989 | 2,344 | 17,815 |

### 3. Population weighting and cumulative coverage

![RNA coverage weighted by US cancer mortality](figures/fig13-cta-addressable-us-mortality.png)

**Figure S3a | RNA coverage weighted by US cancer mortality.** Bars show individual antigens at p90. The union counts a specimen only once.

![RNA coverage weighted by US cancer incidence](figures/fig14-cta-addressable-us-incidence.png)

**Figure S3b | RNA coverage weighted by US cancer incidence.** The denominator weights each cancer category by new cases.

![Complementary expression across cancer types](figures/fig15-cta-stacked-coverage-top20.png)

**Figure S3c | Complementary expression across cancer types.** Successive segments add specimens without a previous antigen at p90.
