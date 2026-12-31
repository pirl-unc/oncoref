# OncoRef Technical Report: Cancer-Selective and Cancer–Testis Antigens Across Mammals

Comprehensive multi-assay definitions, adult normal-tissue safety screening, multi-species parameterization (human, dog, mouse), and forensic appendices

**December 31, 2026** · **OncoRef v1.69.0** · [Download Technical Report PDF](antigen-whitepaper/oncoref-antigen-technical-report.pdf) · [Readable Preprint & PDF](preprint/index.md) · [Interactive Explorer](antigen-explorer.html)

## Abstract

Published studies disagree on which proteins qualify as cancer–testis antigens (CTAs). Some require expression confined to testis and tumors. Others allow expression in ovary or placenta. [Hofmann et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2603434/) · [Comparison of three published lists](#three-published-cta-gene-lists).

OncoRef first screens for expression in healthy adult organs and immune cells. Among proteins that pass, a **cancer antigen (CA)** shows enrichment in at least one tumor and a **reproductive antigen (RA)** shows enrichment in a reproductive tissue or developing embryo. Each comparison uses the protein’s own non-reproductive adult reference. A protein that qualifies in both is a CTA, regardless of prior literature nominations.

> **CTA = CA ∩ RA**

Using each species’ own expression data, OncoRef classifies **19,893** human, **20,082** dog and **21,433** mouse protein groups. In humans, **40** qualify only in cancer, **174** only in reproduction and **335** in both. The healthy-tissue screen flags **18,256** as Unsafe. The remaining **1,088** are Other.

In a retrospective comparison, OncoRef flagged the primary targets in **2 of 2** regimens with documented grade 4–5 target-related injury and retained **5 of 5** tolerated CTA examples. Some outcomes informed curation. Withholding clinical organ-clearance evidence moved *CTAG2* from CTA to review. [Clinical comparison](#retrospective-clinical-concordance-in-tcr-t-and-tcr-bispecific-trials) · [*CTAG2* replay](#appendix-a-ctag2-and-the-rare-cell-review-gate).

<a id="how-oncoref-assigns-antigen-labels-in-humans-dogs-and-mice"></a>

## Graphical abstract

[![Tissue RNA bars, a mouse kidney single-cell map, protein staining, the human Unsafe screen, twelve human examples plotted against the enrichment cutoffs, and released counts by species.](antigen-whitepaper/graphical-abstract.png)](antigen-whitepaper/graphical-abstract.png)

The three examples show human *PRDM9* RNA in selected tissues, individual mouse kidney cells and human protein staining. Each dot is one cell from Tabula Muris. Teal marks proximal straight tubule cells. Brown marks stained membranes in the micrograph. [HPA measurements](audits/antigen-evidence-review-20261118/hpa-assay-measurements.csv.gz) · [Tabula Muris cell coordinates](https://github.com/czbiohub-sf/tabula-muris/blob/dedd8352d4348150e199162f966f7442976acdd3/00_data_ingest/03_tissue_annotation_csv/Kidney_droplet_annotation.csv) · [Micrograph by M. Urezkova](https://commons.wikimedia.org/wiki/File:HER2_IHC_happy_stain.png) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).

| Species | Tissue RNA examples | Single-cell RNA examples | Protein evidence |
|---|---|---|---|
| Human | [GTEx][gtex], [HPA][hpa] | [HPA][hpa], [CELLxGENE][census] | [HPA immunohistochemistry][hpa] |
| Dog | [Bgee](https://www.bgee.org/), [multi-organ atlas][organ-atlas], 7 healthy placentas (`GSE126031`, `GSE79121`) | 8 healthy whole-cell 10x atlases across 5 organs (`E-MTAB-14296` lung, `GSE254005` duodenum, `GSE291209` marrow + separated CD34+ HSPCs, `GSE271945` neuroretina, `GSE225599`/`GSE301630`/`GSE313451` PBMCs, `GSE218355` T cells) | [38-tissue mass spectrometry](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000099744) |
| Mouse | [Bgee](https://www.bgee.org/) (11 adult experiments) | [Tabula Muris](https://doi.org/10.1038/s41586-018-0590-4), [CELLxGENE Census][census], Allen Brain Cell Atlas `WMB-10Xv3`, 14 whole-cell adult GEO 10x organ atlases (`5.09M` adult somatic cells, 26 Vital/Protected organs) | [MGI GXD immunohistochemistry and immunoblot](https://www.informatics.jax.org/expression.shtml) |

[organ-atlas]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE219045

### Human evidence in the figure

| Evidence | What it tells us | Sources |
|---|---|---|
| Healthy tissue and immune-cell RNA | For each protein group, OncoRef uses the highest supported RNA level across non-reproductive adult tissues, immune cells, and Disposable tissues (`max(normal RNA, disposable-tissue RNA, 1 TPM)`). It excludes thymus. [How tissue levels are calculated](#categories) | [GTEx v11][gtex], [Human Protein Atlas (HPA) v23][hpa], [DICE][dice], [Monaco et al.][monaco] |
| Normal cell and tissue panels | Which cell types express the protein at levels that bulk tissue can obscure? | [HPA single-cell clusters][hpa], [CELLxGENE Census][census], [Siletti brain atlas][siletti], [Collin cornea atlas][collin], [specialized adult tissue panels][home] |
| Tumor RNA | Does any tumor specimen reach 10 times that healthy RNA level? Specimens include resections, biopsies, blood and marrow. | [TCGA][tcga] and other tumors in [Treehouse][treehouse], [TARGET][target], [Beat AML][beat], [OpenPBTA][pbta], [CoMMpass][mmrf], [CGCI Burkitt lymphoma][cgci], [CLLmap][cll]. [All 135 cohorts and their sources](#human-tumor-rna-sources) |
| Reproductive and embryo RNA | How much RNA is present in gonads, placenta, accessory tracts and developmental lineages? | [GTEx][gtex], [HPA][hpa], [ovarian follicles][follicles] (`GSE107746`), [Petropoulos][petropoulos], [Tyser][tyser], plus **27** SHA-256-pinned `datacache`-managed developmental, placental (`GSE247382`/`GSE89497`/`GSE152248`/`GSE126031`), spermatogenic/PGC (`GSE106487`/`GSE86146`/`GSE142585`/`GSE109033`), epididymis (`GSE148963`), gastrulation (`E-MTAB-6967`), and safety-niche (`GSE213796`/`GSE142653`/`GSE144870`) atlases (`oncoref.developmental`). |
| Protein staining | Which healthy cells stain? Among tumor patients assessed, how many stain positive? | [HPA normal tissue and pathology assays][hpa]. [Scoring and patient counts](hpa-cancer-reference.md) |
| Non-canonical translated ORFs (`uORFs`/`ncORFs`) | Do clean target genes host empirically translated uORFs, or do canonical CTA 9-mers collide with somatic `Unsafe\|Other` uORFs/dORFs? | [`orfdata`](https://github.com/pirl-unc/orfdata) Ribo-seq + MS catalogs via `oncoref.ncorf` (`NCORF_TE_CONTRACT_ID`) and opt-in `PeptideIndex.with_somatic_ncorfs()`. |

Bulk RNA flagged **17,507** human protein groups as Unsafe. Other evidence flagged **749** more. The figure includes [*TTN*](antigen-explorer.html?gene=TTN), [*INS*](antigen-explorer.html?gene=INS) and [*ERBB2*](antigen-explorer.html?gene=ERBB2) as examples. Reliable negative staining can raise the RNA cutoff for the same tissue. [Human screening thresholds](#evidence-sources-and-native-tpm-coverage) · [Dog and mouse parameterization (Appendices H–I)](#appendix-h-canine-9615-parameterization-spontaneous-cohorts-cell-lines-and-nomination-ledger) · [Versioned source files](#versioned-source-files).

*[Interactive antigen explorer](antigen-explorer.html) · [Readable Antigen Preprint (paper & PDF)](preprint/index.md) · [Near-CTA Forensic Audit (Appendix G)](#appendix-g-forensic-audit-of-popular-literature-near-ctas-counterfactual-thresholds-and-mhc-ip-ms-complementarity) · [Tissue injury hierarchy](tissue-hierarchy.md) · [Data & downloads](antigen-data.md)*

<p class="section-nav"><strong>Jump to:</strong> <a href="#goals-and-high-level-conceptual-architecture">Goals &amp; architecture</a> · <a href="#categories">Categories</a> · <a href="#why-bulk-rna-alone-is-insufficient">Multi-assay safety</a> · <a href="#retrospective-clinical-concordance-in-tcr-t-and-tcr-bispecific-trials">Retrospective clinical concordance</a> · <a href="#decision-tree-attrition-and-the-10-enrichment-rule">Decision tree, 10× &amp; purity</a> · <a href="#published-cta-oncofetal-and-placental-lists">Published lists</a> · <a href="#peak-tumor-expression-and-edge-cases">Top tumor targets</a> · <a href="#tissue-injury-tiers-patient-profiles-and-sex-restricted-ctas">Sex-restricted CTAs</a> · <a href="#comparative-multi-species-framework-human-dog-and-mouse">Multi-species</a> · <a href="#methods-protein-grouping-sources-and-thresholds">Methods</a> · <a href="#reproducing-the-catalog-and-downloads">Reproducibility &amp; downloads</a> · <a href="#appendices">Case studies</a></p>

## Goals and high-level conceptual architecture

1. **Check healthy tissues.** A tumor can strongly express a protein that healthy cells also need. OncoRef checks bulk tissue RNA, individual cell populations, activated immune cells and protein measurements. Each assay has its own cutoffs.
2. **Check whether the evidence identifies the protein.** Missing normal-tissue coverage, ambiguous reads or extensive sequence overlap can leave a group in Other. Only tumors sampled *in vivo* can support a CA call.
3. **Compare tumor and reproductive expression.** Either can qualify on its own. A group that qualifies in both is a CTA regardless of its literature history. The catalog records whether a tumor retained expression typical of its tissue of origin. For example, prostate tumors can retain expression of *SEMG2*. [*SEMG2* record](antigen-explorer.html?gene=SEMG2) · [Prostate adenocarcinoma cohort (PRAD)](#prostate-adenocarcinoma-prad).
4. **Apply the patient’s organ profile.** After classification, users can filter candidates by the organs a patient has and wants to protect.

![Species-agnostic data-to-decision architecture across OncoRef](images/oncoref-data-decision-tree.png)

*Figure 0.* Bird's-eye overview of all evidence classes OncoRef gathers regardless of species—reference proteome, somatic/immune/single-cell/protein safety screens, protected sensory/pediatric safety niches, tumor cohorts, reproductive/germline/placental/embryonic atlases, and translated ncORFs—and how each informs the decision tree, `HostContext`, and `PeptideIndex` subtraction.

![Steps from protein sequence to antigen label](antigen-whitepaper/antigen-screening-steps.png)

*Figure 1.* Within each species, OncoRef groups identical proteins, checks healthy tissues and assesses tumor and reproductive enrichment. Patient organ preferences apply after classification.

![Screening outcomes in humans, dogs and mice](antigen-whitepaper/species-screening-outcomes.png)

*Figure 2.* Each bar represents one species’ protein groups. Bar segments show the share assigned at each step. The counts at right give the three candidate categories.

## Categories

The five released categories are **Unsafe, Other, CA only, RA only and CTA**. The inclusive CA and RA counts each include CTA.

- **Unsafe** (18,256) groups have normal-tissue or immune-cell evidence that meets an exclusion rule.
- **Other** (1,088) groups either lack sufficient evidence to resolve a call or fall below both enrichment thresholds.
- **Cancer antigen** (CA, 375 groups) requires at least one qualifying tumor specimen after the eligibility checks.
- **Reproductive antigen** (RA, 509 groups) requires qualifying expression in reproductive tissue or a supported developmental lineage. A specified germ-cell assay can also establish membership.
- **Cancer–testis antigen** (CTA, 335 groups) requires both CA and RA membership.

For each protein, OncoRef compares tumor and reproductive RNA against the same healthy adult reference. It takes the larger of the normal and disposable tissue measurements, with a floor of 1 TPM.

> **Healthy reference = max(normal RNA, disposable-tissue RNA, 1 TPM)**
>
> **Qualifying RNA abundance ≥ 10 × healthy reference**

The normal RNA term is the highest supported donor 95th percentile across vital, protected and manageable organs and sorted immune subsets. The disposable tissue term covers selected tissues such as tonsil and gallbladder. Thymus and reproductive tissues are excluded from the reference.

The [cohort RNA export](api.md#cohort-rna-when-patient-rna-is-unavailable) labels reference percentiles in transcripts per million (TPM) as `oncoref_p50` through `oncoref_p90`, among other breakpoints. The optional synthesis estimate uses the selected percentile and a per-mRNA translation rate. A relative translation weight yields a separate ranking estimate. Neither estimate enters this RNA screen or substitutes for steady-state protein abundance measured by mass spectrometry.

The separate [normal RNA query](api.md#high-expression-in-normal-tissues) identifies genes with high bulk expression in selected tissues. At ≥50 nTPM, HPA v25.1 gives 7,073 genes across the 22 vital tissues in the v23 panel. HPA v23 gives 7,229 on that panel. Adding blood vessel, newly measured in v25.1, gives 7,174. This descriptive gene set has no CTA exemptions and does not change the protein classifications below.

![Antigen classification overview](antigen-whitepaper/classification-overview.png)

*Figure 3.* The overlap of CA and RA contains **335** CTAs. Across both sets there are **549** distinct candidate groups.

> [!IMPORTANT]
> These classifications are expression- and sequence-screening calls, not clinical target certifications. Translation efficiency, proteasomal processing, peptide–MHC presentation, surface topology, and receptor-specific off-target cross-reactivity require direct experimental validation.

## Why bulk RNA alone is insufficient

Looking only at whole-organ bulk RNA leaves dangerous blind spots. OncoRef combines complementary normal-tissue assays—bulk organs, sorted and stimulated immune cells, single-cell clusters, donor-resolved UMI atlases, adult cornea, protein staining/proteomics, and specialized tissue panels—so each one catches what the others miss:

- **Two bulk organ atlases plus sorted and stimulated immune cells.** Bulk RNA removes common housekeeping genes, but any single atlas has sampling gaps and postmortem artifacts. Combining cleaned GTEx v11 donor 95th percentiles (after removing cross-sample sequencing bleed) with HPA v23 tissues and brain regions keeps missing tissues from looking silent. Adding sorted and stimulated immune cells (`HPA`, `DICE`, `Monaco` in human; `ImmGen`, LPS macrophages, splenic NK cells, and `GSE261667` WT IL-2/IL-15 CD8+ CTLs in mouse; `GSE226767`/`GSE247355` PHA-stimulated PBMCs and activated T cells plus 8 healthy whole-cell 10x atlases in dog) catches immune-cell and effector-lymphocyte genes that get diluted out in whole blood without hardcoded exclusion lists.
- **Single-cell RNA atlases.** Grinding up an entire organ averages millions of cells together. A gene expressed at `50 TPM` inside `1%–3%` of vital cells (such as lung alveolar cells, heart muscle cells, eye pigment cells, or brain neurons) drops below `1 TPM` in bulk RNA. Single-cell cluster data (`HPA`, adult cornea `GSE155683`) and donor-level `UMI` counts (`CELLxGENE Census` + `Siletti` brain; `Tabula Muris`; `GSE225599`) spot these localized risks. Requiring `≥2` RNA molecules (`UMIs`) per cell across multiple studies and donors avoids false alarms from background droplet noise, while unfinished nuclear readthrough (*PLAC1*, *DUX4*) is separated from real cytoplasmic mRNA (*MAGEA12*).
- **Antibody staining (`IHC`) and mass spectrometry.** RNA levels do not always match protein levels: stable structural proteins can linger at low RNA levels, while untranslated chromatin leak (*LALBA* in spermatids; *PRAME* in adrenal fibroblasts) can produce `4–12 TPM` of RNA with zero detectable protein. Reliable positive antibody staining in HPA (or `>25–50 ppm` dog tissue mass spectrometry / mouse `GXD` `TS28` staining) directly marks a protein `Unsafe`, whereas confirmed negative human antibody staining grants calibrated extra headroom (`2×` Approved, `4×` Supported, `8×` Enhanced) above borderline bulk RNA.
- **Specialized tissue panels and smell/taste receptor guards.** Standard multi-organ atlases skip mineralized bone, tooth pulp, hair shafts, smell neurons, and taste buds. Adding adult human bone and olfactory panels catches unsafe targets (*SP7* at `193 TPM` in jawbone; *GFY* in `94.1%` of mature smell neurons) as `Unsafe`, while holding unscreened niches (*DSPP*) and single-neuron smell/taste GPCRs (`OR*`, `TAS1R*`, `TAS2R*`, `VN1R*`) out of `CA` and `CTA`.

![Unsafe proteins caught beyond bulk tissue RNA](audits/target-selection-20261110/rebuild/summary/normal-evidence-layers.png)

*Figure 4.* `Unsafe` proteins passing bulk tissue RNA ceilings that are caught by single-cell clusters, sorted immune subsets, normal IHC, donor-replicated rare-cell UMI counts, curated literature, or adult cornea scRNA. Bulk tissue RNA alone flags **17,507** `Unsafe` proteins; these six non-bulk modalities catch **749** additional `Unsafe` proteins (bars overlap where multiple non-bulk assays agree).

## Retrospective clinical concordance in TCR-T and TCR-bispecific trials

We grade each reported adverse event before asking what caused it. A systemic reaction can be life-threatening even when healthy-tissue recognition has not been established.

| Reported grade | Benchmark interpretation | Observations |
|---|---|---|
| 🔴 **4–5 · Intolerable** | Life-threatening injury (4) or death due to the event (5). | Two different MAGE-A3 receptors caused fatal cardiac or neurologic injury. Grade 4 systemic events, including cytokine release syndrome (CRS), are listed separately by attribution in [Appendix C](#appendix-c-clinical-regimens-and-receptor-specific-outcomes). |
| 🟡 **3 · Warning** | Severe. Review the injured organ, treatment required and recovery. | Two of three CEA TCR recipients had grade 3 diarrhea. One of 16 gp100 TCR recipients had grade 3 hearing loss. [CEA study](https://pubmed.ncbi.nlm.nih.gov/21157437/) · [gp100 study, Table 2](https://pubmed.ncbi.nlm.nih.gov/19451549/) |
| 🟢 **1–2 · Tolerable in this benchmark** | Mild or moderate. Record the event even when the regimen meets this tolerability criterion. | The gp100 study reported grade 1–2 skin reactions in 15 of 16 patients and grade 2 ocular toxicity in four. Under CTCAE v5, skin hypopigmentation (including vitiligo) has grades 1 and 2. [CTCAE v5, skin hypopigmentation](https://dctd.cancer.gov/research/ctep-trials/for-sites/adverse-events/ctcae-v5-8x11.pdf) |
| **Grade unreported** | Kept separate from all three bands. | The TYR study described vitiligo. We retain the observation without assigning a patient grade from the diagnosis. [TYR study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5935006/) |

Across **17** curated regimens, the primary targets in **2/2** examples with documented grade 4–5 target-related injury were Unsafe. **5/5** tolerated CTA examples retained CTA status, and **3** other tolerated regimens had Unsafe primary targets. These comparisons use a retrospective panel.

The baseline replay reproduced all 19,893 released classifications. Disabling the clinical organ-clearance layer, including its coupled CTAG2 locus attribution, changed one call. CTAG2 moved from CTA to Other:Review. Both regimens with fatal injury still had Unsafe primary targets. Four of the five tolerated CTA examples retained CTA status, and the three other tolerated regimens still had Unsafe primary targets. Withholding one product’s ledger entries at a time gave the same result. Removing lete-cel evidence moved CTAG2 to Other:Review while NY-ESO-1 stayed CTA. The held-out unit in a future evaluation should therefore be the product or receptor, with a dated policy and evidence cutoff fixed before outcomes become available. This replay retains previously calibrated assay rules. No independent held-out clinical result is available here. [Per-regimen calls and clearance provenance](antigen-whitepaper/clinical-clearance-ablation.csv).

[Appendix A. CTAG2 and the rare-cell review gate](#appendix-a-ctag2-and-the-rare-cell-review-gate) · [Appendix C. Clinical regimens and receptor-specific outcomes](#appendix-c-clinical-regimens-and-receptor-specific-outcomes).

![Clinical response or relapse-free survival versus normal-tissue signal](antigen-whitepaper/clinical-response-vs-normal-expression.png)

*Figure 5.* Clinical response across 17 retrospective regimens, with post-transplant relapse-free survival shown for the AML study. The dashed line marks the normal-tissue expression ceiling. The gray band identifies regimens with zero reported response or pending results.

![Normal-tissue assays and clinical clearance for each regimen](antigen-whitepaper/clinical-assay-attribution.png)

*Figure 6.* Each row is one regimen. Crosses mark an Unsafe finding, checkmarks identify staining or clinical evidence used in curation, and exclamation marks flag sequence similarity. The right column gives the observed clinical outcome.

## Decision tree, attrition, and the 10× enrichment rule

The normal-tissue and eligibility checks leave **835** human protein groups for comparison. **549** qualify as cancer antigens, reproductive antigens or both.

![Qualifying tumor samples per human CA-only or CTA protein group](antigen-whitepaper/tumor-sample-support.png)

*Figure 7.* One qualifying tumor sample supports 78 of 335 CTAs and 16 of 40 CA-only groups. The remaining groups have support from two or more samples. [Tumor ranking table](antigen-whitepaper/tumor-ranks.csv).

![Cumulative distribution of reproductive enrichment by released category](antigen-whitepaper/reproductive-fold-distribution.png)

*Figure 8.* The curves show the fraction of protein groups at or below each reproductive fold value among the 908 groups measured on both axes. The dashed line marks 10×. The other 18,985 groups have at least one missing fold measurement, including all 18,256 Unsafe groups.

![Tumor and reproductive enrichment for 908 measured human protein groups](antigen-whitepaper/joint-enrichment.png)

*Figure 9.* Each point is one group. Prior to sorted spermatogenic-stage resolution (`GSE106487`), *LIPJ* sat at 17.43× in tumor and 9.64× in bulk testis (now promoted to `CTA` at 32.1× in round spermatids). Three additional CTAs below the bulk reproductive threshold qualify through the protamine-diluted germline rule, and two fetal-organogenesis CTAs (`AMELX`, `HOXB1`) qualify via replicated developmental `UMI-CPM`. Four RA-only olfactory receptors above the tumor threshold lack coverage of normal olfactory epithelium. [Assay adjudications](audits/assay-boundary-near-self-20261123/index.md).

Each protein group carries one released category. Unresolved proposals appear alongside it with a reason, date and sources. [Appendix B. TRIM49 and a pending retinal adjudication](#appendix-b-trim49-and-a-pending-retinal-adjudication) · [Pending reviews](antigen-explorer.html#pending).

![OncoRef classification decision tree](audits/target-selection-20261110/rebuild/summary/decision-tree.png)

*Figure 10.* Exact classification decision tree showing every binary gate, precedence order, and historical baseline leaf count across the coding proteome.

![Proteome-wide attrition across screening gates](audits/target-selection-20261110/rebuild/summary/funnel-all.png)

*Figure 11.* Sequential attrition across screening gates, assigning each excluded protein once at its first failing gate. The broken x-axis above 3,000 keeps post-bulk filters readable. [Baseline step counts (CSV)](audits/target-selection-20261110/rebuild/summary/funnel-all.csv).

The following plots show the **908** groups with complete healthy-panel measurements. These include **73** groups held in Other. A group can cross the expression threshold while its normal-cell coverage or locus attribution is still unresolved.

![Cancer enrichment relative to the healthy adult baseline](audits/target-selection-20261110/rebuild/summary/cancer-enrichment.png)

*Figure 12.* Cancer enrichment (<span class="cat cat-ca">CA</span>) across compared protein groups (values below 0.05 TPM clipped to the axis floor).

![Reproductive and developmental enrichment relative to the healthy adult baseline](audits/target-selection-20261110/rebuild/summary/reproductive-enrichment.png)

*Figure 13.* Reproductive and developmental enrichment (<span class="cat cat-ra">RA</span>) against the identical healthy adult baseline (values below 0.05 TPM clipped to the axis floor).

Exclusive category and locus counts across the current `oncoref.target-selection.2026-12-08.2` catalog:

| Exclusive category | Protein records | Member loci |
| --- | --- | --- |
| CTA | 335 | 371 |
| Cancer Antigen only | 40 | 42 |
| Other:Expression | 257 | 263 |
| Other:Review | 737 | 738 |
| Other:Sequence | 48 | 50 |
| Other:Unscreened tissue | 46 | 46 |
| Reproductive Antigen only | 174 | 176 |
| Unsafe | 18,256 | 18,413 |

The catalog records whether tumor expression arises outside the normal reproductive tissue of origin. Cultured cell lines can help interpret a tumor signal. Cancer membership requires a qualifying *in vivo* witness. [Appendix D. Tumor lineage, assay attribution and anatomical coverage](#appendix-d-tumor-lineage-assay-attribution-and-anatomical-coverage).

![Ectopic and lineage-retained tumor expression by species](antigen-whitepaper/tumor-lineage-activation.png)

*Figure 14.* Tumor expression can occur outside the source organ, in the corresponding lineage, or in both. Counts are protein groups.

![Mouse expression in tumors compared with pure cancer cell lines](antigen-whitepaper/mouse-tumors-and-cell-lines.png)

*Figure 15.* High expression in a graft paired with low expression in cultured cancer cells can reflect infiltrating immune cells. The comparison includes `7` pure mouse cancer cell lines.

![Chemosensory receptor classifications in three species](antigen-whitepaper/chemosensory-receptor-calls.png)

*Figure 16.* No chemosensory receptor group receives CA-only or CTA status in any of the three species. Colors show how the remaining groups were classified.

## Published CTA, oncofetal, and placental lists

### Three published CTA gene lists

How much do large expression surveys agree on *which* genes to call? Wang and da Silva started with expression in whole testis. Bruggeman started with individual germ-cell populations. All three examined human tumors. Their supplementary tables make it possible to compare their nominations gene by gene.

| Study | How a gene entered the published list | Genes in source list | Mapped protein groups |
| --- | --- | ---: | ---: |
| [Wang et al. (2016)](https://doi.org/10.1038/ncomms10499) | Testis-specific expression and activation across a survey of 19 cancer types. Supplementary Data 3A contains the broad protein-coding CT list. | 1,019 | 988 |
| [da Silva et al. (2017)](https://doi.org/10.18632/oncotarget.21715) | Of 1,103 testis-enriched genes, 745 met the tumor-expression criterion in at least 10% of samples from at least one of 15 cancer types (Supplementary Table 2). | 745 | 724 |
| [Bruggeman et al. (2018)](https://doi.org/10.1038/s41388-018-0357-2) | Expression in microdissected male germ cells, low expression in healthy somatic tissues and high expression in tumors. The authors called these germ cell–cancer genes (Supplementary Dataset 1D). | 756 | 692 |

![Venn diagram comparing the protein groups nominated by Wang, da Silva and Bruggeman.](antigen-whitepaper/three-paper-cta-overlap.png)

*Figure 17.* **45 of 1,779 distinct protein groups appear in all three lists.** Each number counts the groups in that region alone. *LIN28B* and *TTK* are examples in the three-way intersection. We mapped the source genes to the human coding catalog, counting loci that encode identical proteins once per study. The comparison includes every mapped nomination regardless of its OncoRef label. [Download membership by protein group](antigen-whitepaper/three-paper-cta-membership.csv) · [Source tables and mapping](cta-landscape-sources.md#complete-source-sets).

![Released categories for each disjoint region of the three published lists.](antigen-whitepaper/three-paper-overlap-calls.png)

*Figure 18.* Where do the nominated proteins end up? Of the 45 groups on all three lists, 10 are released CTAs, 33 are Unsafe and two are Other. Counts in each row sum to the number of distinct protein groups in that region. A pair names groups absent from the third list. The group labels below identify two examples in every region.

| Papers (exclusive region) | Examples with the most curated CTA-list nominations |
| --- | --- |
| Bruggeman | *DEPDC1B* (Unsafe), *GK3* (Unsafe) |
| Wang + da Silva | *MAGEA1* (CTA), *MAGEA12* (Unsafe) |
| da Silva | *CDRT15* (Unsafe), *CT45A1* (CTA) |
| Wang | *MAGEA10* (CTA), *CT55* (CTA) |
| Wang + Bruggeman | *IGF2BP3* (Unsafe), *LIN28A* (Unsafe) |
| Wang + da Silva + Bruggeman | *MAGEA3* (Unsafe), *MAGEA4* (CTA) |
| da Silva + Bruggeman | *IGLL1* (Unsafe), *RGPD4* (Other) |

![Chromosome X membership and three normal-tissue exclusion criteria across the seven overlap regions.](antigen-whitepaper/three-paper-gene-properties.png)

*Figure 19.* The first column gives the percentage of each region with at least one locus on chromosome X. The next three give the percentages with a recorded exclusion from bulk RNA, HPA single-cell clusters or HPA normal-tissue staining. Of the 558 groups unique to Bruggeman, 94% trigger a bulk RNA exclusion, compared with 29% of the 446 shared exclusively by Wang and da Silva. A protein can trigger several exclusions. Each percentage uses all mapped groups in its row. [All genes, memberships, properties and released calls](antigen-whitepaper/three-paper-cta-membership.csv).

These three papers illustrate how the choice of normal tissue and tumor evidence affects a list. Other studies asked different questions. For example, Chang and colleagues reported 1,036 testis-specific protein-coding genes expressed in **testicular germ cell tumors**. Their list falls outside this three-paper diagram. [Chang et al. (2019)](https://doi.org/10.1002/cam4.2223).

### Comparison to related CTA and tumor-antigen resources

Prior CTA and tumor-antigen resources generally focused on bulk biological discovery or static epitope cataloging rather than multi-modal, multi-species immunotherapy safety engineering:

| Resource | Species & Scope | Healthy-Tissue Safety Screen | Developmental & Host-Sex Axis | Paralog & Peptide Handling | Validation & Software |
|---|---|---|---|---|---|
| **[CTDatabase](https://pubmed.ncbi.nlm.nih.gov/18842623/)** (Almeida et al., *NAR* 2009) | Human only (~276 genes) | RT-PCR / EST curation (frozen 2009) | Testis-centered; gender-blind | Gene symbols only | None; static web table |
| **[Wang et al.](https://doi.org/10.1038/ncomms10499)** (*Nat. Commun.* 2016) & **[da Silva et al.](https://doi.org/10.18632/oncotarget.21715)** (*Oncotarget* 2017) | Human only (1,019 / 745 bulk CT) | Bulk GTEx / TCGA only (no scRNA/IHC) | Bulk adult testis; gender-blind | Gene symbols only | None; static supplementary tables |
| **[Bruggeman et al.](https://doi.org/10.1038/s41388-018-0357-2)** (*Oncogene* 2018) | Human only (756 germ-cell genes) | Bulk microdissected testis vs. somatic | Male germ cells only | Gene symbols only | None (>90% fail rare-cell safety) |
| **[CTexploreR](https://doi.org/10.1371/journal.pgen.1011734)** (Loriot et al., *PLOS Genet.* 2025) | Human only (R/Bioconductor) | Bulk GTEx/HPA/CCLE/TCGA; no rare-cell UMI gate | Testis + somatic bulk summary | Gene-level; no peptide subtraction | None; R exploration package |
| **[TANTIGEN 2.0](https://doi.org/10.1186/s12859-021-03962-7)** (Zhang et al., *BMC Bioinf.* 2021) | Human only (epitope knowledge base) | Literature-compiled; no proteome safety screen | Mixed tumor/self antigens | Known curated epitopes | Literature citations; web DB |
| **[HLA Ligand Atlas](https://doi.org/10.1136/jitc-2020-002071)** (Marcu et al. 2021) & **[nuORFdb](https://doi.org/10.1038/s41587-021-01021-3)** (Ouspenskaia et al. 2022) | Human benign / tumor MS & Ribo-seq | Bulk MHC-IP MS (complementary, blind to <1% somatic niches) | Organ-level ligandome / ncORFs | Peptide-level MS & unannotated ORFs | Complementary positive MS / somatic ncORF layer |
| **[Parker et al.](https://doi.org/10.1016/j.cell.2020.08.022)** (*Cell* 2020) & **[Dannenfelser et al.](https://doi.org/10.1016/j.cels.2020.08.002)** (*Cell Syst.* 2020) | Human CAR-T off-tumor / surfaceome | Rare-cell neurotoxicity case (*CD19*) / bulk surfaceome | Extracellular binders only | Surface-protein pairs | Combinatorial CAR-T logic; no pMHC |
| **OncoRef (this report)** | Human (**335**), Dog (**102**), Mouse (**194**) | Bulk + donor scRNA UMI + cornea + IHC/MS + stimulated immune | Germline + embryo + placenta; `CTA-M`/`F`/`P`/`MF` host routing | Protein groups + 0/1/2-mm canonical & somatic ncORF subtraction | **17** TCR-T trials + **1,037** cell lines; parameterizable Python API |

### The broader literature curation

OncoRef maps **149** curated papers across four antigen families: classical CTA / cancer–germline catalogs, oncofetal / DUX4 / early-embryo programs, placental and reproductive catalogs, and focused single-gene or tumor-vasculature studies. Literature citations are provenance metadata; a published nomination never overrides normal-tissue expression.

Retention tracks how strictly each paper screened healthy tissues. Focused modern CTA and DUX4 studies (`Seager et al. 2024`, `Chew et al. 2019`, `Carter et al. 2023`, `Loriot et al. 2025`) retain **34%–67% CTAs**, whereas broad germ-cell, microarray, ZGA, and cancer–placenta lists (`Bruggeman et al. 2018`, `Smith et al. 2023`, `Jamin et al. 2021`, `Bradley et al. 2020`) are **92%–100% `Unsafe`** under modern adult somatic screening.

![Published CTA, oncofetal, and placental lists under OncoRef screening](audits/target-selection-20261110/rebuild/summary/literature-sources-retention.png)

*Figure 20.* Share of mapped protein groups (`n` shown per study) retained as <span class="cat cat-cta">CTA</span>, <span class="cat cat-ca">CA only</span>, or <span class="cat cat-ra">RA only</span> versus assigned to <span class="cat cat-other">Other</span> or <span class="cat cat-unsafe">Unsafe</span>. [Full 149-source table (CSV)](audits/target-selection-20261110/rebuild/summary/literature-sources.csv).

### Human CTA literature overlap

![Three-way Venn diagram of human CA, RA and published CTA or cancer-germline nominations. The entire CA and RA intersection is OncoRef CTA.](antigen-whitepaper/literature-cta-overlap.png)

*Figure 21.* **OncoRef CTA = CA ∩ RA**, regardless of literature membership. The teal region includes 253 groups nominated in the curated CTA or cancer-germline sources and 82 without a nomination in those sources. The dashed circle counts each mapped protein group once when any member gene has a nomination. Region counts are exact and circle areas are schematic. [Protein groups and source DOIs](antigen-whitepaper/literature-cta-overlap.csv) · [Source classifications](audits/target-selection-20261110/rebuild/summary/literature-sources.csv).

The broader analysis below also includes placental and oncofetal nominations. Across those sources, **373** of **2,233** published nominations meet CA or RA criteria and **1,860** fall outside both sets.

![Attrition of published CTA and oncofetal nominations](audits/target-selection-20261110/rebuild/summary/funnel-published.png)

*Figure 22.* Sequential attrition of **2,233** published CTA/oncofetal nominations through the same gates, leaving **373** candidates. [Baseline step counts (CSV)](audits/target-selection-20261110/rebuild/summary/funnel-published.csv).

## Peak tumor expression and edge cases

Across the **549** candidate union, **149** protein groups reach **≥100 TPM** in at least one QC-passing tumor sample, **28** reach **≥1,000 TPM**, and **132** have **≥10 known independent patients** crossing the `10×` cutoff. Median peak tumor expression is **70.59 TPM** for `CTA` and **38.14 TPM** for `CA only`.

[Appendix F. Protein rankings and literature anchors](#appendix-f-protein-rankings-and-literature-anchors).

## Tissue injury tiers, patient profiles, and sex-restricted CTAs

OncoRef separates three tissue-policy questions: **anatomical role** (healthy baseline vs. <span class="cat cat-ra">RA</span>-qualifying reproductive/embryonic tissue vs. `thymic`), **adult injury tier** (clinical consequence of sustained organ or cell-type loss), and **patient-specific organ protection** (downstream anatomy and tolerance via `--profile`). A tissue can qualify <span class="cat cat-ra">RA</span> while retaining a protective rating—adult testis qualifies <span class="cat cat-ra">RA</span> while carrying a `Protected` injury tier, and breast biopsies are split into lactating versus resting mammary via a coordinated milk-program signature (*LALBA*, *CSN1S1*, *CSN2*, *CSN3*).

| Adult injury tier | Policy interpretation | Examples |
|---|---|---|
| **Vital** | Loss threatens life, essential repair, or major sensory/neurological function | Heart, neurons, corneal endothelium, ocular melanocytes, regenerating mucosal crypt progenitors (e.g., colonic undifferentiated cells) |
| **Protected** | Persistent loss is consequential and clinical compensation is poorly established | Salivary gland, differentiated colon enterocytes, whole skin, adult testis, ovary |
| **Manageable** | Defined loss has an established precedent for clinical compensation or replacement | Thyroid, mature B cells |
| **Disposable** | A narrow compartment carries a specific loss allowance | Cutaneous melanocytes, hair follicles, gallbladder, adult whole thymus |

Bulk measurements inherit the organ tier; permissive cell-type exceptions require resolved cell identity, and mixed populations keep the more protective tier ([organ and cell hierarchy](tissue-hierarchy.md), [tissue tier policy](tissue-tiers.md)). Adult whole thymus is rated `Disposable` under the organ-loss hierarchy, but because medullary thymic epithelial cells (`mTECs`) promiscuously express tissue-restricted antigens during central tolerance ([human mTEC study](https://pmc.ncbi.nlm.nih.gov/articles/PMC2211762/)), bulk thymus sits in the `thymic` scope and is excluded from both enrichment denominators (`N` and `D`), while independent normal-expression and protein screens still apply ([thymectomy cohort](https://pubmed.ncbi.nlm.nih.gov/37530823/)).

### Biological membership versus patient-specific filtering

Biological <span class="cat cat-cta">CTA</span>, <span class="cat cat-ca">CA</span>, and <span class="cat cat-ra">RA</span> labels record where a protein is expressed, not what a particular patient can safely lose. Default biological sets leave reproductive tissues unprotected until you opt in. Downstream patient profiles (`female-patient`, `male-patient`, lactation, pregnancy, or custom overrides) mark each compartment as <span class="cat cat-protect">Protect</span>, <span class="cat cat-loss">Accept loss</span>, or <span class="cat cat-absent">Absent</span> ([rules and limits](host-selection.md)). Protecting testis narrows the **335** biological CTAs to **79** retained candidates; pregnancy leaves **0** retained (**128** unresolved due to incomplete developmental coverage, **207** excluded by expression in a protected organ).

![Patient anatomy and organ-loss choices across profiles](audits/target-selection-20261110/rebuild/summary/host-profiles-matrix.png)

*Figure 23.* Compartment choices (<span class="cat cat-protect">Protect</span>, <span class="cat cat-loss">Accept loss</span>, <span class="cat cat-absent">Absent</span>, or unprotected) across standard patient profiles.

![Patient-profile screening outcomes for biological CTAs](audits/target-selection-20261110/rebuild/summary/host-profiles-outcomes.png)

*Figure 24.* Downstream screening outcomes across biological CTAs under each patient profile. Filtering a candidate out for one patient narrows the target list and expands the peptide-subtraction background without relabeling its biological <span class="cat cat-cta">CTA</span> identity.

### Sex-restricted reproductive antigens and cross-sex CTAs

Because male and female reproductive organs are anatomically distinct, an antigen restricted to one sex's reproductive tract has no normal target organ in non-pregnant, non-lactating patients of the opposite sex. Crucially, `HostContext` (`oncoref.host_context`) uses the **same `Protected` + negative-IHC calibration as Stage 1 somatic safety (`8.0 TPM / 8.0 nTPM` base ceiling, raised `2×` to `16.0 TPM / 16.0 nTPM` in human compartments where routine IHC is `not_detected`)**—empirically anchored by the Clinical TCR Gold Standard (`IMA203` on *PRAME* at `10.93 TPM` adrenal / `12.0 nTPM` heart fibroblasts with negative IHC and `0` organ toxicity at `52.5%` ORR). Every Reproductive Antigen (**509** RAs) and Cancer–Testis Antigen (**335** CTAs) belongs to **one of four mutually exclusive host-physiology classes** (**`RA-M` / `CTA-M`**, **`RA-P` / `CTA-P`**, **`RA-F` / `CTA-F`**, **`RA-MF` / `CTA-MF`**, with `RA-{M,P,F,MF}-only` denoting `RA \ CA` rows):

| Sex-restriction class | All RAs (`RA-*`) | CTAs (`CTA-*`) | RA-only (`RA-*-only`) | Adult host-protection criterion | Representative proteins |
| --- | --- | --- | --- | --- | --- |
| **Male-restricted** | `RA-M` (`MRA`): **364** | `CTA-M`: **229** | `RA-M-only`: **135** | Clears all non-pregnant, non-lactating female adult organs (`ovary`, female tract, `XX resting_breast` < 8; < 16 with `IHC−`) | `NY-ESO-1`, `MAGEA4`, `XAGE1A/B`, `VCY/1B`, `CT83`, `SEMG2`, `PLAC1`, `XAGE3`, `DKKL1`, `SYCP1`, `KRTAP20-4` |
| **Pregnancy / peripartum-only** | `RA-P` (`PRA`/`RA-E`): **78** | `CTA-P` (`CTA-E`): **54** | `RA-P-only`: **24** | Clears all non-pregnant, non-lactating adult reproductive and resting-mammary organs in **both** sexes (< 8; < 16 with `IHC−`) | `DUX4`, `ERVV-1`, `ERVV-2`, `LGALS16`, `BTN1A1`, `CER1`, `LEUTX`, `PSG7` (`RA-P-only`), `NLRP8` (`RA-P-only`) |
| **Female-restricted** | `RA-F` (`FRA`): **18** | `CTA-F`: **12** | `RA-F-only`: **6** | Clears all male adult organs (`testis`, `epididymis`, `prostate`, `seminal vesicle`, non-secretory `XY resting_breast` < 8; < 16 with `IHC−`) | `CSN2`, `LALBA`, `ZP4`, `DPPA3`, `CPSF4L`, `IZUMO1R`, `ACCSL`, `TBXT`, `KHDC3L`, `ZAR1L`, `VRTN`, `PRR23E`, `BMP15` (`RA-F-only`), `WEE2` (`RA-F-only`), `PABPN1L` (`RA-F-only`) |
| **Shared male & female** | `RA-MF` (`SRA`): **49** | `CTA-MF`: **40** | `RA-MF-only`: **9** | ≥ 8 TPM/nTPM (or ≥ 16 with `IHC−`, or positive IHC) in adult organs of both sexes | `PRAME`, `SCGB1D4`, `CTAG2`, `MOS`, `ACTL8`, `NLRP4`, `OOSP2`, `SPO11`, `DMRTC2`, `PIWIL3`, `FOXR1`, `NLRP13` (`RA-MF-only`) |

The cross-sex asymmetry remains stark even after rescuing adult female oocyte expression: **283** of **335** CTAs (`CTA-M + CTA-P`, **84.5%**) clear every adult female organ in non-pregnant, non-lactating women, whereas **66** (`CTA-F + CTA-P`, **19.7%**) pass the specified adult male host-organ screen, with **`CTA-M` outnumbering `CTA-F` by 19.1 to 1 (`229` vs. `12`)** and **`RA-M` outnumbering `RA-F` by 20.2 to 1 (`364` vs. `18`)** ([download full sex-restricted table](antigen-whitepaper/sex-restricted-antigens.csv)).

![Classification by reproductive lineage](antigen-whitepaper/reproductive-lineage-classifications.png)

*Figure 25.* Each row follows a set of mammary, oocyte, meiotic, Müllerian or placental genes through classification. Segment widths show the share of each lineage in each category. [Gene-level audit](antigen-whitepaper/female-lineage-audit.csv).

![Expression in adult male and female organs](antigen-whitepaper/adult-organ-exposure.png)

*Figure 26.* Each point is a human CTA. The axes show its highest expression in adult male and non-pregnant, non-lactating female organs. Dashed lines mark the organ-screen cutoffs.

[Appendix E. Mammary, ovarian and placental lineages](#appendix-e-mammary-ovarian-and-placental-lineages).

## Comparative multi-species framework: human, dog, and mouse

OncoRef applies one mathematical definition of <span class="cat cat-ca">CA</span>, <span class="cat cat-ra">RA</span>, <span class="cat cat-cta">CTA</span>, `tumor_activation_mode`, pure *in vitro* cell-line purity tracking, and the 4-way physiological sex-restriction partition (`RA-M`/`CTA-M`, `RA-F`/`CTA-F`, `RA-P`/`CTA-P`, `RA-MF`/`CTA-MF`) across **human (`9606`)**, **domestic dog (`9615`)**, and **laboratory mouse (`10090`)**—with all species-native normal, immune, single-cell, protein, developmental, and tumor screens active in every species and zero cross-species label borrowing ([Appendices H–J](#appendix-h-canine-9615-parameterization-spontaneous-cohorts-cell-lines-and-nomination-ledger), [dataset bindings CSV](antigen-whitepaper/species-datasets.csv), [cross-species ortholog concordance CSV](antigen-whitepaper/cross-species-orthologs.csv)).

| Species (taxon) | Pinned references | Comparison unit(s) | Evidence modalities | Packaged catalog status |
| --- | --- | --- | --- | --- |
| Homo sapiens (`human`, 9606) | `ensembl115` | `TPM` | 8/8 active | 335 CTA · 40 CA only · 174 RA only · 1,088 Other · 18,256 Unsafe |
| Canis lupus familiaris (`dog`, 9615) | `ensembl98`, `refseq106` | `TPM`, `TMM-CPM` | 8/8 active | 102 CTA · 99 CA only · 371 RA only · 2,284 Other · 17,226 Unsafe |
| Mus musculus (`mouse`, 10090) | `ensembl115` | `TPM` | 8/8 active | 194 CTA · 91 CA only · 989 RA only · 2,344 Other · 17,815 Unsafe |

![Tumor specimens in each dog cohort](antigen-whitepaper/dog-tumor-cohorts.png)

*Figure 27.* The released dog catalog includes 826 specimens in 24 cohorts. The annotations count CTAs whose highest tumor measurement came from each cohort.

![Tumor specimens in each mouse cohort](antigen-whitepaper/mouse-tumor-cohorts.png)

*Figure 28.* The released mouse catalog includes 599 tumor specimens in 32 cohorts. The cohorts include grafts, genetically engineered tumors and carcinogen-induced tumors.

![Reproductive organ profiles of CTAs by species](antigen-whitepaper/species-cta-organ-profiles.png)

*Figure 29.* Colors show the share of released CTAs in each organ profile. Male reproductive restriction is the most frequent profile in all three species.

### *Homo sapiens* (taxon 9606)

The human catalog groups **20,099** coding loci into **19,893** protein groups. Across **135** tumor cohorts, **323** of **335** CTAs reached the tumor threshold outside their reproductive tissue of origin.

### *Canis lupus familiaris* (taxon 9615)

The dog catalog includes **826** tumor specimens in **24** cohorts. Of **20,082** protein groups, **102** qualify on both expression routes, **99** only in cancer and **371** only in reproductive tissue. The **19** cultured lines provide a separate comparison. [Dog cohorts and normal-tissue sources (Appendix H)](#appendix-h-canine-9615-parameterization-spontaneous-cohorts-cell-lines-and-nomination-ledger).

### *Mus musculus* (taxon 10090)

The mouse catalog includes **599** tumors in **32** cohorts and **7** cultured lines. Of **21,433** groups, **194** qualify on both routes, **91** only in cancer and **989** only in reproductive tissue. [Mouse cohorts (Appendix I)](#appendix-i-murine-10090-parameterization-in-vivo-cohorts-cell-lines-and-p1a-audit) · [Cross-species orthology (Appendix J)](#appendix-j-human-malignant-cancer-cell-line-purity-panel-and-cross-species-cta-orthology).

An earlier expansion audit (`2026-12-03`) evaluated 22 additional *in vivo* animal cohorts using OncoRef's shipped AA21 (`U` selenocysteine-aware), all-isoform sequence-anchored cross-assembly synonym indexes (`oncoref.species_synonyms`, spanning `mm9`/`mm10`→`GRCm39` and `CanFam3.1`/`RefSeq 106`/`ROS_Cfam_1.0`→Ensembl 98), strict `≥200` OR/`Olfr` gDNA QC (`NaN` fail-closed on low-OR panels), and zero-fill elimination—motivating the subsequent full catalog promotion and cross-species data-source audit that established the current **194** mouse CTAs (`32` cohorts, `599` tumors) and **102** dog CTAs (`24` malignant cohorts, `826` tumors). [Expansion audit (2026-12-03)](audits/animal-tumor-expansion-20261203/index.md) · [Earlier intake manifests](audits/animal-tumor-intake-20261130/index.md).

## Methods: protein grouping, sources, and thresholds

### Protein-group counting unit

Source gene identifiers across RNA, single-cell, and protein atlases map to human **Ensembl 115** loci. Each locus gets one qualified reference translation—preferring **MANE Select** on the primary assembly, then **Ensembl canonical**—checked for coding biotype, complete start/stop codons, uninterrupted ORF, and absence of translation conflicts ([transcript selection audit](audits/cta-transcript-selection-20261108/index.md)).

Paralogous loci encoding identical proteins (`SPANXA1/2`, `XAGE1A/B`, `VCY/1B`) collapse into one protein group by representative amino-acid sequence even when cDNAs differ. Wherever sample identities exist, member-locus expression is summed within each sample before comparing across cohorts. The **529** records lacking a qualified representative sequence stay visible; missing translation blocks admission even when RNA is measured ([sequence and peptide-subtraction API](antigen-sequences.md)).

### Evidence sources and native-TPM coverage

The [source inventory](#versioned-source-files) records **324** versioned files. The tissue audit lists **1,221** source and context combinations. The human tumor comparison includes **135** cohorts. Each assay retains its native units. [Sources by assay](#human-evidence-in-the-figure) · [Tumor cohort index](#human-tumor-rna-sources).

![Native-TPM coverage across somatic, immune, disposable, and thymic tissues](audits/target-selection-20261110/rebuild/normal-rna/tpm-coverage-somatic.png)

*Figure 30.* Native-TPM tissue coverage across somatic organs, immune subsets, disposable tissues, and thymus (empty out-of-panel columns omitted). Colored cells mark qualifying coverage for at least one assessed protein group; gray marks no qualifying coverage.

![Native-TPM coverage across neural, ocular, reproductive, and developmental tissues](audits/target-selection-20261110/rebuild/normal-rna/tpm-coverage-neural-repro.png)

*Figure 31.* Native-TPM coverage across brain, eye, nerve, reproductive, and embryonic tissues. **Qualifies RA** marks individual reproductive samples or supported embryo-lineage means capable of qualifying `RA`; **Context only** marks tissue summaries retained for display.

<details markdown="1">
<summary>Exact quantitative gate thresholds and rare-cell provenance rules</summary>

* **Bulk, cluster, and immune RNA ceilings:** Base limits in TPM and nTPM are **4 for Vital, 8 for Protected, 16 for Manageable**. Matched negative IHC across routine contexts of the tissue raises the ceiling by 2× (Approved), 4× (Supported), or 8× (Enhanced), alongside limited registry clinical adjustments. Exceeding a `Vital` or `Protected` ceiling establishes `Unsafe`; `Manageable` establishes `Unsafe` only above **128**.
* **Donor-resolved rare-cell RNA and consortium provenance:** Evaluated in native UMI counts per adult donor and named cell type. In a `Vital` population, a donor signal requires **≥10 cells** and **≥1%** of cells with ≥2 molecules (replicated across independent study groups), or **≥5%** in a single study; `Protected` populations double those frequency cutoffs. Shared consortium collections (Baylor/Chen eye, Sanes eye, Allen reference brain, Michigan kidney, Teichmann heart) and donors embedded in integrated atlases (HLCA, Baylor/Chen eye, SEA-AD) are resolved to their original study group and biological donor ID before counting replication. Replicated signals without locus mapping risk (or with independent bulk or gene-specific confirmation) establish `Unsafe`; unresolved locus attribution or single-study signals go to `Other:Review`.
* **Structural and home-tissue gates:** Unsupported nested sequences, read-through loci, or ≥95% 9-mer containment in `Unsafe` proteins produce `Other:Sequence`. A curated adult normal tissue outside the native-TPM panels (*DSPP* odontoblasts) or an unvalidated monogenic chemosensory GPCR (`OR*`, `TAS1R*`, `TAS2R*`, `VN1R*`) assigns `Other:Unscreened tissue` when `RA` is negative (or `Reproductive Antigen only` when `RA` qualifies); fetal-only tissues (*AMELX* in developing tooth epithelium) keep their developmental scope.
* **Eligibility and Disposable cap:** Eligibility requires complete coverage across **35** healthy contexts, target peak above every measured non-reproductive and Disposable value, and Disposable expression ≤ **32** TPM and ≤ **32** nTPM.
* **Embryo lineage support for RA:** Well-sampled lineages require ≥20 cells, ≥5 cells at ≥1 TPM, and ≥10% positive cells; smaller lineages require ≥5 cells, ≥50% positive cells, and replication in two independent embryos of the same stage and lineage. Within-site donor/biopsy **P95** dampens isolated healthy outliers but cannot diagnose carryover or prove absence from an unmeasured rare cell type.

</details>

<details markdown="1">
<summary>How each source enters classification</summary>

| Source family | Evidence provided | Role in classification |
|---|---|---|
| **[Ensembl](https://www.ensembl.org/) and [MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/) sequence registry** | Locus IDs, transcript flags, CDS qualification, sequence digests, read-through maps | Define protein-group counting units and test translation, nesting, and `Unsafe` 9-mer containment. |
| **[GTEx v11][gtex]** | Individual site TPM, donor/library IDs, donor age brackets, QC annotations | Non-reproductive sites contribute the within-site linear donor P95 (after multiplex-bleed removal). Reproductive sites (`XX` `20–49` stratified in female `HostContext`) qualify `RA`. |
| **[HPA bulk tissue and brain][hpa]** (incl. GTEx via HPA) | Individual tissue biopsies, tissue/brain-region means, consensus nTPM, anatomical mappings | Native TPM enters the healthy reference (within-tissue biopsy P95 where available) or `RA`-qualifying reproductive samples. Consensus nTPM runs its own normal gate. |
| **[HPA sorted blood][hpa], [DICE][dice] and [Monaco][monaco]** | Sorted immune populations, donor TPM, ranked values, published means, immune nTPM | HPA donor P95 and DICE single-locus P95 enter native comparison; DICE multi-locus groups use the conservative sum of member maxima; Monaco retains the published mean. |
| **[HPA single-cell clusters and normal IHC][hpa]** | Cell-type nTPM, staining grades, antibody IDs, reliability scores | Screen normal cell clusters and reliable positive protein findings; matched negative IHC can raise RNA ceilings. |
| **[CELLxGENE Census][census] and [Siletti brain][siletti]** | Versioned H5AD studies, donor IDs, cell types, molecule counts | Grade sparse normal-cell expression by donor penetration, independent study replication, nuclear spillover geometry, and locus mapping risk. |
| **[Collin cornea and conjunctiva][collin]** | Adult, developmental, and disease ocular cell counts with donor metadata | Dedicated adult corneal normal gate in counts per 10,000 (CP10K) requiring `≥10` multi-UMI cells. |
| **[Specialized anatomy and chemosensory receptors][home]** | Adult bone & olfactory panels, monogenic GPCR screen (`OR*`/`TAS1R*`/`TAS2R*`/`VN1R*`), developmental dental/skeletal atlases | Exclude ceiling-violating adult home genes as `Unsafe` and hold unscreened sub-niches and monogenic sensory GPCRs out of `CA`/`CTA`. |
| **[Adult follicles][follicles] and embryos ([Petropoulos][petropoulos], [Tyser][tyser])** | Primordial-to-antral human oocyte/granulosa TPM (`GSE107746`) and preimplantation/CS7 (`n=1` embryo) lineage TPM | Quantify adult female germ-cell `HostContext` and developmental `RA` enrichment on native scales ([Molè][mole] UMI is curated literature follow-up only). |
| **[Tumor cohorts](#human-tumor-rna-sources)** | Per-sample matrices, sample/patient IDs, `≤2.5%` OR gDNA QC, homologous vs. ectopic cohort provenance | **135** *in vivo* cohorts qualify `CA` and populate `tumor_activation_mode`. |
| **[Curated papers and proteomics](cta-publication-sources.md) and [TCR trials](#retrospective-clinical-concordance-in-tcr-t-and-tcr-bispecific-trials)** | Nominated gene lists, normal counterevidence, **17** clinical `TCR-T`/`ImmTAC` benchmarks | Calibrate proxy safety ceilings and enforce isoform-scoped clinical organ clearance. |

</details>

### Human tumor RNA sources

The release uses 132 baseline cohorts and three further cohorts with verified linear TPM measurements (thymic carcinoma, basal cell carcinoma and cutaneous squamous cell carcinoma). The November 10 audit assessed 130 of the baseline cohorts. Several diagnostic subgroups share a parent study and can share patients. [Original coverage audit](audits/target-selection-20261110/rebuild/tumor-source-coverage.csv).

<details markdown="1">
<summary>Browse all 135 cohorts by upstream source</summary>

| Source | Study or accession | OncoRef cohorts |
| --- | --- | --- |
| BeatAML 1.0 | [BEATAML1.0-COHORT](https://portal.gdc.cancer.gov/projects/BEATAML1.0-COHORT) | LAML_APL, LAML_ELNadv, LAML_ELNfav, LAML_ELNint |
| CGCI Burkitt Lymphoma Genome Sequencing Project | [CGCI-BLGSP](https://portal.gdc.cancer.gov/projects/CGCI-BLGSP) | BL |
| CLL-map | [CLL-map](https://data.broadinstitute.org/cllmap/downloads.html) | CLL |
| GEO | [GSE100026](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100026) | CML |
| GEO | [GSE114922](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114922) | MDS |
| GEO | [GSE118014](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118014) | NET_PANCREAS |
| GEO | [GSE120328](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120328) · [PMID 30546079](https://pubmed.ncbi.nlm.nih.gov/30546079/) | HL |
| GEO | [GSE125285](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125285) · [PMID 33997165](https://pubmed.ncbi.nlm.nih.gov/33997165/) | BCC, cSCC |
| GEO | [GSE139682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139682) · [PMID 31792210](https://pubmed.ncbi.nlm.nih.gov/31792210/) | GBC |
| GEO | [GSE142334](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142334) · [PMID 33569544](https://pubmed.ncbi.nlm.nih.gov/33569544/) | FL |
| GEO | [GSE235092](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235092) | NEC_MERKEL |
| GEO | [GSE239531](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE239531) · [PMID 38272563](https://pubmed.ncbi.nlm.nih.gov/38272563/) | SARC_CHOR |
| GEO | [GSE241095](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE241095) · [PMID 37740179](https://pubmed.ncbi.nlm.nih.gov/37740179/) | SARC_KS |
| GEO | [GSE248751](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248751) · [PMID 38136296](https://pubmed.ncbi.nlm.nih.gov/38136296/) | SARC_CCS |
| GEO | [GSE270638](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270638) | MENINGIOMA |
| GEO | [GSE271664](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE271664) | MCL |
| GEO | [GSE283710](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283710) | MPN |
| GEO | [GSE294016](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294016) · [PMID 40506428](https://pubmed.ncbi.nlm.nih.gov/40506428/) | ACINIC, ADCC |
| GEO | [GSE299759](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299759) | SARC_CHON |
| GEO | [GSE328026](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE328026) · [PMID 42331846](https://pubmed.ncbi.nlm.nih.gov/42331846/) | SARC_PEC |
| GEO | [GSE75885](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75885) · [PMID 28278311](https://pubmed.ncbi.nlm.nih.gov/28278311/) | SARC_PLEOLPS |
| GEO | [GSE98894](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE98894) · [PMID 30013182](https://pubmed.ncbi.nlm.nih.gov/30013182/) | NET_MIDGUT, NET_RECTAL |
| GEO (DR-metrics / Alcala LNEN) | [PMID 31431620](https://pubmed.ncbi.nlm.nih.gov/31431620/) · [PMID 33203751](https://pubmed.ncbi.nlm.nih.gov/33203751/) | NEC_LUNG_LARGECELL, NET_LUNG |
| MMRF CoMMpass | [MMRF-COMMPASS](https://portal.gdc.cancer.gov/projects/MMRF-COMMPASS) | MM |
| NCBI SRA Gene Feature counts | [PRJNA1083972](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1083972) · [PMID 41995777](https://pubmed.ncbi.nlm.nih.gov/41995777/) | SARC_MMNST |
| NCBI SRA Gene Feature counts | [PRJNA994918](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA994918) · [PMID 38898085](https://pubmed.ncbi.nlm.nih.gov/38898085/) | VSCC |
| OpenPBTA | [PMID 37492101](https://pubmed.ncbi.nlm.nih.gov/37492101/) | CRANIO |
| OpenPBTA | [PMID 37492101](https://pubmed.ncbi.nlm.nih.gov/37492101/) | DIPG |
| TARGET ALL | [TARGET-ALL-P1](https://portal.gdc.cancer.gov/projects/TARGET-ALL-P1) · [TARGET-ALL-P2](https://portal.gdc.cancer.gov/projects/TARGET-ALL-P2) · [TARGET-ALL-P3](https://portal.gdc.cancer.gov/projects/TARGET-ALL-P3) | B_ALL, T_ALL |
| TARGET Neuroblastoma | [TARGET-NBL](https://portal.gdc.cancer.gov/projects/TARGET-NBL) | NBL, NBL_MYCNamp, NBL_MYCNnonamp |
| TARGET Rhabdoid Tumor | [TARGET-RT](https://portal.gdc.cancer.gov/projects/TARGET-RT) | RT |
| TARGET Wilms Tumor | [TARGET-WT](https://portal.gdc.cancer.gov/projects/TARGET-WT) | WILMS |
| Treehouse | [GSE294351](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294351) | ATRT, HEPB, MBL, NPC, SARC_ANGIO, SARC_ASPS, SARC_DSRCT, SARC_EHE, SARC_EPITH, SARC_EWS, SARC_GIST, SARC_IFS, SARC_IMT, SARC_LGFMS, SARC_LMS, SARC_LPS_UNSPEC, SARC_MPNST, SARC_MYXFIB, SARC_OS, SARC_RMS_ARMS, SARC_RMS_ERMS, SARC_RMS_PRMS, SARC_RMS_SSRMS, SARC_SYN, SARC_UPS |
| Treehouse | [GSE294351](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294351) · [PMID 28617753](https://pubmed.ncbi.nlm.nih.gov/28617753/) | MBL_G3, MBL_G4, MBL_SHH, MBL_WNT |
| Treehouse | [GSE294353](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294353) | RB |
| Treehouse (TCGA samples) | [GSE294351](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294351) | ACC, BLCA, BRCA, CESC, CHOL, COAD, DLBC, ESCA, HNSC, KICH, KIRC, KIRP, LAML, LIHC, LUAD, LUSC, MESO, OV, PAAD, PCPG, PRAD, READ, SKCM, STAD, TGCT, THCA, UCEC, UCS, UVM |
| Treehouse (TCGA samples) | [GSE294351](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294351) | GBM, LGG |
| Treehouse (TCGA-BRCA) x cBioPortal PAM50 | [PMID 29625050](https://pubmed.ncbi.nlm.nih.gov/29625050/) | BRCA_Basal, BRCA_HER2, BRCA_LumA, BRCA_LumB, BRCA_Normal |
| Treehouse (TCGA-BRCA) x cBioPortal receptor status | [PMID 23000897](https://pubmed.ncbi.nlm.nih.gov/23000897/) | BRCA_TNBC |
| Treehouse (TCGA-COAD/READ) x cBioPortal MSIsensor | [PMID 26028255](https://pubmed.ncbi.nlm.nih.gov/26028255/) | COAD_MSI, COAD_MSS, READ_MSI, READ_MSS |
| Treehouse (TCGA-HNSC) x cBioPortal HPV | [PMID 27568064](https://pubmed.ncbi.nlm.nih.gov/27568064/) | HNSC_HPVneg, HNSC_HPVpos |
| Treehouse (TCGA-LUAD) x cBioPortal mutation calls | [PMID 25079552](https://pubmed.ncbi.nlm.nih.gov/25079552/) | LUAD_EGFR, LUAD_KRAS, LUAD_STK11 |
| Treehouse (TCGA-SARC) x GDC primary diagnosis | [PMID 24071852](https://pubmed.ncbi.nlm.nih.gov/24071852/) | SARC_DDLPS, SARC_WDLPS |
| Treehouse (TCGA-STAD) x cBioPortal molecular subtype | [PMID 25079317](https://pubmed.ncbi.nlm.nih.gov/25079317/) | STAD_CIN, STAD_EBV, STAD_GS, STAD_MSI |
| Treehouse (TCGA-THYM) x cBioPortal WHO histology | [PMID 29444460](https://pubmed.ncbi.nlm.nih.gov/29444460/) · [PMID 29395863](https://pubmed.ncbi.nlm.nih.gov/29395863/) | THYM, THYMCA |
| Treehouse (TCGA-UCEC) x cBioPortal molecular subtype | [PMID 23636398](https://pubmed.ncbi.nlm.nih.gov/23636398/) | UCEC_CNH, UCEC_CNL, UCEC_MSI, UCEC_POLE |
| University of Cologne | [PMID 26168399](https://pubmed.ncbi.nlm.nih.gov/26168399/) | SCLC, SCLC_ASCL1, SCLC_NEUROD1, SCLC_POU2F3, SCLC_YAP1 |

</details>

### Versioned source files

The download links identify the exact inputs in the inventory, including processed OncoRef tables. The tumor cohort index above links to the originating studies. [Download inventory with versions and SHA-256 checksums](antigen-whitepaper/sources.csv).

<details markdown="1">
<summary>Browse 324 files by evidence type</summary>

| Evidence type | Versioned file |
| --- | --- |
| assay observations | [antigen-donor-evidence](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/antigen-evidence-review-20261118/donor-evidence.csv.gz) |
| assay observations | [antigen-hpa-assay-measurements](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/antigen-evidence-review-20261118/hpa-assay-measurements.csv.gz) |
| assay observations | [antigen-protein-staining](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/antigen-evidence-review-20261118/protein-staining.csv.gz) |
| assay observations | [antigen-widely-studied-contexts](https://raw.githubusercontent.com/pirl-unc/oncoref/0afb3a4bba389e200cad4187d6f37e785001934f/docs/audits/cta-selection-20261028/widely-studied-contexts.csv.gz) |
| cell atlas | [antigen-dataset-versions](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/normal-cell-atlas-20261110/dataset-versions.csv) |
| cell atlas | [antigen-panel](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/normal-cell-atlas-20261110/rare-cell/panel.csv) |
| cell atlas | [antigen-siletti-granule-gene-detection](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/normal-cell-atlas-20261110/siletti-granule-gene-detection.csv.gz) |
| cell atlas | [antigen-source-registry](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/normal-cell-atlas-20261110/source-registry.csv) |
| comparison or sample metadata | [antigen-gtex-library-qc](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/target-selection-20261110/rebuild/gtex-library-qc.csv.gz) |
| comparison or sample metadata | [antigen-immune-library-qc](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/target-selection-20261110/rebuild/normal-rna/immune-library-qc.csv) |
| comparison or sample metadata | [antigen-library-qc](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/target-selection-20261110/rebuild/library-qc.csv.gz) |
| comparison or sample metadata | [antigen-normal-comparison](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/docs/audits/target-selection-20261110/rebuild/normal-comparison.csv.gz) |
| comparison or sample metadata | [antigen-normal-library-qc](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/target-selection-20261110/rebuild/normal-library-qc.csv) |
| comparison or sample metadata | [antigen-reproductive-comparison](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/docs/audits/target-selection-20261110/rebuild/reproductive-comparison.csv.gz) |
| comparison or sample metadata | [antigen-tumor-samples](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/target-selection-20261110/rebuild/tumor-samples.csv.gz) |
| comparison or sample metadata | [antigen-tumor-source-coverage](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/docs/audits/target-selection-20261110/rebuild/tumor-source-coverage.csv) |
| comparison or sample metadata | [antigen-tumor-witnesses](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/docs/audits/target-selection-20261110/rebuild/tumor-witnesses.csv.gz) |
| curated data | [cta-literature-benchmarks.csv](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/cta-literature-benchmarks.csv) |
| curated data | [cta-publication-membership.csv](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/cta-publication-membership.csv) |
| curated data | [cta-publication-sources.csv](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/cta-publication-sources.csv) |
| curated data | [cta-trial-evidence.csv](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/cta-trial-evidence.csv) |
| curated data | [host-exposure.csv.gz](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/host-exposure.csv.gz) |
| curated data | [marcinkowski2019-ct83-expression.csv](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/marcinkowski2019-ct83-expression.csv) |
| curated data | [normal-cell-publication-evidence.csv](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/normal-cell-publication-evidence.csv) |
| curated data | [target-selection.csv.gz](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/target-selection.csv.gz) |
| curation input | [antigen-bulk-confirmation](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/normal-cell-atlas-20261110/rare-cell/bulk-confirmation.csv.gz) |
| curation input | [antigen-bulk-contexts](https://raw.githubusercontent.com/pirl-unc/oncoref/4a52f16362d30afafcfe2ee0543e7a5ef8de5074/docs/audits/cta-transcript-selection-20261108/inputs/frozen/bulk-contexts.csv.gz) |
| curation input | [antigen-cluster-contexts](https://raw.githubusercontent.com/pirl-unc/oncoref/4a52f16362d30afafcfe2ee0543e7a5ef8de5074/docs/audits/cta-transcript-selection-20261108/inputs/regrouped/group-normal/cluster-contexts.csv.gz) |
| curation input | [antigen-cohort-availability](https://raw.githubusercontent.com/pirl-unc/oncoref/4a52f16362d30afafcfe2ee0543e7a5ef8de5074/docs/audits/cta-expanded-funnel-20261027/tumor-union/cohort-availability.csv) |
| curation input | [antigen-cohort-availability](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/cta-selection-20261028/tumor-identity-repair/cohort-availability.csv) |
| curation input | [antigen-donor-populations](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/normal-cell-atlas-20261110/rare-cell/donor-populations.csv.gz) |
| curation input | [antigen-gtex_tissue_rna-row-decisions](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/cta-selection-20261028/alternative-evidence/gtex_tissue_rna-row-decisions.csv.gz) |
| curation input | [antigen-hpa-brain-anatomy](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/cta-selection-20261028/alternative-evidence/hpa-brain-anatomy.csv) |
| curation input | [antigen-hpa-protein-evidence](https://raw.githubusercontent.com/pirl-unc/oncoref/4a52f16362d30afafcfe2ee0543e7a5ef8de5074/docs/audits/cta-selection-20261028/hpa-protein-evidence.csv.gz) |
| curation input | [antigen-hpa_brain-row-decisions](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/cta-selection-20261028/alternative-evidence/hpa_brain-row-decisions.csv.gz) |
| curation input | [antigen-hpa_immune_cell-accepted-identities](https://raw.githubusercontent.com/pirl-unc/oncoref/4a52f16362d30afafcfe2ee0543e7a5ef8de5074/docs/audits/cta-selection-20261028/hpa_immune_cell-accepted-identities.csv.gz) |
| curation input | [antigen-hpa_immune_monaco-accepted-identities](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/cta-selection-20261028/hpa_immune_monaco-accepted-identities.csv.gz) |
| curation input | [antigen-hpa_rna_consensus-accepted-identities](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/cta-selection-20261028/hpa_rna_consensus-accepted-identities.csv.gz) |
| curation input | [antigen-hpa_single_cell_tissue-accepted-identities](https://raw.githubusercontent.com/pirl-unc/oncoref/4a52f16362d30afafcfe2ee0543e7a5ef8de5074/docs/audits/cta-selection-20261028/hpa_single_cell_tissue-accepted-identities.csv.gz) |
| curation input | [antigen-manifest-tumor-identity-repair](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/cta-selection-20261028/tumor-identity-repair/manifest.json) |
| curation input | [antigen-normal-bulk](https://raw.githubusercontent.com/pirl-unc/oncoref/4a52f16362d30afafcfe2ee0543e7a5ef8de5074/docs/audits/cta-selection-20261028/alternative-evidence/normal-bulk.csv.gz) |
| curation input | [antigen-normal-peak-evidence](https://raw.githubusercontent.com/pirl-unc/oncoref/4a52f16362d30afafcfe2ee0543e7a5ef8de5074/docs/audits/cta-selection-20261028/normal-peak-evidence.csv.gz) |
| curation input | [antigen-protein-group-classifications](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/cta-selection-20261028/protein-group-classifications.csv.gz) |
| curation input | [antigen-revised-tissue-gate-inputs](https://raw.githubusercontent.com/pirl-unc/oncoref/5d51482e8ac004eb82bb6239187f0a64cc3b58a3/docs/audits/target-selection-20261110/rebuild/revised-tissue-gate-inputs.json) |
| curation input | [antigen-revised-tissue-gates](https://raw.githubusercontent.com/pirl-unc/oncoref/4a52f16362d30afafcfe2ee0543e7a5ef8de5074/docs/audits/target-selection-20261110/rebuild/revised-tissue-gates.csv) |
| curation input | [antigen-sample-identity](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/cta-selection-20261028/tumor-identity-repair/sample-identity.csv.gz) |
| curation input | [antigen-selected-proteins](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/normal-cell-atlas-20261110/rare-cell/selected-proteins.csv.gz) |
| curation input | [antigen-threshold-sensitivity](https://raw.githubusercontent.com/pirl-unc/oncoref/b2eeede1847254212c4c11b207aa11386d2de8ca/docs/audits/normal-cell-atlas-20261110/rare-cell/threshold-sensitivity.csv) |
| curation input | [cancer-reference-expression-samples.csv.gz](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/cancer-reference-expression-samples.csv.gz) |
| curation input | [cancer-reference-sample-molecular-provenance.csv](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/cancer-reference-sample-molecular-provenance.csv) |
| curation input | [cta-ihc-compartments.csv](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/cta-ihc-compartments.csv) |
| curation input | [cta-literature-followup.json](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/cta-literature-followup.json) |
| curation input | [cta-literature.json.gz](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/cta-literature.json.gz) |
| curation input | [cta-selection-audit.json](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/cta-selection-audit.json) |
| curation input | [dice_b_cell_naive](https://dice-database.org/download/B_CELL_NAIVE_TPM.csv) |
| curation input | [dice_cd4_naive](https://dice-database.org/download/CD4_NAIVE_TPM.csv) |
| curation input | [dice_cd4_stim](https://dice-database.org/download/CD4_STIM_TPM.csv) |
| curation input | [dice_cd8_naive](https://dice-database.org/download/CD8_NAIVE_TPM.csv) |
| curation input | [dice_cd8_stim](https://dice-database.org/download/CD8_STIM_TPM.csv) |
| curation input | [dice_m2](https://dice-database.org/download/M2_TPM.csv) |
| curation input | [dice_monocytes](https://dice-database.org/download/MONOCYTES_TPM.csv) |
| curation input | [dice_nk](https://dice-database.org/download/NK_TPM.csv) |
| curation input | [dice_tfh](https://dice-database.org/download/TFH_TPM.csv) |
| curation input | [dice_th1](https://dice-database.org/download/TH1_TPM.csv) |
| curation input | [dice_th17](https://dice-database.org/download/TH17_TPM.csv) |
| curation input | [dice_th2](https://dice-database.org/download/TH2_TPM.csv) |
| curation input | [dice_thstar](https://dice-database.org/download/THSTAR_TPM.csv) |
| curation input | [dice_treg_mem](https://dice-database.org/download/TREG_MEM_TPM.csv) |
| curation input | [dice_treg_naive](https://dice-database.org/download/TREG_NAIVE_TPM.csv) |
| curation input | [gene-knowledge-updates.json](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/gene-knowledge-updates.json) |
| curation input | [gene-knowledge.json](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/gene-knowledge.json) |
| curation input | [gene-mapping-risk.csv.gz](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/gene-mapping-risk.csv.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_adipose_subcutaneous.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_adipose_visceral_omentum.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_adrenal_gland.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_artery_aorta.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_artery_coronary.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_artery_tibial.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_bladder.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_amygdala.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_anterior_cingulate_cortex_ba24.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_caudate_basal_ganglia.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_cerebellar_hemisphere.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_cerebellum.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_cortex.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_frontal_cortex_ba9.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_hippocampus.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_hypothalamus.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_nucleus_accumbens_basal_ganglia.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_putamen_basal_ganglia.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_spinal_cord_cervical_c-1.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_brain_substantia_nigra.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_breast_mammary_tissue.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_cervix_ectocervix.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_cervix_endocervix.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_colon_sigmoid.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_colon_transverse.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_esophagus_gastroesophageal_junction.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_esophagus_mucosa.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_esophagus_muscularis.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_fallopian_tube.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_heart_atrial_appendage.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_heart_left_ventricle.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_kidney_cortex.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_kidney_medulla.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_liver.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_lung.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_minor_salivary_gland.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_muscle_skeletal.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_nerve_tibial.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_ovary.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_pancreas.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_pituitary.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_prostate.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_skin_not_sun_exposed_suprapubic.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_skin_sun_exposed_lower_leg.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_small_intestine_terminal_ileum.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_spleen.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_stomach.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_testis.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_thyroid.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_uterus.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_vagina.gct.gz) |
| curation input | [gtex_individual_tissue_tpm](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/tpms-by-tissue/gene_tpm_adult_gtex_v11_whole_blood.gct.gz) |
| curation input | [gtex_tissue_rna](https://storage.googleapis.com/adult-gtex/bulk-gex/v11/rna-seq/GTEx_Analysis_2025-08-22_v11_RNASeQCv2.4.3_gene_median_tpm.gct.gz) |
| curation input | [hpa_immune_cell_samples](https://v23.proteinatlas.org/download/rna_immune_cell_sample.tsv.zip) |
| curation input | [hpa_immune_monaco](https://v23.proteinatlas.org/download/rna_immune_cell_monaco.tsv.zip) |
| curation input | [hpa_individual_tissue_tpm](https://v23.proteinatlas.org/download/transcript_rna_tissue.tsv.zip) |
| curation input | [hpa_normal_tissue](https://v23.proteinatlas.org/download/normal_tissue.tsv.zip) |
| curation input | [hpa_rna_consensus](https://v23.proteinatlas.org/download/rna_tissue_consensus.tsv.zip) |
| curation input | [hpa_single_cell_tissue](https://v23.proteinatlas.org/download/rna_single_cell_type_tissue.tsv.zip) |
| curation input | [normal-expression-literature.json](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/normal-expression-literature.json) |
| curation input | [normal-tissue-tier-updates.yaml](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/normal-tissue-tier-updates.yaml) |
| curation input | [normal-tissue-tiers.yaml](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/normal-tissue-tiers.yaml) |
| curation input | [nose-skin-reference.csv](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/nose-skin-reference.csv) |
| curation input | [petropoulos_embryonic_design](https://www.ebi.ac.uk/gxa/sc/experiment/E-MTAB-3929/download?fileType=experiment-design) |
| curation input | [petropoulos_embryonic_tpm](https://www.ebi.ac.uk/gxa/sc/experiment/E-MTAB-3929/download/zip?fileType=quantification-filtered) |
| curation input | [rare-cell-attribution-reviews.json](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/rare-cell-attribution-reviews.json) |
| curation input | [rare-cell-evidence.csv.gz](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/rare-cell-evidence.csv.gz) |
| curation input | [rare-cell-evidence.json](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/rare-cell-evidence.json) |
| curation input | [readthrough-loci.csv](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/readthrough-loci.csv) |
| curation input | [rna_brain_gtex](https://v23.proteinatlas.org/download/rna_brain_gtex.tsv.zip) |
| curation input | [rna_brain_hpa](https://v23.proteinatlas.org/download/rna_brain_hpa.tsv.zip) |
| curation input | [rna_tissue_gtex](https://v23.proteinatlas.org/download/rna_tissue_gtex.tsv.zip) |
| curation input | [rna_tissue_hpa](https://v23.proteinatlas.org/download/rna_tissue_hpa.tsv.zip) |
| curation input | [tissue-marker-panels.csv](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/tissue-marker-panels.csv) |
| curation input | [transcript-selection.csv.gz](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/transcript-selection.csv.gz) |
| curation input | [translation-qualification.csv.gz](https://raw.githubusercontent.com/pirl-unc/oncoref/113f3a900d8378545d901298edc76bf95bcf8adf/oncoref/data/translation-qualification.csv.gz) |
| curation input | [tyser_embryonic_design](https://www.ebi.ac.uk/gxa/sc/experiment/E-MTAB-9388/download?fileType=experiment-design) |
| curation input | [tyser_embryonic_tpm](https://www.ebi.ac.uk/gxa/sc/experiment/E-MTAB-9388/download/zip?fileType=quantification-filtered) |
| native assay or supplement | [cornea_collin_10pcw_counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155683/suppl/GSE155683_counts_10PCW.txt.gz) |
| native assay or supplement | [cornea_collin_12pcw_counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155683/suppl/GSE155683_counts_12PCW.txt.gz) |
| native assay or supplement | [cornea_collin_13pcw_counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155683/suppl/GSE155683_counts_13PCW.txt.gz) |
| native assay or supplement | [cornea_collin_14pcw_counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155683/suppl/GSE155683_counts_14PCW.txt.gz) |
| native assay or supplement | [cornea_collin_16pcw_counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155683/suppl/GSE155683_counts_16PCW.txt.gz) |
| native assay or supplement | [cornea_collin_17_18pcw_counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155683/suppl/GSE155683_counts_17_18PCW.txt.gz) |
| native assay or supplement | [cornea_collin_20_21pcw_counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155683/suppl/GSE155683_counts_20_21PCW.txt.gz) |
| native assay or supplement | [cornea_collin_additional1](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155683/suppl/GSE155683_additional1.csv.gz) |
| native assay or supplement | [cornea_collin_additional2](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155683/suppl/GSE155683_additional2.csv.gz) |
| native assay or supplement | [cornea_collin_additional3](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155683/suppl/GSE155683_additional3.csv.gz) |
| native assay or supplement | [cornea_collin_adult_counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155683/suppl/GSE155683_counts_adult_cornea.txt.gz) |
| native assay or supplement | [cornea_collin_adultcornea_cells](https://humancellatlas.s3.amazonaws.com/file/f001e7ffd9cce1dc584cf35241a4562bdcfcf6640159904609242f67eb028c78.sha256) |
| native assay or supplement | [cornea_collin_keratoconus_samples_cells](https://humancellatlas.s3.amazonaws.com/file/a7107fc8643ff0183ff14302b80e6661a472ec56f5ed7bdad88a154675709899.sha256) |
| native assay or supplement | [cornea_collin_limbal_dysplasia_cells](https://humancellatlas.s3.amazonaws.com/file/eb7cce4119a9569bfcc16a9d9a434250af3d417a724980556f915aa153f6c0a6.sha256) |
| native assay or supplement | [cornea_collin_lscs_cells](https://humancellatlas.s3.amazonaws.com/file/5b6a3511958d4794f653f8fa9197bcfe743fce2ca3b7d3e2706080ea9753d5a1.sha256) |
| native assay or supplement | [cornea_collin_meta_10pcw_cells](https://humancellatlas.s3.amazonaws.com/file/79ab18808df09f80c7030678d92a2adc0347fcbfd7fe4f4e6459dbfab7767c6c.sha256) |
| native assay or supplement | [cornea_collin_meta_12pcw_cells](https://humancellatlas.s3.amazonaws.com/file/2eb82aecde80296ca02e5db1994e71d9d6a4debf53900d069ea826ea87249038.sha256) |
| native assay or supplement | [cornea_collin_meta_13pcw_14pcw_cells](https://humancellatlas.s3.amazonaws.com/file/b8609249a64b6a3adb66a2e205c348bb11f15330dedd87481dc1c5b1a74f0ea6.sha256) |
| native assay or supplement | [cornea_collin_meta_16pcw_cells](https://humancellatlas.s3.amazonaws.com/file/17a81c9f6951c9dc5ee0d11b0bf93411c39145e2b41bbcbbe551a06b1c89fd1c.sha256) |
| native assay or supplement | [cornea_collin_meta_17pcw_18pcw_cells](https://humancellatlas.s3.amazonaws.com/file/b9d4cd201d2a71e607b89948db6d3cb927a5e7f54a7ea82d341a3aaf52833e24.sha256) |
| native assay or supplement | [cornea_collin_meta_20pcw_21pcw_cells](https://humancellatlas.s3.amazonaws.com/file/bb45dabd494507b16d9ef01ce35d1a6eef561d4d1ea058fd06280316ebf60f97.sha256) |
| native assay or supplement | [hpa_antibody_xml](https://v23.proteinatlas.org/download/proteinatlas.xml.gz) |
| native assay or supplement | [hpa_gene_summary](https://v23.proteinatlas.org/download/proteinatlas.tsv.zip) |
| native assay or supplement | [hpa_immune_cell](https://v23.proteinatlas.org/download/rna_immune_cell.tsv.zip) |
| native assay or supplement | [hpa_immune_schmiedel](https://v23.proteinatlas.org/download/rna_immune_cell_schmiedel.tsv.zip) |
| native assay or supplement | [hpa_single_cell_clusters](https://v23.proteinatlas.org/download/rna_single_cell_cluster_description.tsv.zip) |
| native assay or supplement | [human_fetal_dental_epithelium](https://raw.githubusercontent.com/Ruohola-Baker-lab/Tooth_sciRNAseq/24afeb18ff8028b9ebd8aee456b39704eb395bd6/sample_datasets/dental_epithelial_lineage_cds.rds) |
| native assay or supplement | [human_primary_osteoblast_markers](https://pmc-oa-opendata.s3.amazonaws.com/PMC8436943.1/aging-13-203452-s004.xlsx) |
| native assay or supplement | [human_skeletal_atlas_supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08189-z/MediaObjects/41586_2024_8189_MOESM4_ESM.zip) |
| native assay or supplement | [mole_embryo_barcodes](https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/sc_experiments/E-MTAB-8060/E-MTAB-8060.aggregated_filtered_counts.mtx_cols.gz) |
| native assay or supplement | [mole_embryo_counts](https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/sc_experiments/E-MTAB-8060/E-MTAB-8060.aggregated_filtered_counts.mtx.gz) |
| native assay or supplement | [mole_embryo_genes](https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/sc_experiments/E-MTAB-8060/E-MTAB-8060.aggregated_filtered_counts.mtx_rows.gz) |
| native assay or supplement | [mole_embryo_lineage_summary](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-021-23758-w/MediaObjects/41467_2021_23758_MOESM4_ESM.xlsx) |
| native assay or supplement | [mole_embryo_metadata](https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/sc_experiments/E-MTAB-8060/E-MTAB-8060.cell_metadata.tsv) |
| native assay or supplement | [olfactory_durante_supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-020-0587-9/MediaObjects/41593_2020_587_MOESM3_ESM.xlsx) |
| native assay or supplement | [olfactory_mssm_nuclei](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE317nnn/GSE317163/suppl/GSE317163_ent_cluster_rawcount.h5ad) |
| native assay or supplement | [olfactory_olender_receptors](https://static-content.springer.com/esm/art%3A10.1186%2Fs12864-016-2960-3/MediaObjects/12864_2016_2960_MOESM5_ESM.xlsx) |
| native assay or supplement | [olfactory_olender_transcriptome](https://static-content.springer.com/esm/art%3A10.1186%2Fs12864-016-2960-3/MediaObjects/12864_2016_2960_MOESM2_ESM.xlsx) |
| native assay or supplement | [olfactory_verbeurgt_copies](https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0096333.s004&type=supplementary) |
| native assay or supplement | [olfactory_verbeurgt_cq](https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0096333.s002&type=supplementary) |
| native assay or supplement | [rps4_expression_primers](https://pmc-oa-opendata.s3.amazonaws.com/PMC2884166.1/1471-2199-11-33-S1.XLS) |
| native assay or supplement | [rps4_tissue_panel](https://pmc-oa-opendata.s3.amazonaws.com/PMC2884166.1/1471-2199-11-33-S2.PDF) |
| tumor expression | [per-sample:ACC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/ACC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:ACINIC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/ACINIC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:ADCC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/ADCC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:ATRT](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/ATRT_per_sample_tpm.parquet) |
| tumor expression | [per-sample:BL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/BL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:BLCA](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/BLCA_per_sample_tpm.parquet) |
| tumor expression | [per-sample:BRCA](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/BRCA_per_sample_tpm.parquet) |
| tumor expression | [per-sample:BRCA_Basal](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/BRCA_Basal_per_sample_tpm.parquet) |
| tumor expression | [per-sample:BRCA_HER2](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/BRCA_HER2_per_sample_tpm.parquet) |
| tumor expression | [per-sample:BRCA_LumA](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/BRCA_LumA_per_sample_tpm.parquet) |
| tumor expression | [per-sample:BRCA_LumB](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/BRCA_LumB_per_sample_tpm.parquet) |
| tumor expression | [per-sample:BRCA_Normal](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/BRCA_Normal_per_sample_tpm.parquet) |
| tumor expression | [per-sample:BRCA_TNBC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.14/BRCA_TNBC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:B_ALL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/B_ALL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:CESC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/CESC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:CHOL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/CHOL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:CLL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/CLL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:CML](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/CML_per_sample_tpm.parquet) |
| tumor expression | [per-sample:COAD](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/COAD_per_sample_tpm.parquet) |
| tumor expression | [per-sample:COAD_MSI](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/COAD_MSI_per_sample_tpm.parquet) |
| tumor expression | [per-sample:COAD_MSS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/COAD_MSS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:CRANIO](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.11/CRANIO_per_sample_tpm.parquet) |
| tumor expression | [per-sample:DIPG](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.11/DIPG_per_sample_tpm.parquet) |
| tumor expression | [per-sample:DLBC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/DLBC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:ESCA](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/ESCA_per_sample_tpm.parquet) |
| tumor expression | [per-sample:FL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.16/FL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:GBC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/GBC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:GBM](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/GBM_per_sample_tpm.parquet) |
| tumor expression | [per-sample:HEPB](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/HEPB_per_sample_tpm.parquet) |
| tumor expression | [per-sample:HL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/HL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:HNSC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/HNSC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:HNSC_HPVneg](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/HNSC_HPVneg_per_sample_tpm.parquet) |
| tumor expression | [per-sample:HNSC_HPVpos](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/HNSC_HPVpos_per_sample_tpm.parquet) |
| tumor expression | [per-sample:KICH](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/KICH_per_sample_tpm.parquet) |
| tumor expression | [per-sample:KIRC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/KIRC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:KIRP](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/KIRP_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LAML](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LAML_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LAML_APL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LAML_APL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LAML_ELNadv](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LAML_ELNadv_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LAML_ELNfav](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LAML_ELNfav_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LAML_ELNint](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LAML_ELNint_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LGG](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LGG_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LIHC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LIHC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LUAD](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LUAD_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LUAD_EGFR](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LUAD_EGFR_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LUAD_KRAS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LUAD_KRAS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LUAD_STK11](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LUAD_STK11_per_sample_tpm.parquet) |
| tumor expression | [per-sample:LUSC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/LUSC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MBL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MBL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MBL_G3](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MBL_G3_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MBL_G4](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MBL_G4_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MBL_SHH](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MBL_SHH_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MBL_WNT](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MBL_WNT_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MCL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.16/MCL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MDS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MDS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MENINGIOMA](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.16/MENINGIOMA_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MESO](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MESO_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MM](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MM_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MPN](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.16/MPN_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NBL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NBL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NBL_MYCNamp](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NBL_MYCNamp_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NBL_MYCNnonamp](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NBL_MYCNnonamp_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NEC_LUNG_LARGECELL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NEC_LUNG_LARGECELL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NEC_MERKEL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.16/NEC_MERKEL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NET_LUNG](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NET_LUNG_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NET_MIDGUT](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NET_MIDGUT_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NET_PANCREAS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NET_PANCREAS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NET_RECTAL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NET_RECTAL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NPC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NPC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:OV](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/OV_per_sample_tpm.parquet) |
| tumor expression | [per-sample:PAAD](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/PAAD_per_sample_tpm.parquet) |
| tumor expression | [per-sample:PCPG](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/PCPG_per_sample_tpm.parquet) |
| tumor expression | [per-sample:PRAD](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/PRAD_per_sample_tpm.parquet) |
| tumor expression | [per-sample:RB](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/RB_per_sample_tpm.parquet) |
| tumor expression | [per-sample:READ](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/READ_per_sample_tpm.parquet) |
| tumor expression | [per-sample:READ_MSI](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/READ_MSI_per_sample_tpm.parquet) |
| tumor expression | [per-sample:READ_MSS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/READ_MSS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:RT](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/RT_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_ANGIO](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_ANGIO_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_ASPS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_ASPS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_CCS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.16/SARC_CCS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_CHON](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.16/SARC_CHON_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_CHOR](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.16/SARC_CHOR_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_DDLPS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_DDLPS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_DSRCT](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_DSRCT_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_EHE](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_EHE_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_EPITH](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_EPITH_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_EWS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_EWS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_GIST](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_GIST_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_IFS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_IFS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_IMT](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_IMT_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_KS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_KS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_LGFMS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_LGFMS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_LMS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_LMS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_LPS_UNSPEC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_LPS_UNSPEC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_MMNST](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_MMNST_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_MPNST](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_MPNST_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_MYXFIB](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_MYXFIB_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_OS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_OS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_PEC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_PEC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_PLEOLPS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_PLEOLPS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_RMS_ARMS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_RMS_ARMS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_RMS_ERMS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_RMS_ERMS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_RMS_PRMS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_RMS_PRMS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_RMS_SSRMS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_RMS_SSRMS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_SYN](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_SYN_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_UPS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_UPS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_WDLPS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_WDLPS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SCLC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SCLC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SCLC_ASCL1](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SCLC_ASCL1_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SCLC_NEUROD1](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SCLC_NEUROD1_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SCLC_POU2F3](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SCLC_POU2F3_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SCLC_YAP1](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SCLC_YAP1_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SKCM](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SKCM_per_sample_tpm.parquet) |
| tumor expression | [per-sample:STAD](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/STAD_per_sample_tpm.parquet) |
| tumor expression | [per-sample:STAD_CIN](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/STAD_CIN_per_sample_tpm.parquet) |
| tumor expression | [per-sample:STAD_EBV](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/STAD_EBV_per_sample_tpm.parquet) |
| tumor expression | [per-sample:STAD_GS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/STAD_GS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:STAD_MSI](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/STAD_MSI_per_sample_tpm.parquet) |
| tumor expression | [per-sample:TGCT](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/TGCT_per_sample_tpm.parquet) |
| tumor expression | [per-sample:THCA](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/THCA_per_sample_tpm.parquet) |
| tumor expression | [per-sample:THYM](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/THYM_per_sample_tpm.parquet) |
| tumor expression | [per-sample:T_ALL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/T_ALL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:UCEC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/UCEC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:UCEC_CNH](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/UCEC_CNH_per_sample_tpm.parquet) |
| tumor expression | [per-sample:UCEC_CNL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/UCEC_CNL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:UCEC_MSI](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/UCEC_MSI_per_sample_tpm.parquet) |
| tumor expression | [per-sample:UCEC_POLE](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/UCEC_POLE_per_sample_tpm.parquet) |
| tumor expression | [per-sample:UCS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/UCS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:UVM](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/UVM_per_sample_tpm.parquet) |
| tumor expression | [per-sample:VSCC](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.12/VSCC_per_sample_tpm.parquet) |
| tumor expression | [per-sample:WILMS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/WILMS_per_sample_tpm.parquet) |

</details>

## Reproducing the catalog and downloads

Every external reference file and per-sample tumor matrix required for a clean rebuild (policy `oncoref.target-selection.2026-12-08.2`) is SHA-256-pinned and fetched through OncoRef's uniform CLI (no out-of-band downloads or machine-local paths):

```sh
# 1. Fetch and verify all pinned reference datasets (add --include-tumors for all 135 tumor cohorts)
python -m oncoref.curation fetch --include-tumors

# 2. Rebuild the full curation graph (catalog, host exposure, figures, reports, whitepaper)
python -m oncoref.curation build

# 3. Verify every tracked implementation file, catalog table, whitepaper, and preprint artifact byte-for-byte
python -m oncoref.curation check
python scripts/render_antigen_whitepaper.py --check
python scripts/build_antigen_preprint.py --check
```

### Developmental, germline, placental, safety-niche, and translated ncORF extensions

All **27** extended developmental, placental, germline, accessory-tract, and protected safety-niche atlases across human (`9606`), dog (`9615`), and mouse (`10090`) are SHA-256-pinned in `oncoref/data/developmental-sources.json`, fetched uniformly through `datacache` (`oncoref.developmental.ensure_source`), and exposed as full-gene native-unit matrices (`load_source_expression`) with bidirectional gene mapping (`resolve_gene_queries`) and canonical gene-summing protein-group rollup (`rollup_to_protein_groups`), strictly separating full-length `TPM` from 3'-end `UMI-CPM`:

- **Tri-species germline, embryonic & placental coverage (`24` developmental/reproductive sources):** Resolves bulk-testis protamine dilution via sorted adult spermatogenesis (`GSE106487` Smart-seq2 TPM across 9 fertile donors; `GSE142585` Drop-seq UMI-CPM; `GSE109033` mouse 10x testis) and fetal primordial germ cells (`GSE86146` W4–W26 TPM); completes tri-species placental and trophoblast coverage (`GSE247382` first-trimester CVS & term placenta TPM; `GSE89497` W8/W24 trophoblast Smart-seq2 TPM; `GSE152248` mouse E9.5–E14.5 trophoblast snRNA; `GSE126031` healthy canine mid-gestation/prepartum placenta); captures adult human ovarian folliculogenesis (`GSE107746`, 128 QC-passing oocyte/granulosa libraries under `≤2.5%` OR-share gDNA QC and `<5%` 31-mer paralog/chrY guards) and adult proximal epididymis (`GSE148963`, 5,299 QC cells, 3 donors); and extends mammalian embryogenesis through mouse preimplantation ZGA (`GSE66582`) and gastrulation (`E-MTAB-6967`, 116,312 cells across 37 lineages) plus healthy canine embryonic gonads (`GSE92283`) and prenatal brain (`GSE347336`). Together these promoted **13** human `CA only → CTA` targets (`PRDM9`, `LIPJ`, `PKDREJ`, `DCAF8L1` via adult spermatogenesis; `ZNF705D`, `PGAM4`, `PRR23C`, `RBMY1E`, `RBMY1B`, `PRR20A/B/C/D/E`, `FAM90A7` via preimplantation ZGA; `AMELX`, `HOXB1` via fetal organogenesis/tooth UMI-CPM), lifting human CTAs from `322 → 335` (`CA only` `53 → 40`).
- **Composite biological-origin CTA sub-categories (`G`, `Dev`, `Pl`, `O`):** Every human CTA and RA carries non-disjoint biological-origin tags distinguishing germline (`G`), embryo/fetal (`Dev`), placenta (`Pl`), and adult sex-accessory organs (`O`)—partitioning the **335** human CTAs into `CTA-G` (`114`), `CTA-G+Dev` (`91`), `CTA-Dev` (`66`), `CTA-G+O` (`36`), `CTA-G+Dev+O` (`7`), `CTA-G+Dev+Pl` (`5`), `CTA-Dev+O` (`4`), `CTA-O` (`4`), `CTA-G+Pl` (`4`), and `CTA-Dev+Pl` (`4`), alongside `top_normal_tissues_within_20pct` and `top_sex_tissues_within_20pct` (`oncoref.antigens.annotate_antigens`).
- **Protected sensory, neuroendocrine & pediatric safety-niche screens (`3` managed safety niches — never promoting into `RA`):**
  - *Developing tooth enamel & postnatal pediatric thymus:* `AMELX` (`92,557 UMI-CPM` in fetal tooth ameloblasts, `alghadeer_GSE184749`) carries an explicit `pediatric_caution=True` flag for pediatric oncology safety, whereas screening **72,278** postnatal pediatric thymus cells across 5 pediatric donors (`GSE144870`, Lavaert et al. 2020 *Immunity*) empirically clears **0/549** human target candidates (`≥10× H₀` and `≥5%` cells in `≥2` donors).
  - *Inner-ear vestibular hair cells (`GSE213796`) & developing pituitary (`GSE142653`):* Screening primary fetal W7.5/W9.2 and adult vestibular inner-ear scRNA-seq flags **5** candidate targets (`CCDC195`, `C1orf232`, `CTXND2`, `ADAD1`, `CIMIP4`; plus `DBX1` brainstem/spinal-cord developmental niche = **6** total `niche_caution=True` proteins) with empirical hair-cell `UMI-CPM` measurements. Because `GSE213796` contains only `n = 1` adult vestibular specimen (below OncoRef's `≥2` independent adult donor gate for hard `Unsafe` exclusion), these targets are surfaced explicitly via `niche_caution` rather than promoted to hard `Unsafe`, while primary fetal pituitary (`GSE142653`, 21 embryos) confirms adult normal screening already clears pituitary endocrine lineage genes.
- **Translated non-canonical ORFs (`uORFs`/`uoORFs`/`dORFs`/`intORFs`/`lncORFs`) via `oncoref.ncorf` + `orfdata` (`NCORF_TE_CONTRACT_ID`):** Empirically translated Ribo-seq + MS non-canonical ORFs from `orfdata` are kept strictly separate from canonical Ensembl PEGs while supporting two workflows: *(1)* `ncorf.score_ncorf_candidates()` scores translated uORFs/ncORFs hosted on clean OncoRef targets (e.g., `MAGEA2/B` uORF, `VRTN` uORF/uoORF, `CER1` intORF) with host expression, somatic ncORF k-mer uniqueness, and explicit `NCORF_TE_CONTRACT_ID` tumor-vs-normal translational-efficiency (`TE`) gate auditing; and *(2)* opt-in somatic ncORF self-proteome subtraction (`PeptideIndex.with_somatic_ncorfs()`, `antigens.subtract(..., include_somatic_ncorfs=True)`) appends somatic `Unsafe|Other` translated uORFs/dORFs/ncORFs to the forbidden background, catching hidden non-canonical 9-mer collisions invisible to canonical CDS subtraction (e.g., `BTN1A1` vs. `BTN3A2` dORF and `ZNF479`/`ZNF560`/`ZNF679` vs. somatic `ZNF` uORFs).

### Limitations

Cross-cohort tumor matrices come from distinct studies and processing pipelines; OncoRef enforces nonnegative comparable TPM and `≤2.5%` olfactory-receptor gDNA library QC rather than cross-study batch correction. Segregated pure malignant human cancer cell lines (`1,037` HPA v23 / DepMap 24Q4 lines in `human.cell_lines()`, never granting `CA`/`CTA` on their own) corroborate **`122/257` (`47.5%`)** of replicated human CTAs at `≥10× H₀` versus **`6/78` (`7.7%`)** of single-sample CTAs; cell-line-silent bulk tumor peaks still require tumor `scRNA-seq`, `IHC`, or `RNAscope` confirmation to exclude infiltrating normal stromal or immune cells. Under AA20 canonical-isoform qualification, `529` zero-sequence human protein groups (including selenoproteins and non-AUG initiations) remain blocked from admission pending full AA21 bipartite isoform modeling. In rare-cell atlases, count matrices cannot separate paralog cross-mapping from genuine sparse transcription without read-level realignment or locus-specific assays (as in *CTAG2*), and while known consortium collections and integrated-atlas donor overlaps are deduplicated, undocumented donor reuse across unrelated public studies cannot be ruled out. Single-sample RNA peaks do not measure intratumoral clonality, translated protein abundance, peptide–MHC presentation, or receptor-specific structural mimicry (such as *MAGEA3* `a3a → TTN`).

### Reference and download index

| Resource | Contents |
|---|---|
| [Interactive antigen explorer](antigen-explorer.html) | Multi-species interactive browser across human, dog, and mouse with physiological sex presets, ectopic/replication toggles, and CSV export |
| [Readable Antigen Preprint (`preprint/index.md` & PDF)](preprint/index.md) | Concise, narrative manuscript covering selection rules, flagship CTAs, literature near-CTAs, clinical TCR-T safety & ORR, population burden vs. TMB/ICI, and comparative species summary ([surface topology CSV](preprint/tables/candidate-surface-topology.csv)) |
| [66-protein `CA only` functional review](audits/ca-only-functional-review-20261127/index.md) | Primary-literature molecular biology and adult human micro-niche resolution across all 66 baseline `CA only` proteins (`7 → Unsafe`, `6 → Other:Review`, `53` retained) |
| [Canine, murine & ortholog appendices (Appendices H–J)](#appendix-h-canine-9615-parameterization-spontaneous-cohorts-cell-lines-and-nomination-ledger) | Full dog (`9615`) and mouse (`10090`) dataset bindings, *in vivo* cohorts, pure cell-line panels (`1,037` human / `19` dog / `7` mouse), and `594`-family ortholog ledger |
| [Near-CTA literature forensic audit (`near-cta-literature-audit.csv`)](antigen-whitepaper/near-cta-literature-audit.csv) | Assay-by-assay somatic evidence, modality notes, and `hitlist` MHC-IP MS audit for 13 iconic literature near-CTAs ([Appendix G](#appendix-g-forensic-audit-of-popular-literature-near-ctas-counterfactual-thresholds-and-mhc-ip-ms-complementarity)) |
| [Summary figures and distributions](audits/target-selection-20261110/rebuild/summary.md) | Threshold heatmaps, scale distributions, rare-cell plots, and stage breakdowns |
| [Classification rules](target-selection.md) · [Build guide](curation.md) | Policy contract, CLI commands, and reproducible build instructions |
| [Tissue injury hierarchy](tissue-hierarchy.md) · [Tissue tiers](tissue-tiers.md) · [Patient-specific filtering](host-selection.md) | Cited adult organ and cell-type injury assessments and patient-profile filtering |
| [Sequence API and peptide subtraction](antigen-sequences.md) · [Data download API](antigen-data.md) | Ensembl 115 reference translations, k-mer subtraction, and programmatic dataset retrieval |
| [Registered file inventory (`sources.csv`)](antigen-whitepaper/sources.csv) | All **324** pinned source files, catalog selectors, and SHA-256 digests |
| [Studied CTA dispositions (`studied-proteins.csv`)](antigen-whitepaper/studied-proteins.csv) | Full measurements and exclusion reasons for all **2,238** published or clinical anchor proteins |
| [Candidate tumor rankings (`tumor-ranks.csv`)](antigen-whitepaper/tumor-ranks.csv) | Peak tumor TPM, folds, cohort/sample IDs, and patient counts for all **549** candidates |
| [Curated literature sources (`literature-sources.csv`)](audits/target-selection-20261110/rebuild/summary/literature-sources.csv) | Disposition counts across all **149** catalog-mapped papers grouped by antigen class |
| [Clinical TCR gold-standard benchmark (`clinical-tcr-gold-standard.csv`)](antigen-whitepaper/clinical-tcr-gold-standard.csv) | Potency-proven human `TCR-T` and `ImmTAC` target, response, and clinical toxicity curation (**17** regimens) evaluated against OncoRef's safety proxies |
| [Sex-restricted antigens (`sex-restricted-antigens.csv`)](antigen-whitepaper/sex-restricted-antigens.csv) | Disjoint 4-way `RA-M`/`CTA-M`, `RA-F`/`CTA-F`, `RA-P`/`CTA-P`, and `RA-MF`/`CTA-MF` calls across all **509** human RAs with organ TPMs |
| [Female-lineage CTA audit (`female-lineage-audit.csv`)](antigen-whitepaper/female-lineage-audit.csv) | Gene-by-gene disposition, BRCA/`TNBC`/OV/UCEC/UCS/CESC tumor peaks, and gating normal/male measurements across **159** canonical mammary, oocyte, meiotic, Müllerian, and placental genes |
| [Cross-species CTA orthologs (`cross-species-orthologs.csv`)](antigen-whitepaper/cross-species-orthologs.csv) | Ortholog mapping and native catalog calls across **594** mammalian CTA families in human (`9606`), dog (`9615`), and mouse (`10090`) |
| [Normal RNA coverage](audits/target-selection-20261110/rebuild/normal-rna/index.md) · [Tumor coverage ledger](audits/target-selection-20261110/rebuild/tumor-source-coverage.csv) · [Literature adjudication](audits/target-selection-20261110/rebuild/literature.md) | Audit ledgers for healthy panels, tumor cohorts, and literature reviews |

## Appendices

- [Appendix A. CTAG2 and the rare-cell review gate](#appendix-a-ctag2-and-the-rare-cell-review-gate)
- [Appendix B. TRIM49 and a pending retinal adjudication](#appendix-b-trim49-and-a-pending-retinal-adjudication)
- [Appendix C. Clinical regimens and receptor-specific outcomes](#appendix-c-clinical-regimens-and-receptor-specific-outcomes)
- [Appendix D. Tumor lineage, assay attribution and anatomical coverage](#appendix-d-tumor-lineage-assay-attribution-and-anatomical-coverage)
- [Appendix E. Mammary, ovarian and placental lineages](#appendix-e-mammary-ovarian-and-placental-lineages)
- [Appendix F. Protein rankings and literature anchors](#appendix-f-protein-rankings-and-literature-anchors)
- [Appendix G. Forensic audit of popular literature near-CTAs, counterfactual thresholds, and MHC-IP MS complementarity](#appendix-g-forensic-audit-of-popular-literature-near-ctas-counterfactual-thresholds-and-mhc-ip-ms-complementarity)
- [Appendix H. Canine (`9615`) parameterization, spontaneous cohorts, cell lines, and nomination ledger](#appendix-h-canine-9615-parameterization-spontaneous-cohorts-cell-lines-and-nomination-ledger)
- [Appendix I. Murine (`10090`) parameterization, *in vivo* cohorts, cell lines, and `P1A` audit](#appendix-i-murine-10090-parameterization-in-vivo-cohorts-cell-lines-and-p1a-audit)
- [Appendix J. Human malignant cancer cell-line purity panel and cross-species CTA orthology](#appendix-j-human-malignant-cancer-cell-line-purity-panel-and-cross-species-cta-orthology)

## Appendix A. CTAG2 and the rare-cell review gate

**[*CTAG2*](antigen-explorer.html?gene=CTAG2) is released as `CTA`.** CTAG2 (LAGE-1, `ENSG00000126890`) qualifies on both tumor and reproductive expression. Its classification depends on how the policy handles replicated RNA signals in normal lung and brain. A replay that withholds either of two adjudications leaves the group in `Other:Review`. These are counterfactual runs of the same policy. CTAG2 has no pending category change in this release. [Released measurements](antigen-whitepaper/tumor-ranks.csv) · [Four-run replay](antigen-whitepaper/ctag2-decision-replay.csv).

### How far above threshold is CTAG2?

The limiting healthy reference is **6.92 TPM** in **urinary bladder**, which sets the 10× threshold at **69.25 TPM** using unrounded measurements. Testis reaches **101.92 TPM (14.72×)**. The strongest tumor sample is ovarian carcinoma at **604.33 TPM (87.27×)**. Across **47 cancer types**, **407 tumor samples** and **375 known independent patients** cross the threshold. The ovarian peak is one observation within that broader support. [Tumor ranking and sample identifier](antigen-whitepaper/tumor-ranks.csv).

### Why the normal-cell signal matters

The donor-resolved review found repeated signals in two organs. The fraction in the table is for the strongest donor in each population. It measures detection within sampled cells.

| Organ | Strongest population | Independent studies | Donor IDs with signal (linked where known) | Cells with ≥2 molecules in top donor | Grading |
| --- | --- | --- | --- | --- | --- |
| lung | pulmonary alveolar type 2 cell | 2 | 3 | 166/3,865 (4.29%) | unresolved |
| brain | L5 extratelencephalic projecting glutamatergic cortical neuron | 2 | 2 | 70/2,201 (3.18%) | unresolved |

The strongest lung finding is in alveolar type 2 cells. The brain finding comes from single-nucleus measurements. At Xq28, CTAG2 shares **50.9%** of the transcript 31-mers assessed in the locus review with close relatives, including CTAG1A/B. Shared sequence and overlapping transcription limit assignment of a sparse nuclear signal to CTAG2. The percentage describes sequence overlap. It does not quantify the fraction of neuronal reads attributable to any one gene. The policy accepts a locus-attribution review for brain and a separate product-specific review for lung. The underlying atlas findings retain their original unresolved grades. [Donor-level findings](audits/normal-cell-atlas-20261110/rare-cell/findings.csv) · [Locus and organ adjudications](audits/clinical-organ-clearance-20261123/index.md).

### Which inputs change the call?

Each run used the same 19,893 protein groups, expression data, thresholds and other adjudications. We independently withheld the CTAG2 lete-cel ledger entry and the CTAG2 Xq28 attribution record, leaving the NY-ESO-1 entry and the TBI-1301 control in place. The policy releases the rare-cell hold only when both the attribution and a cleared CTAG2 entry covering lung are present.

| CTAG2 lete-cel entry | Xq28 attribution | CTAG2 classification | Other groups changed |
| --- | --- | --- | --- |
| Included | Included | CTA | 0 |
| Included | Withheld | Other:Review | 0 |
| Withheld | Included | Other:Review | 0 |
| Withheld | Withheld | Other:Review | 0 |

The release depends on two judgments with different evidence. With both records present, the released classification reproduces exactly. With either or both records withheld, only CTAG2 changes among the 19,893 groups. The separate product-level replay also retained NY-ESO-1 when lete-cel evidence was withheld. [Four-run data](antigen-whitepaper/ctag2-decision-replay.csv) · [Product-level replay](antigen-whitepaper/clinical-clearance-ablation.csv).

### What the clinical record can establish

| Evidence | Finding and scope |
|---|---|
| **Lete-cel and the shared antigen** | The myxoid/round-cell liposarcoma pilot treated 20 patients selected for NY-ESO-1 expression. Two of ten and four of ten responded in the two cohorts. Because lete-cel recognizes an epitope shared with LAGE-1a, a response does not identify which gene supplied the presented antigen. The ledger credits lung and urinary bladder for this product and epitope on the basis of the clinical review. [Primary pilot report](https://doi.org/10.1200/JCO-24-01466) · [Organ-clearance ledger](audits/clinical-organ-clearance-20261123/index.md). |
| **Isoforms** | The clearance applies to LAGE-1a (`ENST00000369585`). LAGE-1b (`ENST00000247306`) lacks the clinically recognized epitope and remains unverified. The released CTA label counts one protein group. [Isoform review](audits/clinical-organ-clearance-20261123/index.md). |
| **Lung and a second receptor** | The TBI-1301 phase I study reported grade 3 lung injury. Its mechanism remained unresolved. The catalog keeps that product’s entry blocked and gives it no credit toward the lete-cel clearance. [Primary TBI-1301 report](https://pubmed.ncbi.nlm.nih.gov/35768164/). |
| **Heart and brain** | Heart RNA and cardiomyocyte immunostaining disagree. The lete-cel pilot also reported a potentially treatment-related cardiac arrest on day 161 after progression, with hypotension, renal insufficiency and intervening treatment. Causation remains unresolved. Neither heart nor brain carries clinical organ clearance. [Primary pilot report](https://doi.org/10.1200/JCO-24-01466) · [Cardiac evidence review](audits/ctag2-heart-evidence.md). |

The key uncertainty is whether the observed signals reflect CTAG2-specific protein or peptide presentation in the implicated normal cells. A locus-resolved, isoform-specific observation in those cells would bear directly on that uncertainty. Withholding evidence in a replay tests dependence on an assumption. It provides no independent estimate of toxicity risk for a future regimen.

## Appendix B. TRIM49 and a pending retinal adjudication

**[*TRIM49*](antigen-explorer.html?gene=TRIM49) is released as `CTA`. Reviewers proposed `Unsafe` on 2026-11-29.** TRIM49 illustrates how new evidence enters the catalog before a policy revision. The proposal is attached to its exact protein group, `TRIM49 (ENSG00000168930)`. Related TRIM49-family genes have separate records. [Pending reviews in the explorer](antigen-explorer.html#pending) · [Dated adjudication](audits/cta-nomination-adjudications-20261129/index.md).

Yi and colleagues localized TRIM49 protein to the retinal pigment epithelium (RPE) in human retina. They also found homozygous TRIM49 variants in two unrelated people with retinitis pigmentosa and reported impaired autophagy and photoreceptor outer-segment handling in RPE cell models. For the catalog, localization in a healthy human sensory tissue matters directly. The genetics and cell biology help explain why loss of function there could matter. [Primary TRIM49 study, especially Fig. 3](https://doi.org/10.1002/advs.202512305).

These observations support the proposed normal-tissue exclusion. The study did not measure receptor-specific toxicity or the abundance of a particular peptide–HLA complex in an intact human eye. The dated proposal and its rationale appear alongside the current CTA label until a versioned decision changes it. [Adjudication records](audits/cta-nomination-adjudications-20261129/adjudications.csv).

## Appendix C. Clinical regimens and receptor-specific outcomes

Healthy-tissue bulk `TPM`, single-cell `nTPM`, immunohistochemistry, donor-resolved rare-cell `UMI` counts, and `1-mismatch` peptide-overlap screens are **mechanistic proxies**—not direct measurements of human T-cell toxicity. The empirical gold standard for intracellular target safety is **human clinical experience with peptide–MHC-directed T-cell receptors (`TCR-T` and soluble `ImmTAC` bispecifics) targeting endogenous self-encoded proteins in trials that achieved objective anti-tumor responses (`ORR > 0%`)**. Requiring confirmed clinical tumor regression (or fulminant *in vivo* target-cell cytolysis) is essential: when a trial sees `0% ORR` (`IMA202` against *MAGEA1*, `0/16` responses), the absence of healthy-organ injury cannot prove the target tissue is antigen-negative, because receptor avidity, cell dose, or engraftment may simply have been insufficient to lyse antigen-bearing cells (`oncoref.tcr_trials.gold_standard`, `oncoref tcr-trials --table benchmark`).

Across **17** curated endogenous-protein clinical `TCR-T` / `ImmTAC` benchmark entries (**15** potency-proven regimens plus **2** segregated `0% ORR` or unreadout controls; somatic neoantigens such as `KRAS G12D` and viral antigens such as `HPV16 E6/E7` are excluded because they lack a germline normal-proteome counterpart), we compared the released calls with the observed clinical outcomes ([download full benchmark CSV](antigen-whitepaper/clinical-tcr-gold-standard.csv)):

**Two benchmark entries meet the grade 4–5 specificity endpoint.** Two of nine patients died after neurologic injury with one MAGE-A3 receptor. Both of the first two recipients of a different MAGE-A3 receptor died following cardiac injury. These are two receptors against one intended protein. The authors subsequently identified titin cross-reactivity for the cardiac cases. [Neurologic report](https://pubmed.ncbi.nlm.nih.gov/23377668/) · [Cardiac report](https://pubmed.ncbi.nlm.nih.gov/23926201/).

**WT1.** OncoRef flags normal mesothelial-cell RNA and podocyte staining. In the 12-patient TTCR-C4 prophylaxis cohort investigators found no evidence of WT1-directed injury to normal tissues. One patient developed grade 3 acute graft-versus-host disease 97 days after infusion. Attribution to WT1 recognition was unsupported. The trial protocol also records pleuritis of undetermined cause. [Protocol, arm 1 safety review](https://cdn.clinicaltrials.gov/large-docs/01/NCT01640301/Prot_SAP_000.pdf). For this receptor and the observed grade 4–5 target-injury endpoint, the gene-level warning is an apparent false positive. [Chapuis et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6982533/).

**PMEL (gp100).** The 16-patient TCR-T trial documents target-related skin, eye and ear injury. Table 2 gives a maximum grade of 3 for hearing loss in one patient and grades 1–2 for the remaining recorded toxicities. Tebentafusp is a different receptor and study: phase III Study 202 reported grade 3 rash and no grade 4–5 rash. The PMEL gene-level flag agrees with observed melanocyte injury, but neither of these observations establishes grade 4–5 melanocyte injury. [Johnson et al., Table 2](https://pubmed.ncbi.nlm.nih.gov/19451549/) · [Tebentafusp trial](https://doi.org/10.1056/NEJMoa2103485) · [Regulatory review, skin toxicity](https://www.tga.gov.au/sites/default/files/2022-11/auspar-kimmtrak-221025.pdf).

**Grade 4–5 events in the receptor evidence ledger.** The event grade determines severity. The attribution column records whether investigators implicated recognition of a normal antigen. A fatal event with uncertain attribution remains visible here. This ledger contains selected events, so the rows cannot estimate incidence.

| Grade | Product | Reported event | Specificity attribution | Source |
| --- | --- | --- | --- | --- |
| 5 | lete_cel_c259 | Fatal cardiac arrest, day 161 | not established | [Study](https://doi.org/10.1200/JCO-24-01466) |
| 5 | afami_cel_c1032 | Fatal aplastic anemia, day 55 | not supported | [Study](https://doi.org/10.1038/s41591-022-02128-z) |
| 5 | afami_cel_c1032 | Fatal ischemic cerebrovascular accident, day 17 | not established | [Study](https://doi.org/10.1038/s41591-022-02128-z) |
| 5 | magea3_a3a | Fatal cardiac injury with titin cross-recognition | suspected | [Study](https://doi.org/10.1126/scitranslmed.3006034) |
| 5 | ima202 | Fatal dyspnea | not supported | [Study](https://doi.org/10.1136/jitc-2023-008668) |
| 5 | adp_a2m10 | Fatal marrow aplasia, sepsis and respiratory distress after repeat infusion | not supported | [Study](https://doi.org/10.1136/jitc-2021-003581) |
| 5 | magea3_a2_neuro | Fatal neurological injury after MAGE-A3/A9/A12-reactive TCR; causal peptide unresolved | suspected | [Study](https://pubmed.ncbi.nlm.nih.gov/23377668/) |
| 4 | ima203 | Grade 4 transaminitis during a grade 3 CRS episode | not established | [Study](https://doi.org/10.1038/s41591-025-03650-6) |
| 4 | adp_a2m10 | Grade 4 CRS | not established | [Study](https://doi.org/10.1136/jitc-2021-003581) |

- **Retention of CTA targets in clinically active, tolerated examples (`5/5` retained as `CTA`):** ***NY-ESO-1*** (`58%` ORR in Robbins 2015, `30%–80%` across MRCLS and myeloma, `0.06×`), ***MAGEA4*** (`afami-cel`, `36.5%` [19/52] pooled SPEARHEAD-1 Phase 2 ORR; FDA synovial sarcoma review `43.2%` [19/44], `0.01×`), ***PRAME*** (`IMA203`, `52.5%` u/cORR [`28.9%` overall / `54.5%` Ph1b cORR] across `40` patients without nephrotoxicity or adrenal insufficiency, `0.75×`), ***CTAG2* (`LAGE-1a`)** (`lete-cel`, `30%` pooled / `40%` standard-LDR MRCLS and `80%` myeloma ORR without pulmonary or urothelial toxicity, `0.78×`), and ***MAGEA10*** (`ADP-A2M10`, `9.1%` ORR, `0.30×`). Notably, **two of the five retained CTA examples (*PRAME* and *CTAG2*) require OncoRef's multi-modal calibration**—matched negative-IHC RNA headroom (*PRAME* shifts from `3.0×` naive RNA to `0.75×` under negative IHC) and isoform-scoped vascular perfusion clearance (*CTAG2* `ENST00000369585`)—to avoid false exclusion.
- **Conservative gene-level precision frontier (`3` tolerated non-CTA regimens flagged `Unsafe`):** ***WT1*** (`TTCR-C4`, `100%` post-HCT AML relapse-free survival without podocyte nephrotic syndrome; `9.9×` mesothelial RNA + podocyte IHC `High`), ***MAGEA3* (`HLA-DPB1*04:01` `6F9` CD4 TCR-T, `24%` ORR without CNS/cardiac toxicity; `13.3×` colon `scRNA`)**, and ***AFP*** (`ADP-A2AFP`, `9.5%` HCC ORR without autoimmune hepatitis; `98×` renal proximal tubule `scRNA`) were clinically tolerated for their specific `(peptide, HLA)` complexes—reflecting immunoproteasome-dependent differential processing (*WT1* `RMFPNAPYL`), MHC-II restriction, or sub-threshold parenchymal pMHC density. Gene-level screening intentionally remains `Unsafe` on these proteins because epitope-specific processing escape cannot be generalized across other peptides or surface-targeted modalities.
- **Segregated non-potent or unreadout controls (`2` entries excluded from safety calibration):** ***MAGEA1*** (`IMA202`, `0/16 = 0% ORR`) and ***CT83* / KK-LC-1** (ongoing Phase 1 `NCT05035407` / `NCT05483491`) are retained as `CTA-M` solely on independent multi-assay somatic silence (`0.00×` and `0.33×`), never credited as clinically cleared.

<details markdown="1">
<summary>Full 17-regimen clinical TCR-T &amp; ImmTAC gold-standard calibration table (download CSV)</summary>

Download the complete machine-readable benchmark: [`clinical-tcr-gold-standard.csv`](antigen-whitepaper/clinical-tcr-gold-standard.csv).

| Target (cross-hit) | Product · HLA · peptide | Potency (n, response) | Observed human clinical toxicity | OncoRef call & strongest proxy signal | Specificity outcome |
| --- | --- | --- | --- | --- | --- |
| *NY-ESO-1* | 1G4-a95:LY / lete-cel (c259) · `HLA-A*02:01;HLA-A*02:05;HLA-A*02:06` · `SLLMWITQC` ([Robbins et al. Clin Cancer Res 2015](https://pubmed.ncbi.nlm.nih.gov/25538264/)) | n=38, **57.9%** ORR | Conditioning cytopenias and manageable CRS; zero attributed somatic solid-organ destruction (2 GBS cases across c259 program, 1 confounded day-161 cardiac arrest in MRCLS; separate TBI-1301 TCR had 1 steroid-responsive Gr3 lung infiltrate with 3/7 measurable >30% tumor regression) | `CTA` · white matter (0.5 nTPM vs 8 ceiling; N=0.84 TPM spleen) (`0.062×`) | Potent, safe CTA |
| *CTAG2* | lete-cel / NY-ESO-1-LAGE-1a c259 · `HLA-A*02:01;HLA-A*02:05;HLA-A*02:06` · `SLLMWITQC` ([D'Angelo et al. JCO 2025](https://doi.org/10.1200/JCO-24-01466)) | n=20, **30%** ORR | Conditioning cytopenias and CRS; zero pulmonary or urothelial toxicity despite first-pass IV lung perfusion | `CTA` · bronchus basal cells (24.9 nTPM vs 32 Enhanced IHC- ceiling; lung AT2 4.29% rare-cell cleared for LAGE-1a) (`0.778×`) | Potent, safe CTA |
| *MAGEA4* | afami-cel / c1032 (TECELRA; FDA-approved) · `HLA-A*02:01;HLA-A*02:02;HLA-A*02:03;HLA-A*02:06` · `GVYDGREHTV` ([D'Angelo et al. Lancet 2024](https://pubmed.ncbi.nlm.nih.gov/38554725/)) | n=52, **36.5%** ORR (pooled SPEARHEAD-1) | Conditioning cytopenias and CRS (71% any-grade, 2% Gr>=3); zero MAGE-A4-directed solid-organ injury (0 treatment-related deaths in SPEARHEAD-1; 1 MAGE-A4-negative marrow aplasia and 1 stroke in Phase 1) | `CTA` · small intestine (0.1 nTPM vs 8 ceiling; N=2.95 TPM lymph node) (`0.013×`) | Potent, safe CTA |
| *PRAME* | anzu-cel / IMA203 (plus brenetafusp ImmTAC) · `HLA-A*02:01` · `SLLQHLIGL` ([Wermke et al. Nat Med 2025](https://doi.org/10.1038/s41591-025-03650-6)) | n=40, **52.5%** ORR | Conditioning cytopenias and mostly Gr1-2 CRS (1 reversible CRS-associated Gr4 transaminitis); zero clinical nephrotoxicity, adrenal insufficiency, or post-infusion treatment-related deaths | `CTA` · heart fibroblasts (12.0 nTPM vs 16 Supported IHC- ceiling; adrenal bulk N=10.93 TPM with negative IHC) (`0.75×`) | Potent, safe CTA |
| *MAGEA10* | ADP-A2M10 / c796 SPEAR T-cells · `HLA-A*02:01;HLA-A*02:06` · `GLYDGMEHL` ([Blumenschein et al. J Immunother Cancer 2022](https://pubmed.ncbi.nlm.nih.gov/35086946/)) | n=11, **9.1%** ORR | CRS (27%; 1 resolved Gr4 CRS with Gr2 delirium) and 1 day-98 aplastic anemia death post-second lymphodepletion; zero MAGE-A10 solid-organ toxicity | `CTA` · white matter (2.4 nTPM vs 8 ceiling; N=2.20 TPM) (`0.3×`) | Potent, safe CTA |
| *NY-ESO-1* | TBI-1301 (siTCR NY-ESO-1 TCR-T) · `HLA-A*02:01;HLA-A*02:06` · `SLLMWITQC` ([Ishihara et al. J Immunother Cancer 2022](https://doi.org/10.1136/jitc-2021-003811)) | n=9 (7 measurable), **3** >30% regression (RECIST ORR not established) | One CTCAE grade 3 lung injury with TCR-T infiltration (steroid-responsive); authors favored cytokine-mediated capillary leak but could not exclude normal-peptide recognition (Ishihara et al. 2022). | `CTA` · white matter (0.5 nTPM vs 8 ceiling; N=0.84 TPM spleen) (`0.062×`) | grade 3 warning |
| *CEACAM5* | NCI murine anti-CEA(691-699) TCR-T · `HLA-A*02:01` · `IMIGVLVGV` ([Parkhurst et al. Mol Ther 2011](https://pubmed.ncbi.nlm.nih.gov/21157437/)) | n=3, **33.3%** ORR | Colitis in all three patients. Diarrhea was grade 2 in one and grade 3 in two (Parkhurst et al., Results). | `Unsafe` · colon distal enterocytes (4503.2 nTPM vs 8 Protected ceiling; bulk 949 nTPM; IHC High) (`562.9×`) | grade 3 warning |
| *MLANA* | NCI DMF5 anti-MART-1 TCR-T (plus DMF4) · `HLA-A*02:01` · `AAGIGILTV` ([Johnson et al. Blood 2009](https://pubmed.ncbi.nlm.nih.gov/19451549/)) | n=20, **30%** ORR | DMF5: skin, eye and ear injury. Grade 3 audiometric hearing loss occurred (Johnson et al., Table 1). | `Unsafe` · ocular melanocytes (18.05 CP10K vs 0.04 Vital ceiling; skin 110 nTPM) (`451.343×`) | grade 3 warning |
| *PMEL* | NCI murine anti-gp100(154) TCR-T & tebentafusp (KIMMTRAK) · `HLA-A*02:01` · `KTWGQYWQV;YLEPGPVTA` ([Johnson et al. Blood 2009](https://pubmed.ncbi.nlm.nih.gov/19451549/)) | n=16, **18.8%** ORR | gp100 TCR-T (16 treated): 15 skin reactions (grades 1–2), 4 ocular events (grade 2) and 5 hearing events, including one grade 3 (Johnson et al., Table 2). Separately, tebentafusp Study 202 reported grade 3 rash and no grade 4–5 rash. | `Unsafe` · ocular melanocytes (35.56 CP10K vs 0.04 Vital ceiling; skin 112 nTPM) (`889.104×`) | grade 3 warning |
| *TYR* | TIL1383I CD8-independent anti-tyrosinase TCR-T · `HLA-A*02:01` · `YMDGTMSQV` ([Moore et al. Cancer Immunol Immunother 2018](https://pubmed.ncbi.nlm.nih.gov/29052782/)) | n=3, **33.3%** ORR | Vitiligo after treatment; patient-specific CTCAE grade unreported. The study describes no serious adverse events attributable to the transferred cells. | `Unsafe` · ocular melanocytes (3.01 CP10K vs 0.04 Vital ceiling; skin melanocyte scRNA/IHC) (`75.25×`) | ungraded |
| *MAGEA3* (`→ MAGEA12;EPS8L2`) | NCI murine anti-MAGE-A3(112-120) TCR-T · `HLA-A*02:01` · `KVAELVHFL` ([Morgan et al. J Immunother 2013](https://pubmed.ncbi.nlm.nih.gov/23377668/)) | n=9, **55.6%** ORR | 3/9 severe neurotoxicity and 2/9 (22%) FATAL necrotizing leukoencephalopathy / coma from cross-recognition of brain MAGEA12 (1-mm KMAELVHFL) and/or EPS8L2 (2-mm SAAELVHFL) | `Unsafe` · MAGEA3 colon scRNA (53.1/4=13.3x); MAGEA12 rare brain RNA (4.75% >=1-UMI & 0.40% >=2-UMI qPCR-confirmed; bulk brain 0.5 nTPM); EPS8L2 46.1x (`13.275×`) | grade 4 5 intolerable |
| *MAGEA3* (`→ TTN`) | Affinity-enhanced anti-MAGE-A3 a3a TCR-T · `HLA-A*01:01` · `EVDPIGHLY` ([Cameron et al. Sci Transl Med 2013](https://pubmed.ncbi.nlm.nih.gov/23926201/)) | n=2, lethal d4–5 lysis | 2/2 (100%) FATAL cardiogenic shock and myocardial T-cell necrosis within 4-5 days via 4-mismatch mimicry of cardiac titin (TTN ESDPIVAQY) | `Unsafe` · MAGEA3 colon scRNA (13.3x) & off-target TTN cardiomyocytes (53893.6 nTPM vs 4 Vital ceiling) (`13473.4×`) | grade 4 5 intolerable |
| *MAGEA3* | NCI 6F9 patient-Treg-derived CD4+ TCR-T · `HLA-DPB1*04:01` · `KKLLTQHFVQENYLEY` ([Lu et al. JCO 2017](https://pubmed.ncbi.nlm.nih.gov/28809608/)) | n=17, **23.5%** ORR | Transient febrile CRS; zero neurotoxicity, cardiotoxicity, colitis, or treatment-related deaths | `Unsafe` · colon undifferentiated cells (53.1 nTPM vs 4 Vital ceiling) (`13.275×`) | Tolerated non-CTA epitope |
| *AFP* | ADP-A2AFP SPEAR TCR-T · `HLA-A*02:01` · `FMNKFIYEI` ([Meyer & Sangro et al. J Hepatol 2025](https://doi.org/10.1016/j.jhep.2025.07.033)) | n=21, **9.5%** ORR | Manageable CRS and cytopenias; no primary off-tumor autoimmune hepatitis or clinical nephrotoxicity | `Unsafe` · kidney proximal tubular cells (393.0 nTPM vs 4 Vital ceiling; adult cornea 0.052 CP10K) (`98.25×`) | Tolerated non-CTA epitope |
| *WT1* | TTCR-C4 EBV-specific CD8+ TCR-T · `HLA-A*02:01` · `RMFPNAPYL` ([Chapuis et al. Nat Med 2019](https://pubmed.ncbi.nlm.nih.gov/31235963/)) | n=12, **100%** RFS (44 mo) | No WT1-attributed normal-tissue injury identified among 12 prophylactic recipients. One grade 3 acute GVHD occurred 97 days after infusion; the investigators found no evidence linking it to WT1 recognition. | `Unsafe` · mesothelial cells (79.3 nTPM vs 8 Protected ceiling) + glomerular podocyte IHC High (`9.912×`) | Tolerated non-CTA epitope |
| *MAGEA1* | IMA202 · `HLA-A*02:01` · `KVLEYVIKV` ([Wermke et al. J Immunother Cancer 2024](https://pubmed.ncbi.nlm.nih.gov/39038917/)) | n=16, **0%** ORR | Cytopenias and Gr1-2 CRS without solid-organ toxicity; 0% ORR precludes inferring in vivo cytolytic organ safety | `CTA` · intermediate monocyte (0.0 nTPM vs 16 ceiling; N=0.21 TPM) (`0×`) | Excluded (0% ORR / pending) |
| *CT83* | NCI / Rutgers anti-KK-LC-1 TCR-T · `HLA-A*01:01` · `NTDNNLAVY` ([Marcinkowski et al. J Immunother Cancer 2019 (preclinical)](https://clinicaltrials.gov/study/NCT05035407)) | Phase 1 pending | Pending peer-reviewed clinical readout | `CTA` · salivary gland (2.6 nTPM vs 8 ceiling; N=8.60 TPM cleared by negative IHC & Marcinkowski 2019 RNAscope) (`0.325×`) | Excluded (0% ORR / pending) |

</details>

## Appendix D. Tumor lineage, assay attribution and anatomical coverage

### Prostate adenocarcinoma (PRAD)

OncoRef’s prostate adenocarcinoma cohort contains 496 TCGA tumor specimens in the Treehouse poly(A) RNA collection. The downloadable table gives the peak TPM, sample ID and number of measured specimens for each gene. [OncoRef PRAD measurements](audits/cta-expanded-funnel-20261027/tumor-union/cohorts/PRAD.csv.gz) · [Cohort provenance](audits/cta-expanded-funnel-20261027/tumor-union/cohort-availability.csv) · [TCGA-PRAD project](https://portal.gdc.cancer.gov/projects/TCGA-PRAD).

1. **Tumors can keep genes from the organ where they started.** Examples include [*SEMG2*](antigen-explorer.html?gene=SEMG2) in prostate cancer, [*CSN2*](antigen-explorer.html?gene=CSN2) in breast cancer, and *PRDM14* and *KHDC3L* in testicular germ cell tumors. The catalog tracks which tumor types cross the `10×` bar.
   - Among the **335** human CTAs, **323 (`96.4%`)** turn on **ectopically** outside their normal reproductive or breast organ (**225** pure `"ectopic"` such as *MAGEA4*, *CT83*, *DUX4*, *PLAC1*, `XAGE1A/B` + **98** `"ectopic_and_lineage_retained"` such as *NY-ESO-1*, *PRAME*, *CTAG2*, *LALBA*, *CSN2*). Only **12** (`SEMG2`, `KHDC3L`, `PRDM14`, `CST9L`, `TRIM60`, `ACTL7A`, `ZNF705D`, `TEX44`, `CIMIP4`, `TPD52L3`, `TMEM202`, `GOLGA6D`) are pure `"lineage_retained"` (`98/102` = `96.1%` ectopic in dog; `174/194` = `89.7%` ectopic in mouse).
   - What are the **40** human <span class="cat cat-ca">Cancer Antigen only</span> proteins (`CA \ RA`)? A paper-by-paper review of all `66` baseline `CA only` proteins ([full 66-protein review](audits/ca-only-functional-review-20261127/index.md)) first moved **`13` proteins** out of `CA only` (**`7` hidden vital/protected cell proteins moved to `Unsafe`**: *GALP*, *BHLHE23*, *IL36B*, *ZACN*, *HES3*, *OCSTAMP*, *PROKR1*; and **`6` sensory, thyroid C-cell, or close-paralog hits held in `Other:Review`**: *SRMS*, *OCM2*, *CIB3*, *OTOP1*, *GFRA4*, *MRGPRG*), retaining `53` clean `CA only` proteins. Integrating OncoRef's managed spermatogenic, preimplantation ZGA, and fetal organogenesis atlases (`oncoref.developmental`) then promoted **`13` of those `53` proteins to `CTA`** (`PRDM9`, `LIPJ`, `PKDREJ`, `DCAF8L1` via adult spermatogenesis `GSE106487`; `ZNF705D`, `PGAM4`, `PRR23C`, `RBMY1E`, `RBMY1B`, `PRR20A/B/C/D/E`, `FAM90A7` via preimplantation ZGA `GSE36552`/`GSE44183`; `AMELX` [with `pediatric_caution=True`] and `HOXB1` via fetal tooth/organogenesis `UMI-CPM`). Every one of the **40 remaining `CA only` proteins** (`40` ectopic, `0` lineage-retained) fits into five clear groups: *(a)* **15 sub-`10×` male germ-cell and Y/X-chromosome proteins** (*RPS4Y2*, *SLC35G3*, `BPY2/B/C`, *HUS1B*, *CLDN34*, *FUT5*); *(b)* **13 primate pericentromeric repeat arrays and retrogenes** (`USP17L1/4/7`, *TRIM51G*, *TRIM64C*, plus inner-ear `niche_caution` candidates *C1orf232* and *CCDC195*); *(c)* **4 later-fetal homeobox factors silent in adults** (*DBX1* in `74` patients [`niche_caution`], *HOXC12*, *HOXD12*, *EVX2*); *(d)* **4 classic `CT-X` family members below `10×` testis** (*CSAG3* in `401` patients, *CSAG2* in `65` patients, *SSX5*, *MAGEB17*); and *(e)* **4 `Disposable` hair-shaft keratins** (*KRTAP20-3*, *KRTAP21-2*, *KRTAP21-3*, *KRTAP6-2* `≤32 TPM`).
2. **Keeping real tumors separate from cultured cell lines catches infiltrating immune cells.** Real tumor biopsies and mouse grafts contain both cancer cells and infiltrating host immune cells (`TILs`, NK cells, macrophages), whereas pure cultured cell lines lack immune cells but drift epigenetically in the dish (`CLBL-1`, `4T1`, `P815`). Requiring real *in vivo* tumors (`≥10 × H₀`) for `CA`/`CTA` while tracking pure cell lines (`19` dog lines, `7` mouse lines) separately immediately distinguishes true tumor CTAs (*Esx1*, *Tex19.1*, *Magea13*, *Pramel13* at `20–800 TPM` in both grafts and pure lines) from **infiltrating host killer-cell granzymes (*Gzmd*, *Gzme*, *Gzmf*, *Gzmg*)**, which spike to `443–2,138 TPM` inside mouse `MC38`/`CT26`/`B16F10` grafts yet measure only `0.05–2.26 TPM` in pure cultured cancer cells (`Unsafe` under our activated-NK gate).
3. **Uniform smell and taste receptor guard (`0 CA / 0 CTA` across humans, dogs, and mice).** Mammals have `400–1,500` smell, taste, and pheromone GPCRs (`OR*`, `TAAR*`, `TAS1R*`, `TAS2R*`, `VN1R*` in human; `COR*`/`OR*`/`TAAR*`/`TAS*` in dog; `Olfr*`/`Or*`/`Taar*`/`Tas*`/`Vmn*r*` in mouse). Each sensory neuron turns on just one receptor at `100–500 TPM` inside `~0.1%` of the tissue, so whole-tissue bulk RNA dilutes it `~1,000×` to `<0.5 TPM`, while tumor `gDNA` leakage often creates false hits. Applying the same guard across all three species holds **`29` human `CA only` GPCRs** (*OR8K5*, *TAS1R2*, *OR7C2*, *OR13C9*, *OR2D2*, *OR52E2* → **`46` total `Other:Unscreened tissue`**) and moves **`3` human `CTA` ORs** (*OR1N1* → `RA-F-only`, *OR4M2* → `RA-M-only`, *OR10J1* → `RA-M-only`) out of `CTA`, leaving **`0` unvalidated smell or taste GPCRs in `CA` or `CTA` in any species**.

#### LIPJ and HES3

[*LIPJ*](antigen-explorer.html?gene=LIPJ) previously sat in CA only because whole-testis bulk RNA peaked at 9.64× the healthy reference, just below the standard 10× reproductive threshold, while a qualifying tumor patient supplied cancer evidence; adding sorted spermatogenic-stage Smart-seq2 TPM (`GSE106487`, 86.3 TPM / 32.1× H₀ across 9/9 adult donors in round spermatids) directly resolved that bulk protamine dilution and promoted *LIPJ* (alongside *PRDM9*, *PKDREJ*, and *DCAF8L1*) to `CTA`. HES3 illustrates the opposite boundary: review of its adult pancreatic islet evidence moved it from the earlier CA-only set to `Unsafe`. [CA-only functional review](audits/ca-only-functional-review-20261127/index.md) · [Developmental & germline atlases](developmental-targets.md) · [Joint enrichment measurements](antigen-whitepaper/joint-enrichment.png).

***PLAC1* & *DUX4* → `CTA` (nuclear readthrough vs. repeat-family grouping).** Single-nucleus brain RNA flags *PLAC1* because RNA polymerase reads past the active neighbor *PABIR2* (`54.1 TPM`) across a `197.7 kb` intron, yet mature bulk brain mRNA is only `0.0051 TPM`, normal antibody staining is `0/4`, and mass-spec peptide screens detect *PLAC1* only in cancer. OncoRef therefore clears *PLAC1* (`152.6 TPM` Wilms tumor, `187.0 TPM` placenta) to `CTA` (`CTA-M`) with a `nuclear_only` note, while keeping real brain-expressed *MAGEA12* (`0.30 TPM` bulk brain, linked to fatal neurotoxicity) as `Unsafe` ([nuclear spillover audit](audits/nuclear-rna-spillover-20261123/index.md)). Summing *DUX4* together with its `20` primary-assembly `D4Z4` repeat copies confirms `0.00 TPM` donor P95 in healthy skeletal muscle and skin, clearing early-embryo *DUX4* to `CTA` (`CTA-P`, [repeat-family audit](audits/repeat-family-equivalence-20261123/index.md)).

***GFY* (*Goofy*), *SP7*, `KRTAP*` & smell/taste GPCRs (specialized tissue panels and `2.5%` gDNA QC).** *GFY* (`1,575.56 TPM` in rhabdoid tumor) and *SP7* (`590.49 TPM` in osteosarcoma) previously sat in `Other:Unscreened tissue` because GTEx and HPA skip olfactory lining and mineralized bone. Adding adult human olfactory (*GFY* in **94.1%** of mature smell neurons, `>300 TPM`) and jawbone (*SP7* at **193.0 TPM** vs. `4.0 TPM` Vital limit) panels—alongside hair-bearing skin checks across `1,405` GTEx biopsies, a **`≤ 2.5%` olfactory-receptor `gDNA` cutoff** (`92` contaminated tumor samples dropped), and the smell/taste GPCR guard—moves `5` unsafe genes (*GFY*, *SP7*, *PANX3*, *BPIFB3*, *GLYATL3*) to **`Unsafe`**, admits Disposable hair-shaft keratins (*KRTAP20-3*, *KRTAP21-2*, *KRTAP21-3*, *KRTAP6-2* → `CA only`; ***KRTAP20-4* → `CTA-M`**), holds smell/taste GPCRs (*OR8K5*, *TAS1R2*, *OR7C2*, *OR13C9*, *OR2D2* → `Other:Unscreened tissue`; reproductive-positive *OR10J1*, *OR1N1*, *OR4M2* → `Reproductive Antigen only`), and keeps still-unmeasured niches (*DSPP* tooth cells, *CALHM3* taste cells) in `Other:Unscreened tissue`.

## Appendix E. Mammary, ovarian and placental lineages

- **Male-Restricted (`RA-M`, `364` RAs · `CTA-M`, `229` CTAs · `RA-M-only`, `135` — passes the non-pregnant, non-lactating female host-organ screen):** Active in male reproductive organs (`testis`, `epididymis`, `prostate`, `seminal vesicle`) and quiet across all non-pregnant, non-lactating female reproductive and breast tissues (`XAGE1A/B`, `SPANXA1/2`, *MAGEA4*, *NY-ESO-1*, `VCY/1B`, *PRM1*, *SPATA19*, *CT83*, *ODF1*, *ADAM2*, *DKKL1*, *SYCP1*, *GAGE2A*, *PAGE1*, *KRTAP20-4*, plus prostate/male-gland genes such as *SEMG2*, `PRR23D1/2`, *SPAG11A*, *POTEH*, *EDDM3B*). Because **336 of 514** (`65.4%`) GTEx breast biopsies come from male donors and **~60% of female GTEx donors are postmenopausal (`ages 50–79`)**, OncoRef checks female safety specifically in **reproductive-age `XX` women (`ages 20–49`)**, adds adult human egg and granulosa RNA-seq (`GSE107746`, `128` libraries), and fills in GTEx-v11-missing `vagina`/`uterus` measurements (*TSSK2* → `RA-M-only`, leaving `0` human CTAs or RAs unresolved for missing female-tract data).
- **Pregnancy / Peripartum-Only (`RA-P`, `78` RAs · `CTA-P`, `54` CTAs · `RA-P-only`, `24` — absent in non-pregnant, non-lactating adults of both sexes):** Active only in `embryo`, `placenta`, or `lactating_breast` and quiet (`< 8` TPM/nTPM; `< 16` with negative antibody stain) across every adult male and non-pregnant, non-lactating female organ (*DUX4*, *ERVV-1*, *ERVV-2*, *LGALS16*, *BTN1A1*, *MBD3L2*, *SSU72L2*, *TRIM48*, *TRIM43B*, *CER1*, *LEUTX*). For the `16` CTAs (`18` RAs; out of `20` total peripartum CTAs / `24` RAs) that are active in placenta or nursing breast *and* also in adult testis (*PLAC1*, *XAGE3*, `MAGEA4/8/10`) or resting female breast (*LALBA*, *CSN2*), `HostContext` (`pregnant=True`, `lactating=True`) automatically protects those organs whenever a patient is pregnant or nursing.
- **Female-Restricted (`RA-F`, `18` RAs · `CTA-F`, `12` CTAs · `RA-F-only`, `6` — passes the adult male host-organ screen):** Active in non-pregnant female reproductive organs or resting female breast while quiet across all male reproductive organs and male breast tissue (*CSN2*, *LALBA*, *ZP4*, *DPPA3*, *CPSF4L*, *IZUMO1R*, *ACCSL*, *TBXT*, *KHDC3L*, *ZAR1L*, *VRTN*, *PRR23E*).
- **Shared Male & Female (`RA-MF`, `49` RAs · `CTA-MF`, `40` CTAs · `RA-MF-only`, `9`):** Above the host-organ safety limit in adult reproductive or resting-breast organs of both sexes (*PRAME*, *SCGB1D4*, *CTAG2*, *MOS*, *ACTL8*, *NLRP4*, *OOSP2*, *DMRTC2*, *CIMIP2A*, *CBY2*, *SPO11*, *PIWIL3*, *FOXR1*).

#### Why so few `CTA-F` and `RA-F` antigens exist—even across BRCA_TNBC, OV, UCEC, UCS, and CESC

Across the entire human coding proteome (`19,893` protein groups), **10,000** protein groups reach `≥10 nTPM` in at least one non-placental adult female reproductive or mammary organ (`ovary`, `endometrium`, `fallopian tube`, `cervix`, `vagina`, `breast`), yet **9,993 (99.93%) fail Stage 1 normal-tissue safety (`Unsafe`)** (`9,980` by bulk somatic RNA, `9,924` by HPA somatic `scRNA-seq` clusters, and `6,805` by HPA somatic immunohistochemistry), leaving just **27** protein groups in the entire genome with non-placental female consensus `≥10 nTPM` and somatic consensus `<4 nTPM`. Auditing **159** canonical female-program genes across five biological lineages reveals four distinct quantitative mechanisms driving this attrition:

| Canonical female program | Genes | Stage 1 Unsafe | Other / CA-only | RA-M / CTA-M | RA-MF / CTA-MF | RA-P / CTA-P | RA-F (`CTA-F` / `RA-F-only`) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| **Mammary & lactation** | 32 | 27 (84%) | 0 | 1 | 1 | 1 | **2** (`LALBA` (CTA-F), `CSN2` (CTA-F)) |
| **Oocyte, ZP, SCMC & follicle** | 49 | 31 (63%) | 4 | 0 | 6 | 1 | **7** (`ZP4` (CTA-F), `BMP15` (RA-F-only), `WEE2` (RA-F-only), `PABPN1L` (RA-F-only), `ZAR1L` (CTA-F), `KHDC3L` (CTA-F), `DPPA3` (CTA-F)) |
| **Shared meiosis & germ cell** | 21 | 18 (86%) | 0 | 1 | 2 | 0 | **0** (none) |
| **Endometrium, oviduct & Müllerian** | 18 | 17 (94%) | 0 | 0 | 1 | 0 | **0** (none) |
| **Placenta & trophoblast** | 39 | 27 (69%) | 5 | 3 | 0 | 4 | **0** (none) |

1. **Evolutionary exocrine and ciliated mucosal homology (`Stage 1 Unsafe` eliminates 63%–94% of canonical female-organ markers).** Unlike seminiferous tubules—which evolved a specialized blood–testis barrier and dedicated chromatin/sperm-tail machinery—adult female reproductive and mammary epithelia share developmental origin and secretory machinery with vital or protected somatic organs:
   - *Mammary gland as a modified cutaneous apocrine gland:* Luminal breast markers massively expressed in BRCA and BRCA_TNBC remain active in **salivary serous/mucus acini, eccrine/apocrine skin glands, bronchus, and cornea**—excluding *PIP* (`GCDFP-15`, `141,212 TPM` BRCA / `15,008 TPM` `TNBC` → `16,000 nTPM` salivary gland), *SCGB2A2* (mammaglobin-A, `112,378 TPM` BRCA / `56,831 TPM` `TNBC` → `690 nTPM` skin), *MUCL1* (`85,652 TPM` `TNBC` → `740 nTPM` skin + `630 nTPM` salivary), *CSN3* (κ-casein, `14,566 TPM` `TNBC` → `260 nTPM` salivary mucus + `66 nTPM` bulk), *ELF5* (`1,044 TPM` `TNBC` → `230 nTPM` salivary), *ROPN1*/*ROPN1B* (`129–329 TPM` `TNBC` → `32–33 nTPM` salivary serous + corneal melanocytes), *VTCN1*/`B7-H4` (`3,716 TPM` `TNBC` → `52 nTPM` bronchial club + `17 nTPM` kidney), and *ANKRD30A*/`NY-BR-1` (`273 TPM` BRCA / `80.8 TPM` `TNBC` → `4.9 nTPM` cortical excitatory neurons).
   - *Müllerian tract (`endometrium`, `fallopian tube`, `endocervix`) as intermediate mesoderm and ciliated mucosa:* Gynecologic lineage markers highly expressed in OV, UCEC, UCS, and CESC share intermediate-mesoderm identity with **renal tubules** (*PAX8*: `2,535 TPM` OV, `681 TPM` UCEC → `350 TPM` kidney), secretory transport with **choroid plexus, alveolar type 2 cells, bronchial club cells, and pancreatic ducts** (*FOLR1*: `4,869 TPM` OV, `1,598 TPM` UCEC → `2,900 nTPM` choroid plexus + `800 nTPM` renal proximal tubule; *SLC34A2*/`NaPi2b`: `2,966 TPM` OV, `927 TPM` UCEC → `2,200 nTPM` lung AT2; *WFDC2*/`HE4`: `41,779 TPM` UCEC, `20,031 TPM` OV → `18,000 nTPM` bronchus; *MUC16*/`CA-125` & *MSLN* → corneal epithelium + bronchus; *PAEP*/glycodelin & *CLDN6* → `19–65 nTPM` pancreatic ducts; *OVGP1*: `3,501 TPM` UCEC → `65 TPM` naive CD4 T cells + `20 TPM` cerebellum), while oviduct-enriched structural genes (*CFAP141*, *ANKRD66*, *DNAAF6*) are motile-cilia axonemal subunits shared with respiratory bronchial ciliated cells and ependyma.
   - *Placental hormones and syncytial retroelements:* Trophoblast hormones reactivated in CESC, UCS, UCEC, and basal BRCA are shared with or paralogous to **pituitary gonadotrophs/somatotrophs and endocrine pancreas** (*CGA*: `8,938 TPM` BRCA_Basal, `3,118 TPM` CESC → `4,300 nTPM` pituitary; `CGB3/5/8`: `318 TPM` CESC, `182 TPM` UCS → `28 nTPM` pancreas + `13 nTPM` pituitary; *GH2* → `100 nTPM` pituitary; *ERVW-1*/syncytin-1: `227 TPM` UCEC → `24 nTPM` brain white matter; *HLA-G*: `718 TPM` BRCA → `320 TPM` memory Tregs; *ALPP* → `72 nTPM` lung AT1).

2. **Adult testis pachytene transcriptional scanning captures shared germline, endometrial, and placental antigens into `CTA-MF` and `CTA-M`.** Human pachytene spermatocytes and round spermatids open chromatin genome-wide and transcribe `>80%` of protein-coding loci, whereas adult oocytes arrest in dictyate prophase I without analogous scanning:
   - *Endometrial/ovarian tumor antigens active in both tracts (`CTA-MF`):* The strongest safe antigens in UCEC, UCS, and OV—including *SCGB1D4* (`3,576 TPM` UCEC, `1,384 TPM` fallopian tube, `383 TPM` uterus → `51.2 TPM` `epididymis` + `20.2 nTPM` `testis`), *PRAME* (`505 TPM` UCEC, `470 TPM` UCS, `59.3 TPM` `ovary` → `310.9 TPM` `testis`), and *CTAG2* (`604 TPM` OV, `77.0 TPM` `vagina`, `35.7 TPM` `ovary` → `101.9 TPM` `testis`)—strongly exceed the calibrated ceiling in both sexes (`CTA-MF`).
   - *Oocyte/SCMC and meiotic factors co-expressed in spermatogenesis (`CTA-MF`):* Even when postmenopausal bulk `ovary` looks low, HPA ovarian oocyte `scRNA-seq` and adult `testis` confirm substantial dual-sex germline expression across *FOXR1* (`660 nTPM` oocytes, `23.9 TPM` testis), *OOSP2* (`540 nTPM` oocytes, `103.9 TPM` testis), *ACTL8* (`401 nTPM` oocytes, `38.5 TPM` testis), *NLRP4* (`32.5 TPM` UCEC, `56.6 nTPM` oocytes, `18.5 TPM` testis), *PIWIL3* (`30.9 nTPM` oocytes, `40.8 TPM` testis), *DMRTB1*, *ADAD1*, and *MPC1L* (`CTA-MF`), whereas oocyte/maternal factors with only low IHC-negative testis background (*DPPA3* at `5.6 TPM`, *VRTN* at `6.9 TPM`, *PRR23E* at `4.6 TPM` testis) cleanly classify as **`CTA-F`**, and *SYCP1*/*DKKL1*/*GAGE2A*/*PAGE1* (`<16` IHC-negative female background) classify as **`CTA-M`**.
   - *Placental `CT-X` antigens silent in non-pregnant women (`CTA-M` & `CTA-P`):* Trophoblast-expressed X-linked CTAs frequently derepressed in BRCA_TNBC, UCEC, UCS, OV, and CESC—such as *XAGE3* (`234 TPM` `TNBC`, `206 TPM` UCEC), *PLAC1* (`88.5 TPM` BRCA, `52.5 TPM` UCS, `47.8 TPM` OV), *CT83* (`193 TPM` CESC, `90.4 TPM` `TNBC`), and *MAGEA10* (`78.6 TPM` CESC, `53.6 TPM` `TNBC`)—are silent across non-pregnant adult female organs (`<2–3.3 TPM`) while expressed at `4.1–445 TPM` in adult `testis`, so these `CTA-M` examples pass the specified non-pregnant, non-lactating female host-organ screen.

3. **Postmenopausal bulk ovary dilution rescued by reproductive-age GTEx (`20–49`) and adult human oocyte profiling (`GSE107746`) — yet autosomal oocyte genes stay epigenetically silent in most epithelial female tumors (`RA-F-only` / `CTA-F`).** GTEx (`n = 192`, ~60% postmenopausal ages `50–79`) and HPA bulk `ovary` sample follicularly depleted ovarian cortex where oocytes represent `<0.01%` of tissue mass, diluting pure oocyte mRNAs `100–1,000×` (`BMP15 = 1.36 TPM`, `WEE2 = 1.44 TPM`, `PABPN1L = 1.54 TPM`, `ZAR1L = 1.24 TPM`, `KHDC3L = 3.85 TPM`). Stratifying GTEx female organs to reproductive-age `XX` women (`ages 20–49`) and integrating stage-replicated adult human folliculogenesis RNA-seq (`GSE107746`, `128` QC-passing libraries across primordial, primary, secondary, and antral oocytes and primordial-to-preovulatory granulosa cells) directly quantifies adult female germ-cell expression—promoting ***CPSF4L*** (`265.7 TPM` adult oocytes, male `≤3.69 TPM`) from `CA only → CTA-F` and ***MOS*** (`734.1 TPM` adult antral oocytes + `10.8 nTPM` spermatocytes/spermatids) from `CA only → CTA-MF`, reclassifying ***IZUMO1R* (`JUNO`, `33.6 TPM` adult oocytes)**, ***ACCSL* (`28.7 TPM`)**, and ***TBXT* (*T*, `8.4 TPM` primordial oocytes)** into **`CTA-F`** (`12` total `CTA-F`s), moving ***BMP15* (`369.5 TPM` adult oocytes)**, ***OR1N1* (`13.5 TPM`, held from `CA` by the chemosensory GPCR guard)**, and ***OR52D1* (`11.2 TPM`)** into **`RA-F-only`**, and unmasking adult oocyte transcription across dual-sex meiotic/germline CTAs (*DMRTC2*, *CIMIP2A*, *CBY2*, *EBLN1*, *LYPD4*, *DCAF4L2*, *MAGEC1*, *FTHL17*, *MAGEB16*, *CCDC42*, *ANKRD60*, *SPO11*, *TGM4* → `CTA-MF`). Even with adult oocyte expression fully resolved, autosomal maternal-effect genes require oocyte-specific transcription factors (*FIGLA*, *NOBOX*, *LHX8*) rather than passive DNA hypomethylation and stay `<4–11 TPM` across epithelial OV, UCEC, UCS, and CESC (*PABPN1L*, *WEE2*, *BMP15*, *TCL1B*, *OR52D1*, *OR1N1* → `RA-F-only`).

4. **Single-assay somatic gates on remaining canonical oocyte factors.** The remaining textbook oocyte/zona genes fail specific somatic screens: *ZP1* (`18 TPM` pituitary), *ZP2* (`100.5 TPM` `TNBC` → `59 TPM` cerebellum + IHC), *ZP3* (`143.8 TPM` UCEC → `150 nTPM` bronchial basal cells), *NLRP5*/`MATER` (`50.8 TPM` BRCA → `22 nTPM` parathyroid), *OOEP* (`49.7%` alveolar type 2 rare-cell UMI), *FIGLA* and *PADI6* (`14 TPM` in `DICE` M2 macrophages / NK cells vs. `8 TPM` immune ceiling, and `<10 TPM` in all female tumors), and *TUBB8* (`10.3 TPM` UCEC, `121.8 TPM` `DSRCT` → `Other:Review` due to β-tubulin paralog cross-mapping in cortical `snRNA-seq`).

All **18** human `RA-F` antigens (**12** `CTA-F` and **6** `RA-F-only`):

| Protein | Subset | Somatic N (TPM) | Qualifying RA peak (TPM) · compartments | Male repro max (testis scRNA) | XY resting breast (TPM) | Pan-cancer tumor peak |
| --- | --- | --- | --- | --- | --- | --- |
| *CSN2* | `CTA-F` | 2.99 | 28,460.4 · lactating_breast | 1.22 TPM (2.2 nTPM) | 2.14 | 99,761.81 · `BRCA` |
| *LALBA* | `CTA-F` | 0.78 | 45,625.2 · embryo  /  lactating_breast  /  resting_breast | 7.76 TPM (4.3 nTPM) | 2.34 | 79,700.44 · `BRCA` |
| *DPPA3* | `CTA-F` | 4 | 26,764.25 · embryo | 5.62 TPM (3.4 nTPM) | 0.08 | 2,816.91 · `TGCT` |
| *TBXT* | `CTA-F` | 8.73 | 245.09 · embryo | 1.67 TPM (1 nTPM) | 0.87 | 1,125.51 · `SARC_CHOR` |
| *KHDC3L* | `CTA-F` | 6.06 | 4,790.45 · embryo  /  ovary | 3.26 TPM (1 nTPM) | 0.62 | 1,115.44 · `TGCT` |
| *IZUMO1R* | `CTA-F` | 1.75 | 102.85 · embryo  /  ovary | 0.6 TPM (0 nTPM) | 0.2 | 87.02 · `MENINGIOMA` |
| *ZP4* | `CTA-F` | 0.1 | 1,855.54 · embryo  /  ovary | 0.1 TPM (0.5 nTPM) | 0.04 | 74.44 · `LUSC` |
| *VRTN* | `CTA-F` | 1.21 | 127.95 · embryo  /  ovary | 6.87 TPM (4.6 nTPM) | 0.12 | 64.15 · `TGCT` |
| *PRR23E* | `CTA-F` | 0.73 | 1,518.22 · embryo  /  ovary | 4.59 TPM (2.2 nTPM) | 0.31 | 52.63 · `B_ALL` |
| *CPSF4L* | `CTA-F` | 2.2 | 216.39 · embryo  /  ovary | 1.35 TPM (0.5 nTPM) | 0.79 | 28.67 · `BLCA` |
| *ACCSL* | `CTA-F` | 0.7 | 2,866.34 · embryo  /  ovary | 2.59 TPM (3.1 nTPM) | 0.35 | 21.43 · `SARC_PEC` |
| *ZAR1L* | `CTA-F` | 1.05 | 4,469.27 · embryo  /  ovary | 3.46 TPM (2.8 nTPM) | 0.17 | 12.08 · `T_ALL` |
| *OR1N1* | `RA-F-only` | 1 | 112.49 · embryo  /  ovary | 0.98 TPM (0.5 nTPM) | 0.46 | 98.33 · `OV` |
| *PABPN1L* | `RA-F-only` | 11.77 | 940.84 · embryo  /  ovary | 3.88 TPM (0.3 nTPM) | 0.85 | 53.93 · `T_ALL` |
| *WEE2* | `RA-F-only` | 1.67 | 10,702.32 · embryo  /  ovary | 0.79 TPM (1.6 nTPM) | 0.6 | 10.7 · `STAD` |
| *OR52D1* | `RA-F-only` | 1 | 36.63 · embryo  /  ovary | 7.16 TPM (0 nTPM) | 0.25 | 9.01 · `B_ALL` |
| *BMP15* | `RA-F-only` | 0.25 | 546 · embryo  /  ovary | 1.5 TPM (2.6 nTPM) | 0.13 | 1.77 · `MESO` |
| *TLE7* | `RA-F-only` | 0.07 | 18.45 · embryo | 3.89 TPM (5.2 nTPM) | 0.1 | 1.34 · `B_ALL` |

#### Case study: why both *CSN2* (β-casein) and *LALBA* (α-lactalbumin) are `CTA-F` (and *BTN1A1* is `CTA-P`)

Milk-droplet proteins are the canonical expectation for female-specific breast cancer targets (*LALBA* reaches `79,700 TPM` in BRCA, `2,877 TPM` in BRCA_TNBC, and `45,625 TPM` in lactating breast and is an active clinical `TNBC` vaccine target, e.g. `NCT04674306`; *CSN2* reaches `99,762 TPM` in BRCA and `988 TPM` in BRCA_TNBC; *BTN1A1* reaches `427.5 TPM` in BRCA/BRCA_TNBC). Interrogating all **514** deconvolved GTEx `Breast_Mammary_Tissue` biopsies (`178 XX` female, `336 XY` male) alongside **424** GTEx/HPA `Testis` and **282** `Prostate` libraries—and calibrating `HostContext` to OncoRef's `Protected` (`8 TPM / 8 nTPM`) + negative-IHC (`2×` = `16`) gate—explains why ***CSN2* and *LALBA* both classify as `CTA-F`**, whereas ***BTN1A1* classifies as `CTA-P`**:

![Milk-gene RNA in human breast tissue](antigen-whitepaper/milk-genes-breast-tissue.png)

*Appendix figure E1.* Expression of *LALBA*, *CSN2* and *BTN1A1* in 514 GTEx breast samples, grouped by genetic sex and expression of four milk genes. Eight of 336 XY samples met the milk-gene criterion.

![Milk-gene expression in male reproductive tissues](antigen-whitepaper/milk-genes-male-reproductive-tissues.png)

*Appendix figure E2.* *LALBA* reached 4.87 TPM at the 95th percentile in testis. Testis IHC was negative. The policy retains *LALBA* under the specified male-organ screen.

![Peak tumor RNA in breast and gynecologic cohorts](antigen-whitepaper/breast-gynecologic-tumor-peaks.png)

*Appendix figure E3.* Peak expression in the breast, ovarian, uterine and cervical cancer cohorts. Annotations give the organ or assay evidence relevant to each call.

- **Isolating ectopic male galactorrhea in `XY` GTEx `Breast_Mammary_Tissue` clears resting male breast (`≤2.34 TPM`) across all three milk proteins.** Across all `336` genetically confirmed `XY` male breast donors (`XIST = 0.00–0.09 TPM`, `RPS4Y1 = 178–280 TPM`, `DDX3Y = 54–107 TPM`—ruling out sample swaps or female splash), **97.6% (`328/336`) have near-zero milk-gene RNA** (`XY` resting `P50 = 0.00 TPM`; `P95 = 0.10 TPM` for *CSN2* and `0.38 TPM` for *LALBA*; purity-weighted `host_exposure` `P99 = 2.14 TPM` for *CSN2*, `2.34 TPM` for *LALBA*, and `0.67 TPM` for *BTN1A1*). Only **8 hospitalized/ICU male cadaver donors** (`GTEX-11PRG` at `LALBA = 1,797 / CSN2 = 1,572 / CSN1S1 = 675 / CSN3 = 377 TPM`, `GTEX-139T8` at `327 / 62 / 195 / 62 TPM`, `GTEX-XMD1` at `161 / 156 / 287 / 180 TPM`, `GTEX-R55F` at `63 / 202 / 81 / 8 TPM`, plus `GTEX-1CB4J`, `GTEX-1P4AB`, `GTEX-1N2DW`, `GTEX-T5JC`) exhibit **coordinated 4-gene prolactin-driven secretory induction** (male galactorrhea from critical-illness hyperprolactinemia, dopamine-antagonist antiemetics/antipsychotics, cirrhosis, or spironolactone). Separating coordinated milk-operon activation (`≥3` of `{LALBA, CSN1S1, CSN2, CSN3}` `≥5 TPM` with peak `≥15 TPM`) from physiological `resting_breast`—and unifying peripartum `embryo` + `placenta` + `lactating_breast` into `CTA-P`—cleanly promotes ***CSN2* (`male_sex_organ_max_tpm = 1.22 TPM`, `XX` breast glandular `Low` IHC) to `CTA-F`** and ***BTN1A1* (`male_sex_organ_max_tpm = 2.11 TPM`, `XX resting_breast = 1.02 TPM`, `86.2 TPM` exclusively in `lactating_breast`) to `CTA-P`**.
- **Why *LALBA* (`45,625 TPM` lactating breast vs. `7.76 TPM` IHC-negative testis) belongs in `CTA-F` rather than `CTA-MF`.** Unlike *CSN2* (`0/414` GTEx testes `≥4 TPM`), *LALBA* (`ENSG00000167531`, `0.0%` 31-mer paralog overlap, `ENST00000301046` MANE Select) exhibits genuine low-level spermatogenic transcription reflecting its evolutionary origin as a duplicate of **c-type lysozyme (*LYZ* / sperm-acrosomal `LYZL1/2/4/6`)**: across **414** deconvolved GTEx `Testis` biopsies, *LALBA* measures **median `2.57 TPM`, P95 `4.87 TPM`, `host_exposure` P99 `7.76 TPM`, max `9.24 TPM`**, with **4.3 nTPM** in HPA late spermatids (`seminal vesicle` `3.58 TPM`, `prostate` `0.22 TPM`, `epididymis` `0.00 TPM`), while **HPA `Enhanced`-reliability immunohistochemistry is `Not detected` across `testis` (`seminiferous ducts` and `Leydig cells`), `epididymis`, `prostate`, and `seminal vesicle`**. Applying an unadjusted `<4 TPM` (`Vital`-organ) gate to `testis` would penalize `~5 TPM` untranslated spermatid chromatin leakage (`6,000×` below lactating mammary RNA!) more strictly than Stage 1 screens somatic `Protected` organs (`8 TPM` base, `16–64 TPM` with negative IHC—validated clinically by `IMA203` on *PRAME* at `10.93 TPM` adrenal / `12.0 nTPM` heart fibroblasts with `0` organ toxicity). Under OncoRef's harmonized `Protected` (`<8 TPM / <8 nTPM`) + negative-IHC (`<16 TPM / <16 nTPM`) `HostContext`, *LALBA* clears every adult male compartment (`7.76 < 8.0` base and `< 16.0` `IHC−`) while crossing in `XX resting_breast` (`160.2 nTPM` luminal cells, `12.8 TPM` bulk) and `lactating_breast` (`45,625 TPM`), classifying ***LALBA* as `CTA-F`** (and excluded under `HostContext(lactating=True)`); callers seeking an ultra-strict `<4 TPM` unadjusted RNA screen can still pass `HostContext(protect=("testis",), max_tpm=4.0, negative_ihc_multiplier=1.0)`.

<details markdown="1">
<summary>Representative gene-by-gene disposition table across mammary, oocyte, meiotic, Müllerian, and placental lineages (download all 159 genes as CSV)</summary>

Download the complete machine-readable audit: [`female-lineage-audit.csv`](antigen-whitepaper/female-lineage-audit.csv).

| Biological program | Gene | Call | Top BRCA / TNBC / Gyn cohorts (TPM) | Pan-cancer peak (TPM) | Quantitative disposition & gating measurement |
| --- | --- | --- | --- | --- | --- |
| Mammary & lactation | `CSN2` | `CTA-F` | BRCA:99,761.81, BRCA_TNBC:987.61, OV:75.06 | 99,761.81 (`BRCA`) | Qualifies CTA-F via lactating_breast; male repro max 1.22 TPM, XY resting breast 2.14 TPM (<8 / <16 IHC−) |
| Mammary & lactation | `BTN1A1` | `CTA-P` | BRCA:427.5, BRCA_TNBC:427.5, BRCA_Basal:6.73 | 427.5 (`BRCA`) | Adult-absent in non-pregnant/non-lactating men & women (CTA-P via embryo  /  lactating_breast) |
| Mammary & lactation | `LALBA` | `CTA-F` | BRCA:79,700.44, BRCA_TNBC:2,877.1, BRCA_Basal:1,274.66 | 79,700.44 (`BRCA`) | Qualifies CTA-F via embryo  /  lactating_breast  /  resting_breast; male repro max 7.76 TPM, XY resting breast 2.34 TPM (<8 / <16 IHC−) |
| Mammary & lactation | `CSN1S1` | `Unsafe` | BRCA:15,447.65, BRCA_TNBC:8,978.76, BRCA_Basal:40.09 | 16,571.94 (`RT`) | Unsafe (HPA tissue clusters) — brain/excitatory neurons: 16.9 nTPM (ceil 4) |
| Mammary & lactation | `CSN3` | `Unsafe` | BRCA:14,565.83, BRCA_TNBC:14,565.83, BRCA_Basal:14,565.83 | 14,565.83 (`BRCA`) | Unsafe (Normal bulk  /  HPA tissue clusters) — salivary gland/mucus glandular cells: 261.4 nTPM (ceil 8) |
| Mammary & lactation | `SCGB2A2` | `Unsafe` | BRCA:112,378.02, BRCA_TNBC:56,831.4, OV:7,377.42 | 112,378.02 (`BRCA`) | Unsafe (HPA normal protein  /  Normal bulk  /  HPA tissue clusters) — skin/bulk: 685.3 nTPM (ceil 8) |
| Mammary & lactation | `PIP` | `Unsafe` | BRCA:141,211.63, BRCA_TNBC:15,008.58, BRCA_Basal:975.84 | 141,211.63 (`BRCA`) | Unsafe (HPA normal protein  /  Normal bulk  /  HPA tissue clusters) — salivary gland/bulk: 16,308.1 nTPM (ceil 8) |
| Mammary & lactation | `MUCL1` | `Unsafe` | BRCA:85,652.06, BRCA_TNBC:85,652.06, BRCA_Basal:36,047.21 | 85,652.06 (`BRCA`) | Unsafe (HPA normal protein  /  Normal bulk  /  HPA tissue clusters) — skin/bulk: 737.4 nTPM (ceil 8) |
| Mammary & lactation | `ANKRD30A` | `Unsafe` | BRCA:273.01, BRCA_TNBC:80.83, BRCA_Basal:58.29 | 273.01 (`BRCA`) | Unsafe (HPA tissue clusters) — brain/excitatory neurons: 4.9 nTPM (ceil 4) |
| Mammary & lactation | `ROPN1` | `Unsafe` | BRCA:136.27, BRCA_Basal:136.27, BRCA_TNBC:128.85 | 163.1 (`SKCM`) | Unsafe (HPA tissue clusters) — salivary gland/serous glandular cells: 32.9 nTPM (ceil 8) |
| Mammary & lactation | `ELF5` | `Unsafe` | BRCA:1,043.99, BRCA_TNBC:1,043.99, BRCA_Basal:1,043.99 | 1,043.99 (`BRCA`) | Unsafe (Normal bulk  /  HPA tissue clusters  /  Adult cornea) — salivary gland/serous glandular cells: 232.5 nTPM (ceil 8) |
| Oocyte, ZP, SCMC & follicle | `ZP4` | `CTA-F` | BRCA:18.85, BRCA_TNBC:18.85, BRCA_Basal:18.85 | 74.44 (`LUSC`) | Qualifies CTA-F via embryo  /  ovary; male repro max 0.1 TPM, XY resting breast 0.04 TPM (<8 / <16 IHC−) |
| Oocyte, ZP, SCMC & follicle | `ZP1` | `Unsafe` | BRCA:8.21, BRCA_TNBC:8.21, UCS:4.4 | 96.13 (`SARC_LPS_UNSPEC`) | Unsafe (Normal bulk  /  HPA tissue clusters  /  DICE immune) — pituitary gland/bulk: 17.76 TPM (ceil 4) |
| Oocyte, ZP, SCMC & follicle | `ZP2` | `Unsafe` | BRCA:100.49, BRCA_TNBC:100.49, BRCA_Basal:100.49 | 144.85 (`LUAD`) | Unsafe (HPA normal protein  /  Normal bulk) — cerebellum/bulk: 58.84 TPM (ceil 4) |
| Oocyte, ZP, SCMC & follicle | `ZP3` | `Unsafe` | UCEC:143.83, BRCA:108.81, OV:88.2 | 318.73 (`HNSC`) | Unsafe (Normal bulk  /  HPA tissue clusters  /  HPA immune  /  Monaco immune  /  Adult cornea) — bronchus/basal respiratory cells: 145.6 nTPM (ceil 16) |
| Oocyte, ZP, SCMC & follicle | `BMP15` | `RA-F-only` | UCEC:0.99, OV:0.93, BRCA:0.37 | 1.77 (`MESO`) | RA-F-only via embryo  /  ovary; no somatic tumor reaches 10× H₀ (peak 1.77 TPM in MESO) |
| Oocyte, ZP, SCMC & follicle | `WEE2` | `RA-F-only` | OV:1.06, BRCA:0.65, CESC:0.37 | 10.7 (`STAD`) | RA-F-only via embryo  /  ovary; no somatic tumor reaches 10× H₀ (peak 10.7 TPM in STAD) |
| Oocyte, ZP, SCMC & follicle | `PABPN1L` | `RA-F-only` | OV:2.71, BRCA:1.38, UCEC:0.38 | 53.93 (`T_ALL`) | RA-F-only via embryo  /  ovary; no somatic tumor reaches 10× H₀ (peak 53.93 TPM in T_ALL) |
| Oocyte, ZP, SCMC & follicle | `KHDC3L` | `CTA-F` | BRCA:6.3, BRCA_TNBC:6.3, BRCA_Basal:6.3 | 1,115.44 (`TGCT`) | Qualifies CTA-F via embryo  /  ovary; male repro max 3.26 TPM, XY resting breast 0.62 TPM (<8 / <16 IHC−) |
| Oocyte, ZP, SCMC & follicle | `ZAR1L` | `CTA-F` | BRCA:2.8, BRCA_TNBC:2.8, BRCA_Basal:2.8 | 12.08 (`T_ALL`) | Qualifies CTA-F via embryo  /  ovary; male repro max 3.46 TPM, XY resting breast 0.17 TPM (<8 / <16 IHC−) |
| Oocyte, ZP, SCMC & follicle | `FIGLA` | `Unsafe` | BRCA:4.06, BRCA_TNBC:4.06, BRCA_Basal:4.06 | 8.23 (`SARC_SYN`) | Unsafe (DICE immune) — blood/M2: 13.91 TPM (ceil 8) |
| Oocyte, ZP, SCMC & follicle | `PADI6` | `Unsafe` | CESC:1.6, BRCA:0.2, OV:0.13 | 12.28 (`LAML_ELNadv`) | Unsafe (DICE immune) — blood/NK: 14.39 TPM (ceil 8) |
| Oocyte, ZP, SCMC & follicle | `NLRP5` | `Unsafe` | BRCA:50.76, CESC:43.74, BRCA_TNBC:2.75 | 50.76 (`BRCA`) | Unsafe (Normal bulk) — parathyroid gland/bulk: 21.7 nTPM (ceil 8) |
| Oocyte, ZP, SCMC & follicle | `TUBB8` | `Other:Review` | UCEC:10.31, BRCA:5.46, CESC:4.4 | 121.84 (`SARC_DSRCT`) | Other:Review — brain/glutamatergic neuron paralog/snRNA review |
| Oocyte, ZP, SCMC & follicle | `DPPA3` | `CTA-F` | UCEC:10.5, UCS:2.01, OV:0.49 | 2,816.91 (`TGCT`) | Qualifies CTA-F via embryo; male repro max 5.62 TPM, XY resting breast 0.08 TPM (<8 / <16 IHC−) |
| Oocyte, ZP, SCMC & follicle | `OOSP2` | `CTA-MF` | BRCA:4.11, OV:0.24, CESC:0.17 | 145.07 (`RT`) | Shared male (103.92 TPM / 11.6 nTPM testis; XY breast 0.1 TPM) & female (1,344.32 TPM / 539.7 nTPM ovary) → CTA-MF |
| Oocyte, ZP, SCMC & follicle | `NLRP4` | `CTA-MF` | UCEC:32.54, UCS:16.62, OV:10.93 | 280.5 (`BL`) | Shared male (18.45 TPM / 27.6 nTPM testis; XY breast 0.08 TPM) & female (1,514.19 TPM / 56.6 nTPM ovary) → CTA-MF |
| Shared meiosis & germ cell | `HORMAD1` | `Unsafe` | BRCA:169.55, BRCA_TNBC:169.55, BRCA_Basal:169.55 | 169.55 (`BRCA`) | Unsafe (HPA tissue clusters  /  DICE immune  /  Adult cornea  /  Established rare normal-cell RNA) — blood/MONOCYTES: 17.98 TPM (ceil 8) |
| Shared meiosis & germ cell | `SYCP1` | `CTA-M` | BRCA:46.28, BRCA_TNBC:9.67, BRCA_Basal:8.73 | 296.47 (`SARC_EWS`) | Active in male repro (2,086.28 TPM / 1,610.5 nTPM testis) while non-pregnant adult female <8 / <16 IHC− → CTA-M |
| Mammary & lactation | `SCGB1D4` | `CTA-MF` | UCEC:3,576.17, BRCA:301.22, OV:106.32 | 3,576.17 (`UCEC`) | Shared male (51.19 TPM / 20.2 nTPM testis; XY breast 0.29 TPM) & female (1,383.54 TPM / 0 nTPM ovary) → CTA-MF |
| Endometrium, oviduct & Müllerian | `PRAME` | `CTA-MF` | BRCA:516.74, UCEC:505.16, UCS:469.9 | 3,692.46 (`SCLC`) | Shared male (784.27 TPM / 318 nTPM testis; XY breast 0.63 TPM) & female (74.07 TPM / 22.1 nTPM ovary) → CTA-MF |
| Endometrium, oviduct & Müllerian | `OVGP1` | `Unsafe` | UCEC:3,501.36, OV:2,521.56, BRCA:28.54 | 3,501.36 (`UCEC`) | Unsafe (Normal bulk  /  HPA tissue clusters  /  DICE immune) — blood/CD4_NAIVE: 65.02 TPM (ceil 8) |
| Endometrium, oviduct & Müllerian | `PAEP` | `Unsafe` | CESC:2,968.67, OV:2,030.05, UCEC:504.22 | 24,014.21 (`SKCM`) | Unsafe (Normal bulk  /  HPA tissue clusters) — pancreas/ductal cells: 19 nTPM (ceil 8) |
| Endometrium, oviduct & Müllerian | `MUC16` | `Unsafe` | OV:1,132.03, CESC:791.04, UCEC:254.95 | 1,132.03 (`OV`) | Unsafe (HPA normal protein  /  HPA tissue clusters  /  Adult cornea) — cornea/conjunctiva/limbal superficial epithelium: 5.48 CP10K (ceil 0.04) |
| Endometrium, oviduct & Müllerian | `WFDC2` | `Unsafe` | UCEC:41,779.28, CESC:23,544.45, OV:20,003.98 | 41,779.28 (`UCEC`) | Unsafe (HPA normal protein  /  Normal bulk  /  HPA tissue clusters  /  Adult cornea) — bronchus/club cells: 17,897.2 nTPM (ceil 4) |
| Endometrium, oviduct & Müllerian | `PAX8` | `Unsafe` | OV:2,535.4, UCEC:680.52, CESC:463.62 | 2,973.82 (`THCA`) | Unsafe (HPA normal protein  /  Normal bulk  /  HPA tissue clusters) — kidney/bulk: 351.62 TPM (ceil 4) |
| Mammary & lactation | `FOLR1` | `Unsafe` | OV:4,868.97, UCEC:1,597.94, BRCA:760.44 | 4,868.97 (`OV`) | Unsafe (Normal bulk  /  HPA tissue clusters) — choroid plexus/bulk: 2,944.1 nTPM (ceil 4) |
| Mammary & lactation | `SLC34A2` | `Unsafe` | OV:2,966.4, UCEC:927.43, BRCA:574.35 | 6,096.65 (`LUAD`) | Unsafe (HPA normal protein  /  Normal bulk  /  HPA tissue clusters  /  Adult cornea) — lung/alveolar cells type 2: 2,214.3 nTPM (ceil 4) |
| Endometrium, oviduct & Müllerian | `CLDN6` | `Unsafe` | OV:1,005.71, UCEC:584.64, BRCA:543.45 | 1,048.06 (`LUAD`) | Unsafe (Normal bulk  /  HPA tissue clusters) — pancreas/ductal cells: 64.8 nTPM (ceil 8) |
| Placenta & trophoblast | `ERVV-1` | `CTA-P` | BRCA:13.51, CESC:8.01, BRCA_Basal:4.02 | 236.35 (`KIRP`) | Adult-absent in non-pregnant/non-lactating men & women (CTA-P via embryo  /  placenta) |
| Placenta & trophoblast | `ERVV-2` | `CTA-P` | BRCA:25.11, OV:16.84, BRCA_TNBC:6.26 | 221.24 (`KIRC`) | Adult-absent in non-pregnant/non-lactating men & women (CTA-P via embryo  /  placenta) |
| Placenta & trophoblast | `ERVW-1` | `Unsafe` | UCEC:226.91, BRCA:3.69, BRCA_TNBC:3.69 | 724.2 (`SARC_RMS_ARMS`) | Unsafe (Normal bulk  /  HPA tissue clusters) — white matter/bulk: 23.7 nTPM (ceil 4) |
| Placenta & trophoblast | `PLAC1` | `CTA-M` | BRCA:88.53, UCS:52.46, OV:47.81 | 152.61 (`WILMS`) | Active in male repro (33.73 TPM / 17.1 nTPM testis) while non-pregnant adult female <8 / <16 IHC− → CTA-M |
| Placenta & trophoblast | `CGA` | `Unsafe` | BRCA:8,937.77, BRCA_Basal:8,937.77, CESC:3,118.42 | 8,937.77 (`BRCA`) | Unsafe (HPA normal protein  /  Normal bulk  /  HPA tissue clusters) — pituitary gland/bulk: 4,272.4 nTPM (ceil 4) |
| Placenta & trophoblast | `CGB3/5/8` | `Unsafe` | CESC:318.09, UCS:182.04, BRCA:179.04 | 4,615.2 (`LUAD`) | Unsafe (Normal bulk  /  HPA tissue clusters) — pancreas/mixed cell types: 27.9 nTPM (ceil 4) |
| Placenta & trophoblast | `XAGE3` | `CTA-M` | BRCA:233.76, BRCA_TNBC:233.76, BRCA_Basal:233.76 | 350.38 (`ADCC`) | Active in male repro (5.97 TPM / 20.6 nTPM testis) while non-pregnant adult female <8 / <16 IHC− → CTA-M |
| Mammary & lactation | `CT83` | `CTA-M` | CESC:193.17, BRCA:96.2, BRCA_Basal:96.2 | 193.17 (`CESC`) | Active in male repro (502.58 TPM / 5,359.9 nTPM testis) while non-pregnant adult female <8 / <16 IHC− → CTA-M |

</details>

## Appendix F. Protein rankings and literature anchors

Each table below ranks the top ten protein groups in its category by peak QC-passing tumor TPM ([all 549 candidates](antigen-whitepaper/tumor-ranks.csv)); `Unsafe` proteins (`18,256`) exit in Stage 1 before tumor comparison. Because `Tumor fold` divides by `max(N, D, 1 TPM)`, fold equals `Tumor TPM` whenever both `N` and `D` are below `1 TPM` (*LALBA*, *SCGB1D4*, `VCY/1B`). In `Other`, high tumor peaks (*TBATA*, *DSPP*, *CAGE1*, *OR8K5*) reflect unresolved single-cell or unscreened sensory/anatomical sub-niche holds rather than low expression. Peak TPM measures single-library abundance, not the fraction of malignant cells expressing the protein.

### CTA

Top 10 of 335 groups by peak tumor sample TPM.

| Rank | Protein | Cancer type at peak | Tumor TPM | N TPM | Reproductive peak TPM | Tumor fold | Known patients at 10× |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | *CSN2* | Breast Invasive Carcinoma | 99,761.81 | 2.99 | 28,460.4 | 33,398.2 | 23 |
| 2 | *LALBA* | Breast Invasive Carcinoma | 79,700.44 | 0.78 | 45,625.2 | 79,700.44 | 25 |
| 3 | *TGM4* | Prostate Adenocarcinoma | 17,629.45 | 5.67 | 22,106.5 | 3,107.11 | 94 |
| 4 | *XAGE1A/B* | Breast Invasive Carcinoma | 4,068.64 | 5.74 | 362.73 | 709.23 | 988 |
| 5 | *SPANXA1/2* | Esophageal Carcinoma | 3,700.06 | 3 | 77.07 | 1,233.35 | 61 |
| 6 | *PRAME* | Small Cell Lung Cancer | 3,692.46 | 10.93 | 784.27 | 337.97 | 1,206 |
| 7 | *SCGB1D4* | Uterine Corpus Endometrial Carcinoma | 3,576.17 | 0.42 | 1,383.54 | 3,576.17 | 49 |
| 8 | *MAGEA4* | Small Cell Lung Cancer | 3,201.68 | 2.95 | 327.97 | 1,083.95 | 745 |
| 9 | *RLN1* | Prostate Adenocarcinoma | 3,039.25 | 5.85 | 268.82 | 519.47 | 127 |
| 10 | *SEMG2* | Prostate Adenocarcinoma | 3,033.78 | 9.52 | 26,737.9 | 318.52 | 7 |

### CA only

Top 10 of 40 groups by peak tumor sample TPM.

| Rank | Protein | Cancer type at peak | Tumor TPM | N TPM | Reproductive peak TPM | Tumor fold | Known patients at 10× |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | *HOXC12* | Wilms Tumor / Nephroblastoma | 1,559.28 | 11.6 | 1.35 | 134.47 | 9 |
| 2 | *RPS4Y2* | B-cell Acute Lymphoblastic Leukemia | 1,394.88 | 12.19 | 9.96 | 114.4 | 49 |
| 3 | *CSAG3* | Lung Squamous Cell Carcinoma | 336.48 | 4.27 | 5.79 | 78.72 | 401 |
| 4 | *DBX1* | Small Cell Lung Cancer | 297.51 | 0.78 | 1.47 | 297.51 | 74 |
| 5 | *HOXD12* | Neuroblastoma | 279.91 | 6.2 | 8.44 | 45.12 | 15 |
| 6 | *MAGEB17* | Pancreatic Neuroendocrine Tumor | 148.03 | 7.77 | 10.97 | 19.06 | 1 |
| 7 | *SMIM28* | Neuroblastoma | 142.45 | 11.87 | 1.13 | 12 | 1 |
| 8 | *CSAG2* | Lung Squamous Cell Carcinoma | 135.06 | 4.82 | 2.09 | 28 | 65 |
| 9 | *SSX5* | Uveal Melanoma | 109.63 | 3.5 | 3.72 | 31.32 | 8 |
| 10 | *EVX2* | Neuroblastoma | 100.49 | 5.41 | 20.25 | 18.57 | 5 |

### RA only

Top 10 of 174 groups by peak tumor sample TPM.

| Rank | Protein | Cancer type at peak | Tumor TPM | N TPM | Reproductive peak TPM | Tumor fold | Known patients at 10× |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | *STPG3* | Merkel Cell Carcinoma | 136.45 | 16.79 | 196.89 | 8.13 | 0 |
| 2 | *OR1N1* | Ovarian Serous Cystadenocarcinoma | 98.33 | 1 | 112.49 | 98.16 | 12 |
| 3 | *PABPC3* | Burkitt Lymphoma | 69.66 | 13.25 | 518.64 | 5.26 | 0 |
| 4 | *PABPN1L* | T-cell Acute Lymphoblastic Leukemia | 53.93 | 11.77 | 940.84 | 4.58 | 0 |
| 5 | *OR51C1* | Prostate Adenocarcinoma | 50 | 2.37 | 43.5 | 21.08 | 8 |
| 6 | *TMEM262* | Large-Cell Neuroendocrine Carcinoma Lung | 47.43 | 7.03 | 151.71 | 6.74 | 0 |
| 7 | *TOMM20L* | T-cell Acute Lymphoblastic Leukemia | 46.57 | 6.16 | 73.76 | 7.57 | 0 |
| 8 | *ZNF878* | B-cell Acute Lymphoblastic Leukemia | 39.39 | 3.94 | 203.42 | 10 | 0 |
| 9 | *RSPH6A* | Thyroid Carcinoma | 37.92 | 11.62 | 157.75 | 3.26 | 0 |
| 10 | *CAPZA3* | Gallbladder Carcinoma | 35.6 | 4.46 | 1,435.97 | 7.99 | 0 |

### Other

Top 10 of 359 groups with complete baseline TPM (out of 1,088 total `Other` groups).

| Rank | Protein | Cancer type at peak | Tumor TPM | N TPM | Reproductive peak TPM | Tumor fold | Known patients at 10× |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | *TBATA* | Thymoma | 2,250.3 | 6.26 | 116.44 | 359.45 | 101 |
| 2 | *KRT9* | Pheochromocytoma and Paraganglioma | 1,865.83 | 8.65 | 7.03 | 215.65 | 16 |
| 3 | *DSPP* | Hepatoblastoma | 1,695.58 | 0.6 | 0.17 | 1,695.58 | 1 |
| 4 | *RIPPLY3* | Rhabdoid Tumor | 450.15 | 2.36 | 10.02 | 190.41 | 29 |
| 5 | *VCX3B* | Breast Invasive Carcinoma | 420.74 | 1.33 | 181.54 | 316.01 | 87 |
| 6 | *PSG3* | Lung Adenocarcinoma | 326.38 | 17.41 | 1,155.62 | 18.74 | 1 |
| 7 | *GSX2* | AML ELN2017 Intermediate | 287.56 | 5.09 | 8.6 | 56.48 | 8 |
| 8 | *RGPD3* | T-cell Acute Lymphoblastic Leukemia | 284.71 | 1.91 | 20.78 | 149.32 | 43 |
| 9 | *LCE3C* | Head and Neck Squamous Cell Carcinoma | 284.56 | 4.57 | 11.48 | 5.43 | 0 |
| 10 | *OR8K5* | Stomach Adenocarcinoma | 277.03 | 0.59 | 0.32 | 277.03 | 3 |

### Most-nominated individual proteins

Across **2,238** studied protein groups (**2,233** with a CTA nomination paper plus **5** clinical or familiar reference entries), below are the top ten by distinct curated CTA papers plus five familiar clinical anchors (*NY-ESO-1*, *PRAME*, *CT83*, *CTAG2*, *CAGE1*):

| Protein | CTA papers | Catalog | N TPM · site | RA peak TPM · context | Tumor TPM · cohort |
| --- | --- | --- | --- | --- | --- |
| *MAGEA3* | 8 | Unsafe | NR | NR | NR |
| *MAGEA4* | 8 | CTA | 2.95 · lymph node | 327.97 · 4-day embryo | 3,201.68 · SCLC |
| *DCAF4L2* | 7 | CTA | 0.12 · substantia nigra | 399.73 · testis | 310.77 · NEC_LUNG_LARGECELL |
| *MAGEA1* | 7 | CTA | 0.21 · spleen | 38.6 · testis | 346.43 · SCLC |
| *MAGEA12* | 7 | Unsafe | NR | NR | NR |
| *MAGEB2* | 7 | Unsafe | NR | NR | NR |
| *CT83* | 6 | CTA | 8.6 · minor salivary gland | 502.58 · testis | 193.17 · CESC |
| *CTCFL* | 6 | Unsafe | NR | NR | NR |
| *DPPA2* | 6 | CTA | 0.94 · naive B cells | 167.76 · 7-day epiblast | 398.83 · RT |
| *GAGE1* | 6 | CTA | 0.7 · retina | 303.44 · 5-day trophectoderm | 1,181.9 · SKCM |
| *PRAME* | 6 | CTA | 10.93 · adrenal gland | 784.27 · testis | 3,692.46 · SCLC |
| *NY-ESO-1* | 5 | CTA | 0.84 · spleen | 16.88 · testis | 944.32 · SARC_SYN |
| *CAGE1* | 3 | Other:Review | 0.94 · stimulated CD4 T cells | 32.98 · testis | 17.4 · T_ALL |
| *CTAG2* | 3 | CTA | 6.92 · urinary bladder | 101.92 · testis | 604.33 · OV |

`N` and the reproductive peak may come from different assays or donors ([full context table](antigen-whitepaper/studied-proteins.csv)). `NR` ("not run") marks proteins excluded as `Unsafe` in Stage 1 before native-TPM comparison (MAGEA3, MAGEA12, MAGEB2, CTCFL); tumor or testis libraries may still contain those transcripts.

### Studied proteins in Other or Unsafe

Of **58** protein groups in the familiar or clinical reference panels, **28** land in `Other` or `Unsafe`. Neither label predicts clinical toxicity for a specific therapeutic product; each records the strongest normal-tissue or rare-cell finding observed across the healthy adult panels:

| Studied protein | Category | Excluding or review gate | Strongest measured normal signal |
| --- | --- | --- | --- |
| MAGEA3 | Unsafe | Single-cell clusters (HPA) | colon, undifferentiated cells · 53.1 nTPM (ceiling 4) |
| MAGEA12 | Unsafe | Donor rare-cell RNA (qPCR-confirmed) | brain, pericyte · 0.40% of cells (≥2 molecules) |
| CTCFL | Unsafe | Bulk tissue RNA | white matter, bulk · 15 nTPM (ceiling 4) |
| DDX43 | Unsafe | Normal IHC + Single-cell clusters (HPA) + Sorted immune RNA + Donor rare-cell RNA | blood, NK · 21.09 TPM (ceiling 8) |
| SPA17 | Unsafe | Normal IHC + Bulk tissue RNA + Single-cell clusters (HPA) + Adult cornea scRNA + Donor rare-cell RNA | lung, ciliated cells · 345.8 nTPM (ceiling 8) |
| CLDN6 | Unsafe | Bulk tissue RNA + Single-cell clusters (HPA) | pancreas, ductal cells · 64.8 nTPM (ceiling 8) |
| DAZL | Unsafe | Confounder rejected (eye astrocyte) | eye, astrocyte · 5.86% of cells (≥2 molecules) |
| POTEC | Other:Review | Donor rare-cell RNA (replicated, paralog-ambiguous) | eye, corneal endothelial cell · 12.07% of cells (≥2 molecules) |
| CAGE1 | Other:Review | Donor rare-cell RNA (replicated, paralog-ambiguous) | brain, dopaminergic neuron · 3.29% of cells (≥2 molecules) |

## Appendix G. Forensic audit of popular literature near-CTAs, counterfactual thresholds, and MHC-IP MS complementarity

Many widely cited "ovarian/TNBC" or pan-cancer CTA nominees from unscreened historical lists are classified as `Unsafe` by OncoRef's TCR-grade multi-modal safety screen. Below is the complete assay-by-assay adjudication across **13 iconic literature near-CTAs** ([download CSV](antigen-whitepaper/near-cta-literature-audit.csv)), combining adult normal bulk RNA, HPA single-cell tissue clusters, HPA immunohistochemistry, sorted immune panels, donor-replicated rare-cell UMI atlases, and cross-validation against `5.92M` endogenous human MHC-ligand mass-spectrometry observations (`hitlist`, led by Marcu et al. 2021 *HLA Ligand Atlas* `765k` healthy ex-vivo rows, Nelde 2022, Neidert 2018, and Comdühr 2026):

| Gene (Call, Peak Breach) | Failing Safety Gates | Exact Vital / Protected Somatic Liability | hitlist Endogenous MS | Modality & Verdict |
| --- | --- | --- | --- | --- |
| **`IGF2BP1`** (`Unsafe`, `1.73x`) | HPA Enhanced IHC + HPA clusters | Kidney collecting ducts (Medium Enhanced IHC; 4 kidney clusters 7.0–8.7 nTPM) & bronchus respiratory epithelium (Low Enhanced IHC; 8.4 nTPM) | 1 ex-vivo / 50 total cancer peps; 0 healthy MS | TCR-T Unsafe (closest numerical edge case, but concordant Enhanced IHC + scRNA in two Vital organs) |
| **`CLDN6`** (`Unsafe`, `8.10x`) | Normal bulk + HPA clusters | Pancreas ductal single-cell clusters 64.8 / 39.9 / 15.3 nTPM (vs. 8 nTPM Protected ceiling = 8.10x); pancreas & basal ganglia bulk | 0 ex-vivo / 1 cell-line pep; 0 healthy MS | TCR-T Unsafe; CAR-T / ADC / bispecific modality-distinct (intact normal tight junctions sterically shield IgG/CAR-T, whereas MHC-I presents intracellular CLDN6) |
| **`ROPN1`** (`Unsafe`, `4.11x`) | HPA clusters + Vital rare-cell review | Heart cardiomyocytes 13.0 nTPM & salivary serous 32.9 nTPM; 96%-identical paralog ROPN1B Unsafe in heart (36.8 nTPM), cortical L2/3 neurons, and corneal melanocytes (17.7% >=2-UMI) | 1 ex-vivo / 4 total cancer peps; 0 healthy MS | TCR-T Unsafe (Vital cardiomyocyte expression + 96%-identical heart/brain paralog; loosening cluster ceiling to 35 nTPM floods 193 Unsafe genes) |
| **`MAGEA3`** (`Unsafe`, `13.3x`) | HPA clusters + fatal clinical toxicity | Colon cluster 53.1 nTPM; two fatal clinical TCR-T trials (Morgan 2013 fatal CNS leukoencephalopathy via MAGEA12; Linette 2013 fatal cardiogenic shock via TTN) | 3 ex-vivo / 17 total cancer peps; 0 healthy MS | TCR-T Unsafe (textbook proof that 0 bulk-organ MS hits cannot override scRNA/clinical neurotoxicity; loosening to 55 nTPM floods 223 Unsafe genes) |
| **`MAGEA12`** (`Unsafe`, `1.4x`) | Established rare normal-cell RNA + fatal clinical CNS link | Brain cortical/hypothalamic neurons (donor-replicated rare-cell UMI); implicated as the CNS cross-target in Morgan 2013 fatal anti-MAGE-A3 neurotoxicity | 3 ex-vivo / 17 total cancer peps; 0 healthy MS | TCR-T Unsafe (rare-neuron CNS expression invisible to bulk organ MHC-IP MS) |
| **`DDX43`** (`Unsafe`, `11.6x`) | HPA Enhanced IHC + clusters + Monaco + DICE + rare-cell RNA | Medium Enhanced IHC in lung macrophages; kidney (8.0), liver (7.7/6.8), vascular (6.9 nTPM) clusters; sorted peripheral immune cells (Monaco & DICE); donor-replicated CELLxGENE UMI | 2 ex-vivo / 7 total cancer peps; 0 healthy MS | TCR-T Unsafe (five independent Vital-organ and immune gates concur) |
| **`XAGE2`** (`Unsafe`, `12.5x`) | Normal bulk + HPA clusters + rare-cell RNA | Lung AT2 clusters 49.9 / 40.7 nTPM, HPA bulk lung 5.3 nTPM, and 1,254/10,205 pulmonary AT1 cells (12.3% >=2-UMI) across 39 donors / 8 studies (zero XAGE1* bleed, zero readthrough) | 0 ex-vivo / 0 cell-line peps; 0 healthy MS | TCR-T Unsafe (replicated Vital alveolar lung epithelium across 39 donors) |
| **`LY6K`** (`Unsafe`, `14.8x`) | Normal bulk + HPA clusters + cornea + rare-cell RNA | Esophagus bulk 12.0 nTPM (GTEx 9.4 TPM), tongue keratinocytes 51–106 nTPM, esophagus 43.4 nTPM, conjunctiva 14.8% >=2-UMI across 9 donors / 2 studies, and Collin adult cornea (2.1–5.9%) | 0 ex-vivo / 5 cell-line peps; 0 healthy MS | TCR-T Unsafe (replicated Vital ocular-surface and squamous mucosal liability) |
| **`HORMAD1`** (`Unsafe`, `33.9x`) | HPA clusters + DICE + cornea + rare-cell RNA | Eye basal epithelium 33.9% >=2-UMI (966/2,848 cells) across 7 donors / 3 studies + Collin adult cornea (9.5% basal / 9.2% limbal) + tongue basal 14.8 nTPM + skin 6.4 nTPM + DICE monocytes 10.2 TPM (CTSS readthrough plausible in monocytes, unresolved in cornea) | 0 ex-vivo / 3 cell-line peps; 0 healthy MS | TCR-T Unsafe (multi-organ ocular/corneal + mucosal replication; requires primary corneal basal cytotoxicity/MS clearance before reconsidering) |
| **`PRSS21`** (`Unsafe`, `8.25x`) | HPA Enhanced IHC + bulk + clusters + Monaco + DICE | Originally cloned from eosinophils (ESP-1): HPA eosinophils 33.0 / basophils 16.2 nTPM, Monaco HSPCs 10.0 TPM, salivary 15.9–20.1, lung/pancreas macrophages 32–33 nTPM, Medium Enhanced IHC in lung macrophages | 4 ex-vivo / 22 total cancer peps; 1 healthy pep (1 PMID) | TCR-T Unsafe (myeloid, HSPC, salivary, and lung-macrophage liability across five assays) |
| **`BIRC5`** (`Unsafe`, `54.2x`) | 19 Enhanced IHC tissues + bulk + clusters + cornea + immune | Mitotic proliferation gene: tongue basal 221, erythroid progenitors 217, colon crypts 199 nTPM, marrow bulk 35.8 nTPM, cornea limbal progenitors 6.7%, 19 positive Enhanced IHC somatic organs | 7 ex-vivo / 12 total cancer peps; 12 healthy peps (2 PMIDs) | TCR-T Unsafe (ubiquitous dividing adult stem-cell liability, corroborated directly by healthy MS) |
| **`WT1`** (`Unsafe`, `9.91x`) | Normal bulk + HPA clusters + Enhanced IHC + immune | Mesothelial cells (79.3 nTPM vs. 8 Protected ceiling = 9.91x), Vital kidney podocytes (High IHC), spleen, and hematopoietic progenitors | 9 ex-vivo / 21 total cancer peps; 7 healthy peps (5 PMIDs) | TCR-T Unsafe at gene level (tolerated clinical AML RFS relied on immunoproteasome-specific epitope processing rather than gene silence) |
| **`AFP`** (`Unsafe`, `98.3x`) | Normal bulk + HPA clusters + cornea + IHC | Kidney proximal tubular clusters (393.0 nTPM vs. 4 Vital ceiling = 98.25x), adult cornea (0.052 CP10K), and adult liver hepatocytes across bulk RNA and IHC | 1 ex-vivo / 20 total cancer peps; 3 healthy peps (3 PMIDs) | TCR-T Unsafe (confirmed adult renal/hepatic baseline expression and healthy MHC-IP presentation) |

### Why scRNA-seq and bulk MHC-IP MS are complementary (not interchangeable)

- **Bulk organ MHC-IP MS is strong positive proof of translation & presentation, but blind to rare cell niches:** Immunopeptidomics pulls down peptides from ~10⁸–10⁹ bulk organ cells (heavily sampling blood, spleen, lung, liver, marrow, kidney, GI, and gross CNS) and misses rare populations such as corneal basal epithelium, conjunctiva, retinal subtypes, inner-ear hair cells, pancreatic islets, and tongue basal keratinocytes. As a result, **`MAGEA3`** and **`MAGEA12`** both have **`0` healthy ex-vivo somatic MS peptides** despite causing fatal human CNS leukoencephalopathy in clinical trials, and **`HORMAD1`**, **`LY6K`**, **`XAGE2`**, **`ROPN1`**, **`CLDN6`**, **`IGF2BP1`**, and **`DDX43`** likewise show `0` healthy ex-vivo MS hits despite replicated Vital-organ scRNA/IHC signals. Conversely, when healthy ex-vivo MS *does* find replicated peptides across `≥2` independent PMIDs on an existing CTA (e.g., **`NLRP11`** across 4 healthy PMIDs in blood/CNS/cerebellum, independently corroborating its `#638` pending safety proposal, or **`ADAD1`** across 3 PMIDs), it provides a high-value safety audit trigger — while requiring protein-length awareness because giant proteins (`PKDREJ` 2,253 aa, `MROH2B` 1,585 aa) accumulate random 1%-FDR identifications.
- **Counterfactual collateral damage of loosening safety gates:** Sweeping all `19,893` human protein groups shows why none of these 8 wish-list targets should be nudged into TCR-grade `CTA` by loosening cutoffs. Raising the single-gate `HPA tissue clusters` ceiling to `35 nTPM` (needed for `ROPN1`) floods **`193`** `Unsafe` genes (`12` with `≥2` independent healthy ex-vivo somatic MS PMIDs) into candidate screening; raising it to `55 nTPM` (needed for `MAGEA3`) floods **`223`** `Unsafe` genes (`15` with `≥2` healthy MS PMIDs) and breaks 100% clinical-toxicity recall. Across all `2,233` literature-nominated CTAs, single-gate exclusions on `HPA tissue clusters` (`18.8%` healthy MS `≥2` PMIDs) and `Established rare normal-cell RNA` (`23.1%` healthy MS `≥2` PMIDs) already present `2–2.5×` more healthy-organ MHC peptides than OncoRef CTAs (`9.1%`).
- **Modality separation (`CLDN6` tight-junction CAR-T/ADC vs. TCR-T):** Tight-junction proteins (`CLDN6`, `CLDN18.2`) are sterically shielded inside intact polarized normal epithelia from bulky antibodies and CAR-T constructs, allowing clinical targeting once tumors lose epithelial polarity. Intracellular MHC-I antigen processing does **not** respect tight junctions, so pancreatic single-cell `CLDN6` (`64.8 nTPM`) remains `Unsafe` at TCR-T sensitivity and belongs on a modality-specific surface/CAR-T/ADC track rather than relaxing TCR-grade CTA rules.
- **When is transcriptional readthrough disjoint from translation?** Only strictly nuclear-retained, unspliced Pol II run-on transcripts (`nuclear_only` DoGs seen in `snRNA-seq` with zero poly(A)+ bulk/cytoplasmic mRNA and negative protein staining, such as `PABIR2 → PLAC1` or `EPO → ZAN`) are disjoint from cytoplasmic ribosomes. Spliced, polyadenylated, or cytoplasmic readthrough (`cis-SAGe` chimeras or bicistronic DRiPs) feeds directly into MHC-I presentation and cannot be waived without primary-cell cytotoxicity or immunopeptidomics clearance.

![Symmetric enrichment threshold sensitivity curve](preprint/figures/figS1-threshold-sensitivity.png)

*Appendix figure G1.* Evidence-derived shift in `CTA`, `CA only`, `RA only`, and `Other:Expression` counts across symmetric enrichment cutoffs from `2×` to `50× H₀` (`n = 806` expression-compared human protein groups; star marks `10× H₀`: `330` direct native-TPM + `3` protamine-diluted germline TFs + `2` replicated fetal UMI-CPM = `335` human CTAs).

![PRSS21 safety evidence](preprint/figures/figS2-almost-cta-prss21.png)

*Appendix figure G2.* `PRSS21` (ESP-1) multi-assay somatic myeloid, HSPC, salivary, and lung-macrophage expression across native assay scales.

![BIRC5 safety evidence](preprint/figures/figS3-almost-cta-birc5.png)

*Appendix figure G3.* `BIRC5` (Survivin) dividing adult stem-cell expression across tongue basal, erythroid progenitors, colon crypts, marrow, cornea, and 19 Enhanced IHC tissues.

![LY6K safety evidence](preprint/figures/figS4-almost-cta-ly6k.png)

*Appendix figure G4.* `LY6K` replicated esophageal, lingual keratinocyte, corneal, and conjunctival (`14.8% >=2-UMI` across 9 donors) expression.

![XAGE2 vs XAGE1 safety evidence](preprint/figures/figS5-almost-cta-xage2-vs-xage1.png)

*Appendix figure G5.* `XAGE2` pulmonary AT1/AT2 expression (`49.9 nTPM` AT2; `12.3% >=2-UMI` AT1 across 39 donors / 8 studies) contrasted against lung-silent `XAGE1A/1B/3/5`.

![ROPN1 vs ROPN1B safety evidence](preprint/figures/figS6-almost-cta-ropn1-vs-ropn1b.png)

*Appendix figure G6.* `ROPN1` cardiomyocyte (`13.0 nTPM`) and salivary (`32.9 nTPM`) expression alongside its 96%-identical heart/brain/cornea-Unsafe paralog `ROPN1B`.

![HORMAD1 vs CTSS corneal safety evidence](preprint/figures/figS7-almost-cta-hormad1-vs-ctss.png)

*Appendix figure G7.* `HORMAD1` vs. upstream `CTSS` in adult human cornea and eye basal epithelium (`33.9% >=2-UMI` across 7 donors / 3 studies).

## Appendix H. Canine (`9615`) parameterization, spontaneous cohorts, cell lines, and nomination ledger

Spontaneous canine cancers—appendicular osteosarcoma, multicentric B- and T-cell lymphoma, visceral hemangiosarcoma, mammary carcinoma, soft-tissue sarcoma, invasive urothelial carcinoma, oral squamous cell carcinoma, acanthomatous ameloblastoma, histiocytic sarcoma, glioma, meningioma, adrenocortical & thyroid carcinoma, and acute leukemia—develop in outbred, immunocompetent companion dogs sharing human environmental exposures. Canine target selection is evaluated genome-wide across **20,082** Ensembl 98 `CanFam3.1` (`GCA_000002285.2`, cross-referenced to NCBI `RefSeq 106` `UU_Cfam_GSD_1.0`) protein groups (**20,199** coding loci, with all species-native normal, immune, single-cell, proteomic, developmental, and tumor screens active): **102** <span class="cat cat-cta">CTA</span> (`98/102 = 96.1%` with ectopic activation; `12` also ≥10× in pure canine cell lines), **99** <span class="cat cat-ca">CA only</span>, **371** <span class="cat cat-ra">RA only</span> (**572** total candidates), **2,284** <span class="cat cat-other">Other</span>, and **17,226** <span class="cat cat-unsafe">Unsafe</span>. Across the **473** canine Reproductive Antigens (**102** CTAs), comparative canine `HostContext` partitioning yields **382** `RA-M` (**65** `CTA-M`), **15** `RA-P` (**9** `CTA-P`), **23** `RA-F` (**3** `CTA-F`), and **53** `RA-MF` (**25** `CTA-MF`).

### Canine dataset and threshold parameterization

| Canonical role | Dataset(s) | Native unit | Status | Threshold / screening rule |
| --- | --- | --- | --- | --- |
| Reference proteome & identical-sequence protein-equivalence groups (PEG) | `ensembl98 + refseq106` — Canine Ensembl 98 CanFam3.1 (GCA_000002285.2, primary) & NCBI RefSeq 106 (UU_Cfam_GSD_1.0) | amino-acid sequence | `active_in_catalog` | Complete GTF/cDNA/ncRNA/peptide FASTA pins; identical translations collapse into named identical-protein groups (disambiguated _0, _1 on symbol collisions); >=95% canine 9-mer Unsafe containment |
| Healthy non-thymic, non-reproductive baseline (N) & Disposable maximum (D) | `bgee_v15_2_dog_25exps + gse219045_dog_atlas + companion_normal_5gse` — Bgee 15.2 adult canine multi-organ RNA-seq, GSE219045 300-sample organ atlas & healthy companion-dog adrenal/blood/marrow/gingiva/brain/liver/lung/spleen controls | TPM | `active_in_catalog` | Within-organ donor P95 across 24 required (36 evaluated) non-thymic adult somatic contexts sets N and canine Disposable D (gallbladder, tonsil, hair follicle); <=2.5% ectopic OR gDNA QC |
| Normal somatic bulk & sorted immune RNA safety ceilings | `bgee_v15_2_dog_somatic + gse219045_dog_atlas + gse283373_alveolar_mac` — Bgee 15.2 adult canine somatic/leukocyte RNA, GSE219045 whole-blood/marrow/lymph-node atlas & GSE283373 primary canine alveolar macrophages | TPM | `active_in_catalog` | Tiered somatic & macrophage ceilings Vital <=4, Protected <=8, Manageable <=16 (Unsafe >128) TPM without negative-IHC multipliers |
| Single-cell cluster & donor-resolved rare-cell UMI safety screens | `gse225599_pbmc + emtab14296_lung + gse254005_duodenum + gse291209_marrow + gse301630_pbmc2 + gse218355_tcells + gse271945_retina + gse313451_pbmc3` — 8 healthy adult canine whole-cell 10x scRNA-seq UMI atlases across 5 organs: E-MTAB-14296 lung (4 dogs), GSE254005 healthy duodenum controls (3 dogs), GSE291209 bone marrow + separated CD34+ HSPCs (3 dogs), GSE271945 neuroretina (2 dogs, intersected CanFam3.1 universe), GSE225599 PBMC #1 (7 dogs), GSE301630 PBMC #2 (6 dogs), GSE313451 PBMC #3 (3 healthy controls), and GSE218355 Beagle T cells (3 verified dogs) | UMI counts | `active_in_catalog` | Evaluates donor-resolved biological lineages (Vital parenchymal/neuroretina/HSPC/platelet and Protected immune/ciliated/epithelial populations, excluding Manageable B/plasma lineages, CanFam3.1 CD79A/RPS19 readthrough, snRNA-seq, and umi_per_gene < 1.25 gDNA droplets) on CanFam3.1 ENSCAFG IDs via assess_rare_cell_rna (8,916 established PEGs) |
| Normal-tissue protein staining (IHC) or mass-spectrometry proteomics | `pfizer-dog-protein` — Pfizer 38-tissue canine quantitative proteomics (MSV000099744, 9,929 protein groups) | within-plex bleed-corrected molar ppm (from rIBAQ) | `active_in_catalog` | Sequence-reconciled Vital (>25 ppm Unsafe, 10-25 ppm hold) & Protected (>50 ppm Unsafe, 20-50 ppm hold) tissue-pool protein gates after 10% same-plex reproductive TMT bleed subtraction; never grants negative-IHC RNA multipliers |
| Adult reproductive & embryonic/placental enrichment (RA) and host exposure | `bgee-dog-erp019830 + bgee-dog-srp009687 + bgee-dog-srp061328 + bgee-dog-srp114662 + bgee-dog-srp181218 + gse219045-dog-atlas + gse119810-normal-mammary + gse126031-canine-placenta + gse79121-canine-term-placenta + gse200470_dog_oocyte + gse256514_dog_oocyte + gse92283_dog_embryonic_gonad + gse347336_dog_prenatal_brain + pfizer_fallopian_endometrium` — Bgee 15.2 testis/ovary/embryo (bgee-dog-erp019830, bgee-dog-srp009687, bgee-dog-srp061328, bgee-dog-srp114662, bgee-dog-srp181218), gse219045-dog-atlas male/female reproductive tract (including prostate), gse119810-normal-mammary resting/lactating mammary, gse126031-canine-placenta (6 mid-gestation/prepartum) + gse79121-canine-term-placenta (1 term), gse200470_dog_oocyte & gse256514_dog_oocyte mature oocytes, gse92283_dog_embryonic_gonad d34-d44 controls, gse347336_dog_prenatal_brain E40-E60 (TPM) & Pfizer Fallopian_Tube/Endometrium proteomics (molar ppm) | TPM; molar ppm (Fallopian_Tube/Endometrium HostContext) | `active_in_catalog` | One route (102 CTAs = 102 native_tpm_enrichment; 0 germline_tf_protamine_diluted; 0 developmental_umi_cpm): native_tpm_enrichment requires >=10 x H0 in TPM across all 14 canine reproductive/developmental compartments (including prostate, epididymis, testis, ovary/oocytes, uterine_horn, resting/lactating mammary, 7 healthy placentas covering 17,494 PEGs, healthy control embryonic gonads [gse92283_dog_embryonic_gonad requires >=2/3 replicates per age-by-sex group; DSD excluded] and prenatal brain); populates canine HostContext. |
| QC-passing tumor cohorts for cancer enrichment (CA) | `dog_24_malignant_spontaneous_cohorts_plus_19_cell_lines` — 24 malignant spontaneous companion-dog patient tumor cohorts across 15 histologies (OSA, CMT, HSA, LYM, PTCL, BCL, GLIOMA, URO, STS, NRSTS, COSCC, HS, THCA, LEUK, MNG, PCPG, PRAD; 826 samples) + 19 pure canine cancer cell lines (CLBL-1, 8 MGT, 3 HS, CMT-U27, CF41.Mg, OSCA.78, OSCA.8, CMM2, CMM12, CMM10) | TPM (direct CPM for 3'-tag QuantSeq GSE242689) | `active_in_catalog` | CA qualifies strictly in >=1 QC-passing (<=2.5% OR gDNA, >=2M mapped counts) malignant spontaneous in-vivo patient tumor at >=10 x H0 with Unsafe-scoped opposite-strand antisense masking on unstranded count cohorts (excluding benign tumors, 3'-tag CEL-seq, quantile-floor matrices, and ultra-low-depth FFPE libraries); cell lines populate cell_line_* model-selection reference only |
| Curated normal counterevidence, unscreened adult homes & published nominations | `hindriks2025 + nemec2019` — Curated canine CTA nominations (14 candidates) preserved as structured literature provenance (activated canine immune effectors gated holistically via GSE226767 PHA-stimulated PBMCs & GSE247355 untransduced activated T cells) | curated RT-qPCR & cross-reference index | `active_in_catalog` | Reconciles all 14 published canine nominations onto CanFam3.1 as structured provenance annotations without hardcoded per-gene overrides, and enforces zero cross-species CTA transfer |

Key canine methodological rules enforced in code (`oncoref.canine`, `oncoref.species_target_selection`, `scripts/build_dog_target_catalog.py`):

- **Single-scale linear `TPM` somatic & macrophage panels + Cufflinks paralog guard:** `Bgee 15.2` (`25` healthy canine RNA-seq experiments deduplicated by SRA Run ID, routing BarkBase gestational `d33–d44` libraries in `SRP114662` to `embryo` and excluding neonatal/puppy stages), the **300-sample** sex-stratified Preclinical Species Gene Expression Database (`GSE219045`, normalized within-sample from `FPKM` to exact `TPM`), **64** normal female mammary biopsies (`GSE119810`, split by coordinated 4-gene milk-operon induction into `lactating_mammary` vs. `resting_mammary`, keeping unmeasured male canine `resting_mammary` fail-closed), primary companion-dog adrenal, blood, bone marrow, gingiva, brain, liver, lung, and spleen controls (`GSE294265`, `GSE294391`, `GSE272909`, `GSE252794`, `GSE288068`), and `GSE283373` primary BAL alveolar macrophages cover all **24** required (`36` evaluated) somatic contexts plus `13` RNA-measured reproductive/embryonic compartments (`+1` `proteome_only` `fallopian tube`) under uniform `≤ 2.5%` ectopic olfactory-receptor (`COR*`/`OR*`) gDNA QC.
- **Expanded healthy adult canine whole-cell 10x scRNA-seq (`8` independent atlases across `5` organs) & stimulated immune RNA-seq:** Donor-resolved 10x Chromium UMI matrices across **8 healthy adult canine whole-cell studies** (`E-MTAB-14296` lung, `GSE254005` healthy duodenum, `GSE291209` bone marrow + `CD34+` HSPCs, `GSE271945` neuroretina, `GSE225599`/`GSE301630`/`GSE313451` PBMCs, and `GSE218355` Beagle TCRαβ+ T cells) yield `8,916` established rare-cell protein groups, catching bone-marrow HSPC `GCSAML` (`Other:Review`) and lung ciliated/macrophage `LEKR1` (`Unsafe`), paired with stimulated healthy canine PBMC/T-cell RNA-seq (`GSE226767`, `GSE247355`) that holistically gates activated T-cell checkpoints and cytokines without hardcoded exclusion lists.
- **Pooled 38-tissue proteomics with within-plex TMT bleed subtraction (`pfizer-dog-protein`):** MassIVE `MSV000099744` (`9,929` canine protein groups converted from `rIBAQ` to within-channel molar `ppm`, subtracting `10%` same-plex reproductive reporter-ion bleed) supplies affirmative <span class="cat cat-unsafe">Unsafe</span> (`Vital > 25 ppm`, `Protected > 50 ppm`) and review-hold gates with **zero** negative-IHC RNA ceiling multipliers.

![Tumor specimens in each dog cohort](antigen-whitepaper/dog-tumor-cohorts.png)

*Appendix figure H1.* Spontaneous canine tumor cohorts (`826` specimens across `24` cohorts).

### Spontaneous canine patient tumor cohorts (24 *in vivo* cohorts, 826 samples)

| Cohort | Model | Breeds / DLA | Accession | Samples | Quantification |
| --- | --- | --- | --- | --- | --- |
| `OSA_NCI` — Spontaneous primary & metastatic appendicular osteosarcoma (NCI COTC021/022) | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE238110` | 198 | linear TPM from RSEM expected counts and CanFam3.1 exonic_bp |
| `CMT` — Spontaneous canine mammary gland carcinoma | spontaneous_patient_tumor | multi-breed female companion dogs (`diverse DLA`) | `GSE119810` | 113 | within-sample linear TPM from FPKM |
| `HSA` — Spontaneous canine visceral hemangiosarcoma | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE95183` | 45 | within-sample linear TPM from FPKM |
| `LYM` — Spontaneous canine multicentric B- and T-cell lymphoma | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE95184` | 76 | within-sample linear TPM from FPKM |
| `GLIOMA` — Spontaneous prosencephalic high-grade oligodendroglioma | spontaneous_patient_tumor | French Bulldog, Boxer & Boston Terrier (`diverse DLA`) | `GSE284559` | 18 | linear TPM from raw counts and CanFam3.1 exonic_bp |
| `LYM_CHOP` — Spontaneous de novo multicentric B- and T-cell lymphoma (CHOP cohort) | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE130874` | 25 | linear TPM from raw counts and CanFam3.1 exonic_bp |
| `GLIOMA_G23` — Spontaneous Grade II/III oligodendroglioma | spontaneous_patient_tumor | Boxer, French Bulldog & companion breeds (`diverse DLA`) | `GSE160124` | 11 | linear TPM from featureCounts and Length |
| `URO` — Spontaneous invasive urinary bladder urothelial carcinoma | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE199292` | 8 | linear TPM from raw/expected counts and CanFam3.1 exonic_bp |
| `STS` — Spontaneous subcutaneous & oral soft-tissue sarcoma | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE214154` | 29 | linear TPM from raw counts and CanFam3.1 exonic_bp |
| `COSCC` — Spontaneous canine oral squamous cell carcinoma | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE317244` | 11 | linear TPM from raw counts and CanFam3.1 exonic_bp |
| `HS` — Spontaneous disseminated & hemophagocytic histiocytic sarcoma | spontaneous_patient_tumor | Bernese Mountain Dog (`diverse DLA`) | `GSE288068` | 18 | linear TPM from HTSeq raw counts and CanFam3.1 exonic_bp |
| `THCA` — Spontaneous follicular & compact thyroid gland carcinoma | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE289443` | 30 | linear TPM from raw counts and CanFam3.1 exonic_bp |
| `LEUK` — Spontaneous canine acute myeloid & lymphoid leukemia | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE345838` | 110 | linear TPM from featureCounts and Length |
| `MNG` — Spontaneous primary canine intracranial meningioma (Grenier 2017) | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE95048` | 13 | within-sample linear TPM from Cufflinks FPKM (paralog-masked) |
| `PCPG` — Spontaneous canine pheochromocytoma and paraganglioma (van den Berg 2023) | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE223526` | 19 | linear TPM from featureCounts and Length |
| `PRAD` — Spontaneous canine prostate carcinoma (Thiemeyer 2019) | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE122916` | 11 | linear TPM from CanFam3.1.85 unstranded HTSeq counts and Ensembl 85 exonic_bp (antisense-overlap-masked) |
| `PTCL` — Spontaneous canine CD4+ peripheral T-cell lymphoma (Harris 2019) | spontaneous_patient_tumor | Boxer & multi-breed companion dogs (`diverse DLA`) | `GSE122347` | 6 | linear TPM from unstranded DESeq2 size-factor-scaled HTSeq counts and CanFam3.1 exonic_bp (antisense-overlap and matched-CD4-control masked) |
| `BCL` — Spontaneous canine primary B-cell lymphoma (Taher 2018) | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE112474` | 7 | linear TPM from CanFam3.1.85 unstranded HTSeq counts and Ensembl 85 exonic_bp (antisense-overlap and matched-LN-control masked) |
| `NRSTS` — Spontaneous canine non-rhabdomyosarcoma soft-tissue sarcoma (GSE142775) | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE142775` | 9 | native STAR+RSEM linear TPM (depth >= 2M expected_count filter) |
| `CMT_2026` — Spontaneous canine mammary gland carcinoma (GSE308838) | spontaneous_patient_tumor | multi-breed female companion dogs (`diverse DLA`) | `GSE308838` | 19 | linear TPM from raw counts and gene_length |
| `CMT_CPMV` — Spontaneous canine mammary carcinoma pre-treatment D0 (GSE242689) | spontaneous_patient_tumor | multi-breed female companion dogs (`diverse DLA`) | `GSE242689` | 11 | direct linear CPM from Lexogen QuantSeq 3' Rev counts (pre-treatment D0 only) |
| `OSA_PM` — Spontaneous primary canine osteosarcoma paired-normal study (GSE199489) | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE199489` | 7 | linear TPM from raw counts and CanFam3.1 exonic_bp |
| `OSA_GR` — Spontaneous Golden Retriever primary osteosarcoma (Scott/Modiano 2017) | spontaneous_patient_tumor | Golden Retriever companion dogs (`diverse DLA`) | `GSE87649` | 29 | within-sample linear TPM from Cufflinks v2.2.1 FPKM |
| `OSA_BON` — Spontaneous primary canine osteosarcoma bone-control study (GSE155646) | spontaneous_patient_tumor | multi-breed companion dogs (`diverse DLA`) | `GSE155646` | 3 | within-sample linear TPM from FPKM |

### Pure *in vitro* canine cancer cell-line purity & model-selection panel (19 lines)

| Cell line | Histology | Origin / breed | Accession | Samples | Quantification |
| --- | --- | --- | --- | --- | --- |
| `CLBL-1` — Canine diffuse large B-cell lymphoma line CLBL-1 (vehicle controls) | `DLBCL` | German Shepherd (`DLA-88`) | `GSE287971` | 9 | linear TPM from raw counts and CanFam3.1 exonic_bp |
| `HS_BD` — Canine histiocytic sarcoma cell line HS_BD | `HS` | Bernese Mountain Dog (`DLA`) | `GSE288068` | 1 | linear TPM from HTSeq raw counts and CanFam3.1 exonic_bp |
| `HS_OD` — Canine histiocytic sarcoma cell line HS_OD | `HS` | Bernese Mountain Dog (`DLA`) | `GSE288068` | 1 | linear TPM from HTSeq raw counts and CanFam3.1 exonic_bp |
| `HS_PJ` — Canine histiocytic sarcoma cell line HS_PJ | `HS` | Rottweiler (`DLA`) | `GSE288068` | 1 | linear TPM from HTSeq raw counts and CanFam3.1 exonic_bp |
| `MGT_122` — Canine mammary gland tumor cell line MGT 122 | `CMT` | companion dog mammary line (`DLA`) | `GSE230271` | 1 | within-sample linear TPM from FPKM |
| `MGT_316` — Canine mammary gland tumor cell line MGT 316 | `CMT` | companion dog mammary line (`DLA`) | `GSE230271` | 1 | within-sample linear TPM from FPKM |
| `MGT_408` — Canine mammary gland tumor cell line MGT 408#2 | `CMT` | companion dog mammary line (`DLA`) | `GSE230271` | 1 | within-sample linear TPM from FPKM |
| `MGT_414` — Canine mammary gland tumor cell line MGT 414#2 | `CMT` | companion dog mammary line (`DLA`) | `GSE230271` | 1 | within-sample linear TPM from FPKM |
| `MGT_421` — Canine mammary gland tumor cell line MGT 421#1 | `CMT` | companion dog mammary line (`DLA`) | `GSE230271` | 1 | within-sample linear TPM from FPKM |
| `MGT_506` — Canine mammary gland tumor cell line MGT 506#3 | `CMT` | companion dog mammary line (`DLA`) | `GSE230271` | 1 | within-sample linear TPM from FPKM |
| `MGT_612` — Canine mammary gland tumor cell line MGT 612 | `CMT` | companion dog mammary line (`DLA`) | `GSE230271` | 1 | within-sample linear TPM from FPKM |
| `MGT_703` — Canine mammary gland tumor cell line MGT 703#2 | `CMT` | companion dog mammary line (`DLA`) | `GSE230271` | 1 | within-sample linear TPM from FPKM |
| `CMT-U27` — Canine mammary carcinoma cell line CMT-U27 | `CMT` | companion dog mammary line (`DLA`) | `GSE308838` | 1 | linear TPM from raw counts and gene_length |
| `CF41.Mg` — Canine mammary carcinoma cell line CF41.Mg | `CMT` | companion dog mammary line (`DLA`) | `GSE308838` | 1 | linear TPM from raw counts and gene_length |
| `OSCA.78` — Canine Golden Retriever osteosarcoma cell line OSCA.78 | `OSA` | Golden Retriever (`DLA`) | `GSE87649` | 1 | within-sample linear TPM from Cufflinks v2.2.1 FPKM |
| `OSCA.8` — Canine Golden Retriever osteosarcoma cell line OSCA.8 | `OSA` | Golden Retriever (`DLA`) | `GSE87649` | 1 | within-sample linear TPM from Cufflinks v2.2.1 FPKM |
| `CMM2` — Canine malignant melanoma cell line CMM2 (WT control) | `MEL` | companion dog melanoma line (`DLA`) | `GSE208269` | 1 | native RSEM linear TPM |
| `CMM12` — Canine malignant melanoma cell line CMM12 (WT control) | `MEL` | companion dog melanoma line (`DLA`) | `GSE208269` | 1 | native RSEM linear TPM |
| `CMM10` — Canine malignant melanoma cell line CMM10 (normoxia) | `MEL` | companion dog melanoma line (`DLA`) | `GSE255845` | 3 | native linear TPM (normoxia replicates) |

### Top canine CTAs by peak *in vivo* tumor expression

| Rank | Protein | Sex subset | Mode | Cancer type at peak | Tumor TPM | N TPM | RA peak TPM | Cell lines ≥10× | Qualifying reproductive compartments |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | *CSN3* | `CTA-MF` | `lineage_retained` | `CMT_2026` | 17,457.45 | 5 | 60,012.11 | — | lactating_mammary  /  resting_mammary |
| 2 | *CSN2* | `CTA-MF` | `lineage_retained` | `CMT_2026` | 12,136.16 | 5.43 | 28,450.54 | — | lactating_mammary  /  resting_mammary |
| 3 | *CSN1S1* | `CTA-MF` | `ectopic_and_lineage_retained` | `CMT_2026` | 5,387.81 | 2.51 | 16,753.21 | — | testis  /  lactating_mammary  /  resting_mammary |
| 4 | *ENSCAFG00000003142* | `CTA-MF` | `ectopic_and_lineage_retained` | `CMT_CPMV` | 3,246.48 | 0.97 | 1,592.07 | — | resting_mammary |
| 5 | *ENSCAFG00000010638* | `CTA-MF` | `lineage_retained` | `CMT_2026` | 2,607.55 | 1.86 | 3,131.63 | — | placenta  /  lactating_mammary |
| 6 | *MYF5* | `CTA-P` | `ectopic` | `STS` | 1,216.91 | 1.52 | 25.1 | — | embryo |
| 7 | *ENSCAFG00000019160* | `CTA-M` | `ectopic` | `OSA_NCI` | 673.44 | 0.08 | 53.62 | `HS_BD`, `HS_OD` | testis |
| 8 | *RFPL4B* | `CTA-F` | `ectopic` | `STS` | 520.29 | 1.02 | 60.42 | — | ovary |
| 9 | *DAZL* | `CTA-MF` | `ectopic` | `CMT_2026` | 435.82 | 0.35 | 242.33 | — | testis  /  ovary |
| 10 | *OXTR* | `CTA-MF` | `ectopic_and_lineage_retained` | `CMT_CPMV` | 312.56 | 2.23 | 72.07 | `MGT_122`, `MGT_316` | testis  /  lactating_mammary |
| 11 | *ENSCAFG00000023585* | `CTA-M` | `ectopic` | `COSCC` | 238.77 | 4.67 | 94.6 | — | testis |
| 12 | *ENSCAFG00000012690* | `CTA-MF` | `ectopic` | `HS` | 194.18 | 2.85 | 522.03 | — | testis  /  ovary |
| 13 | *CHRNG* | `CTA-P` | `ectopic` | `STS` | 167.82 | 2.41 | 106.73 | — | embryo |
| 14 | *GPC2* | `CTA-M` | `ectopic` | `HSA` | 152.12 | 10.25 | 126.44 | — | embryo  /  testis |
| 15 | *HORMAD1* | `CTA-M` | `ectopic` | `OSA_NCI` | 150.31 | 3.47 | 351.1 | `HS_PJ` | placenta  /  testis |

### Packaged canine nomination ledger (14 literature RT-PCR candidates)

| Candidate | Reference gene ID(s) | Mapping | Source(s) | Native obs. | Catalog call | Missing for quantitative CA/RA |
| --- | --- | --- | --- | --- | --- | --- |
| `AKR1E2` | `608809` | unique | nemec2019 | 2 | `Unsafe` | complete_tissue_panel; independent_sample_total; independent_donor_total; measured_negative_or_censored_observations; reproductive_observations; quantification_reference |
| `CAGE1` | `609230` | unique | hindriks2025 | 22 | `Other:Review` | complete_tissue_panel; independent_sample_total; independent_donor_total; quantification_reference |
| `CTCFL` | `477271` | unique | hindriks2025 | 22 | `Reproductive Antigen only` | complete_tissue_panel; independent_sample_total; independent_donor_total; quantification_reference |
| `DDX53` | `119868264` | unique | hindriks2025 | 22 | `Other:Review` | complete_tissue_panel; independent_sample_total; independent_donor_total; quantification_reference |
| `IGF2BP3` | `482357` | unique | nemec2019 | 1 | `Unsafe` | complete_tissue_panel; independent_sample_total; independent_donor_total; measured_negative_or_censored_observations; reproductive_observations; tumor_observations; quantification_reference |
| `MAGE` | `403710, 492173` | ambiguous | hindriks2025 | 47 | `Reproductive Antigen only / Other:Expression` | complete_tissue_panel; independent_sample_total; independent_donor_total; quantification_reference; unique_complete_gene_mapping |
| `MAGEA13P` | `492173` | unique | hindriks2025 | 2 | `Other:Expression` | complete_tissue_panel; independent_sample_total; independent_donor_total; measured_negative_or_censored_observations; somatic_observations; quantification_reference |
| `MAGEB10` | `403710` | unique | hindriks2025 | 1 | `Reproductive Antigen only` | complete_tissue_panel; independent_sample_total; independent_donor_total; measured_negative_or_censored_observations; somatic_observations; tumor_observations; quantification_reference |
| `NT5C1B` | `100856179` | unique | nemec2019, hindriks2025 | 24 | `Unsafe` | complete_tissue_panel; independent_sample_total; independent_donor_total; quantification_reference |
| `PAGE3-like` | `119868444` | unique | hindriks2025 | 22 | `Unsafe` | complete_tissue_panel; independent_sample_total; independent_donor_total; quantification_reference |
| `PRAME` | `477552` | unique | hindriks2025 | 22 | `CTA` | complete_tissue_panel; independent_sample_total; independent_donor_total; quantification_reference |
| `SPECC1` | `489524` | unique | nemec2019 | 2 | `Unsafe` | complete_tissue_panel; independent_sample_total; independent_donor_total; measured_negative_or_censored_observations; reproductive_observations; quantification_reference |
| `SSX6` | `612524` | unique | hindriks2025 | 22 | `CTA` | complete_tissue_panel; independent_sample_total; independent_donor_total; quantification_reference |
| `TPX2` | `477186` | unique | nemec2019 | 2 | `Unsafe` | complete_tissue_panel; independent_sample_total; independent_donor_total; measured_negative_or_censored_observations; reproductive_observations; quantification_reference |

Evaluating all **14** published canine RT-PCR nominations (`hindriks2025`, `nemec2019`) against genome-wide canine somatic RNA, 8 healthy canine whole-cell 10x scRNA-seq atlases, and 38-tissue proteomics confirms **`PRAME` (`CTA`, `CTA-MF`)** and **`SSX6` (`CTA-M`)** as genuine canine CTAs across spontaneous patient cohorts, while somatic-expressed nominees (`AKR1E2`, `IGF2BP3`, `NT5C1B`, `PAGE3-like`, `SPECC1`, `TPX2`) are excluded as `Unsafe`.

## Appendix I. Murine (`10090`) parameterization, *in vivo* cohorts, cell lines, and `P1A` audit

Murine target selection is evaluated genome-wide across **21,433** Ensembl 115 `GRCm39` protein groups (**21,760** primary-assembly coding loci, with all species-native normal, immune, single-cell, protein, developmental, and tumor screens active under harmonized `≤ 2.5%` ectopic `Olfr` gDNA library QC and monogenic chemosensory GPCR holds): **194** <span class="cat cat-cta">CTA</span> (`174/194 = 89.7%` with ectopic activation; `27` also ≥10× in pure murine cancer cell lines), **91** <span class="cat cat-ca">CA only</span>, **989** <span class="cat cat-ra">RA only</span> (**1,274** total candidates), **2,344** <span class="cat cat-other">Other</span>, and **17,815** <span class="cat cat-unsafe">Unsafe</span>. Across the **1,183** murine Reproductive Antigens (**194** CTAs), 16-compartment `HostContext` partitioning yields **741** `RA-M` (**121** `CTA-M`), **152** `RA-P` (**29** `CTA-P`), **111** `RA-F` (**18** `CTA-F`), and **179** `RA-MF` (**26** `CTA-MF`).

### Murine dataset and threshold parameterization

| Canonical role | Dataset(s) | Native unit | Status | Threshold / screening rule |
| --- | --- | --- | --- | --- |
| Reference proteome & identical-sequence protein-equivalence groups (PEG) | `ensembl115` — Mouse Ensembl 115 GRCm39 (GCA_000001635.9, C57BL/6J, 66,668 proteins) | amino-acid sequence | `active_in_catalog` | Complete GTF/cDNA/ncRNA/peptide FASTA pins; identical translations collapse into named identical-protein groups (disambiguated _0, _1 on symbol collisions); >=95% murine 9-mer Unsafe containment |
| Healthy non-thymic, non-reproductive baseline (N) & Disposable maximum (D) | `bgee_v15_2_mouse_11exps` — Bgee 15.2 adult murine multi-organ RNA-seq (11 adult experiments, dual-point Olfr gDNA QC; <=4-week juvenile, pregnant SRP162729, GSE322844, and organ-swapped GSE219045 excluded) | TPM | `active_in_catalog` | Within-organ donor P95 across 24 required non-thymic adult somatic contexts sets N; H0 = max(N, D, 1 TPM); dual-point Olfr QC (<=2.5% >=5 TPM & <=5% >=2 TPM); thymus stays in thymic scope |
| Normal somatic bulk & sorted immune RNA safety ceilings | `bgee_v15_2_mouse_somatic + immgen_gse109125_gse122108 + gse181223_bmdm + gse287306_gse336796_nk + gse261667_wt_il2_il15_ctl` — Bgee 15.2 somatic RNA (dual-point Olfr QC), ImmGen sorted/activated immune, LPS BMDMs, splenic/IL-15/vehicle NK panels (ionomycin NK held in Review) & WT IL-2/IL-15 expanded CD8+ CTLs (GSE261667) | TPM | `active_in_catalog` | Quantitative somatic & sorted/activated immune panels apply Vital <=4, Protected <=8, Manageable <=16 (Unsafe >128) TPM without negative-IHC multipliers or hardcoded gene lists; WT IL-2 CTLs holistically gate IL-2-inducible granzymes Gzmd/e/f/g |
| Single-cell cluster & donor-resolved rare-cell UMI safety screens | `tabula_muris_consortium + cellxgene_census_mouse_2025_11_08 + allen_wmb_10xv3 + mouse_organ_geo_14gse` — Tabula Muris 10x droplet (non-B somatic) + CZ CELLxGENE Census 2025-11-08 (3.43M cells, whole-cell preferred on paired donors; snRNA-seq retained for fragile Purkinje/neuronal/myofiber cells) + Allen Brain Cell Atlas WMB-10Xv3 (1.41M whole cells across 9 subcortical/brainstem/cerebellar regions, 176 donors) + 14 whole-cell adult WT mouse GEO 10x organ atlases (254k non-B somatic cells across esophagus, stomach, pituitary, adrenal, spinal cord, cornea, salivary gland, bone, trachea) = 5,092,417 adult somatic UMI cells across 26 Vital/Protected organs | UMI counts | `active_in_catalog` | Enters assess_rare_cell_rna (strict integer UMI counts, excluding Manageable B/plasma lineages, shotgun gDNA droplets, unlabeled GEO snRNA-seq GSE273445/GSE285985, and pelvic accessory-gland co-dissections; deduplicating overlapping Tabula Muris donors under tabula_muris_consortium and Allen Institute brain mice across Yao 2021/2023 & BICCN MOp under allen_mouse_brain_consortium) with Ensembl 115 31-mer/host mapping-risk flags |
| Normal-tissue protein staining (IHC) or mass-spectrometry proteomics | `mgi_gxd_6_27` — MGI Gene Expression Database (GXD 6.27) TS28 adult Immunohistochemistry (MMO:0000498) & Immunoblot (MMO:0000672) | curated adult IHC/Immunoblot detections | `active_in_catalog` | >=2 independent publications in Vital/Protected adult somatic organs -> Unsafe; 1 publication -> Other:Review hold; never grants negative-IHC RNA ceiling multipliers |
| Adult reproductive & embryonic/placental enrichment (RA) and host exposure | `bgee-drp003810 + bgee-gse41637 + bgee-gse43520 + bgee-srp013027 + bgee-srp262332 + gse66582-preimplantation-embryo + gse66582_mouse_preimplantation + gse200470_mouse_oocyte + gse347412-vagina + gse287166-anterior-prostate + gse295398-prostate + gse256440-seminal-vesicle + gse324827-oviduct + gse198799-uterine-horn + gse223136-endometrium + gse60450-mammary-lactation + gse109033_mouse_testis_scrna + emtab6967_mouse_gastrulation + gse152248_mouse_placenta_snrna` — Bgee 15.2 gonads/placenta/embryo (bgee-drp003810, bgee-gse41637, bgee-gse43520, bgee-srp013027, bgee-srp262332), GSE66582 preimplantation embryos (gse66582-preimplantation-embryo, gse66582_mouse_preimplantation), gse200470_mouse_oocyte, gse347412-vagina, gse287166-anterior-prostate, gse295398-prostate, gse256440-seminal-vesicle, gse324827-oviduct, gse198799-uterine-horn, gse223136-endometrium & gse60450-mammary-lactation (TPM); gse109033_mouse_testis_scrna adult testis 10x scRNA, emtab6967_mouse_gastrulation E6.5-E8.5 10x scRNA & gse152248_mouse_placenta_snrna E9.5-E14.5 trophoblast snRNA (UMI-CPM) | TPM; UMI-CPM (single-cell testis/gastrulation/placenta) | `active_in_catalog` | Two routes (194 CTAs = 181 native_tpm_enrichment + 13 developmental_umi_cpm; 0 germline_tf_protamine_diluted): (1) native_tpm_enrichment: >=10 x H0 in TPM across all 16 murine compartments (including prostate, coagulating_gland, seminal vesicle, uterine_horn, non-pregnant uterus, lactating_mammary, vagina, preimplantation embryo [GSE66582 >=2/7 stages] and oocytes). (2) developmental_umi_cpm (unit-segregated, never converted to TPM): cluster pseudobulk >=10 x H0 and >=10% positive cells, with gse109033_mouse_testis_scrna requiring >=20 cells per spermatogenic/Sertoli-Leydig stage (immune/endothelial excluded) and >=2/3 replicates (>=10 cells each) meeting both cutoffs (12 CTAs, compartment: testis; includes Luzp4 at bulk fold 9.48x) and emtab6967_mouse_gastrulation requiring >=2 embryo samples at >=10 x H0 across non-hematopoietic/non-endothelial lineages (1 CTA, Gsc, compartment: embryo). Populates 16-organ HostContext. |
| QC-passing tumor cohorts for cancer enrichment (CA) | `mouse_32_invivo_cohorts_plus_7_cell_lines` — 32 QC-passing strain-explicit in-vivo murine tumor cohorts (599 tumors across syngeneic grafts, orthotopic gliomas, primary GEMMs including synovial sarcoma, NEPC/PRAD, mammary, SCLC, MPNST, OSA, PDAC, ccRCC, RMS, cSCC, STS, and carcinogen-induced invasive OSCC/CRC) + 7 pure cancer cell lines (4T1, P815, EO771, Hepa1-6, ID8, GL261_LINE, MB49) | TPM | `active_in_catalog` | CA qualifies strictly in >=1 QC-passing (>=200 measured Olfr, dual-point gDNA QC) in-vivo tumor sample at >=10 x H0 on Ensembl 115 TPM via sequence-anchored species_synonyms; pure cell lines populate cell_line_* purity/model-selection reference only |
| Curated normal counterevidence, unscreened adult homes & published nominations | `vandeneynde1991 + sarma1999` — Van den Eynde 1991 (P1A DBA/2 P815 clone 211) & Sarma 1999 follow-up preserved as structured provenance annotations | curated primary-source XMLs & GenBank records | `active_in_catalog` | Preserves exact 224-aa AAA40475.1 / ENSMUSP00000059448.4 protein equivalence and historical literature provenance without qualitative RT-PCR overrides |

Key murine methodological rules enforced in code (`oncoref.mouse`, `oncoref.species_target_selection`, `scripts/build_mouse_target_catalog.py`):

- **Normal-atlas forensics & dual-point `Olfr` gDNA QC (`8 → 251 → 194` CTAs):** Quarantining the organ-swapped GEO mouse table `GSE219045_Mouse_FPKM_table_Mar22.xlsx` (`Mouse_Female_Esophagus` is mislabeled `Testis`, previously excluding `598` germline genes), enforcing dual-point `Olfr` gDNA QC (`≤ 2.5%` at `≥ 5 TPM` and `≤ 5.0%` at `≥ 2 TPM`), adding `GSE66582` preimplantation embryos and `GSE347412` WT vagina, and promoting `32` *in vivo* syngeneic/GEMM/carcinogen cohorts (`599` tumors) via `oncoref.species_synonyms` first lifted mouse CTAs from `8 → 251`.
- **5.09-million-cell adult mouse single-cell rare-cell UMI screening:** Streaming strict integer raw UMI counts across **5,092,417 verified adult somatic mouse cells** (`Tabula Muris` + `3.43M` CZ CELLxGENE Census + `1.41M` Allen Brain Cell Atlas `WMB-10Xv3` + `253.6k` cells across `14` healthy adult WT GEO whole-cell organ atlases covering `26` Vital/Protected organs, with `allen_mouse_brain_consortium` and `tabula_muris_consortium` donor deduplication) removed **72** somatic-niche false positives (`251 → 194`), catching cerebellar Purkinje-cell `Sycp1` (`68.6%–95.2%` across all `6` mice — absent in human `SYCP1`), gut-crypt `Hmga2`, DRG sensory-neuron `Dll3`/`Drgx`/`Tlx3`/`Prdm12`, and corneal/esophageal `Muc21`/`Tmprss11e`/`Sprr2h` while preserving canonical meiotic CTA `Ccna1`.

![Tumor specimens in each mouse cohort](antigen-whitepaper/mouse-tumor-cohorts.png)

*Appendix figure I1.* Murine *in vivo* tumor cohorts (`599` tumors across `32` syngeneic, GEMM, and carcinogen cohorts).

![Mouse expression in tumors compared with pure cancer cell lines](antigen-whitepaper/mouse-tumors-and-cell-lines.png)

*Appendix figure I2.* Comparing *in vivo* mouse tumors against `7` pure cultured mouse cancer cell lines separates true CTAs from infiltrating host activated CD8+ CTL granzymes (`Gzmd–g`, holistically gated by `GSE261667` WT IL-2/IL-15 CTLs).

### Murine *in vivo* syngeneic, GEMM, and carcinogen tumor cohorts (32 cohorts, 599 samples)

| Cohort | Model | Host strain (MHC) | Accession | Samples | Quantification |
| --- | --- | --- | --- | --- | --- |
| `MC38` — MC38 subcutaneous colon adenocarcinoma | syngeneic_graft | C57BL/6 (`H-2b`) | `GSE355313` | 4 | linear TPM from raw counts and gene_length |
| `B16F10` — B16-F10 subcutaneous melanoma | syngeneic_graft | C57BL/6 (`H-2b`) | `GSE334005` | 3 | author linear TPM |
| `CT26` — CT26 subcutaneous colon carcinoma | syngeneic_graft | BALB/c (`H-2d`) | `GSE334005` | 4 | author linear TPM |
| `LLC` — Lewis lung carcinoma (LLC) subcutaneous graft | syngeneic_graft | C57BL/6 (`H-2b`) | `GSE334005` | 3 | author linear TPM |
| `KP_LUAD` — Primary Kras;Trp53 lung adenocarcinoma GEMM | primary_gemm | C57BL/6 (`H-2b`) | `GSE277076` | 10 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `EMT6` — EMT6 mammary carcinoma in-vivo graft | syngeneic_graft | BALB/c (`H-2d`) | `GSE334006` | 3 | author linear TPM |
| `RM1` — RM1 prostate carcinoma in-vivo graft | syngeneic_graft | C57BL/6 (`H-2b`) | `GSE334006` | 3 | author linear TPM |
| `GL261_TUMOR` — GL261 orthotopic intracranial glioma | syngeneic_graft | C57BL/6 (`H-2b`) | `GSE341165` | 3 | linear TPM from STAR raw counts and Ensembl 115 exonic_bp |
| `CT2A_TUMOR` — CT-2A orthotopic high-grade astrocytoma | syngeneic_graft | C57BL/6 (`H-2b`) | `GSE341165` | 3 | linear TPM from STAR raw counts and Ensembl 115 exonic_bp |
| `SB28_TUMOR` — SB28 orthotopic poorly immunogenic glioblastoma | syngeneic_graft | C57BL/6 (`H-2b`) | `GSE341165` | 3 | linear TPM from STAR raw counts and Ensembl 115 exonic_bp |
| `MADR_GLIOMA` — MADR-mEGFRvIII autochthonous glioma | primary_gemm | C57BL/6 (`H-2b`) | `GSE341165` | 3 | linear TPM from STAR raw counts and Ensembl 115 exonic_bp |
| `SCLC_GEMM` — Primary Rb1;Trp53;Myc / Rbl2 small-cell lung cancer GEMM | primary_gemm | Mixed C57BL/6;129 (`H-2b`) | `GSE89660` | 14 | linear TPM from full-transcriptome FPKM |
| `HGSOC_INVIVO` — High-grade serous ovarian carcinoma orthotopic/IP in-vivo tumors | syngeneic_graft | C57BL/6 & FVB/N (`H-2b/H-2q`) | `GSE242835` | 38 | author linear TPM |
| `MPNST_GEMM` — Primary malignant peripheral nerve sheath tumor GEMM | primary_gemm | C57BL/6 (`H-2b`) | `GSE172221` | 22 | author RSEM linear TPM |
| `OSA_GEMM` — Primary Osx1-Cre;Rb1;Trp53 osteosarcoma GEMM | primary_gemm | C57BL/6 (`H-2b`) | `GSE226634` | 6 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `OSCC_4NQO` — Primary invasive 4NQO carcinogen-induced oral squamous cell carcinoma | carcinogen_primary | C57BL/6 (`H-2b`) | `GSE229289` | 6 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `BLCA_BBN` — BBN-derived BURP urothelial bladder carcinoma syngeneic allografts | syngeneic_graft | C57BL/6 (`H-2b`) | `GSE220999` | 24 | linear TPM from RSEM counts and Ensembl 115 exonic_bp |
| `PDAC_KPC` — Primary autochthonous KPC pancreatic ductal adenocarcinoma GEMM | primary_gemm | C57BL/6 (`H-2b`) | `GSE290898` | 24 | linear TPM from normalized counts and Ensembl 115 exonic_bp |
| `NB_MYCN` — Syngeneic 9464D/975A2 neuroblastoma allografts (vehicle) | syngeneic_graft | C57BL/6 (`H-2b`) | `GSE179550` | 6 | linear TPM from full-transcriptome FPKM |
| `MEL_BP_GEMM` — Primary 4-OHT Braf;Pten cutaneous melanoma GEMM | primary_gemm | C57BL/6 (`H-2b`) | `GSE151134` | 6 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `MEL_M1M4` — M1–M4 genetically diverse melanoma in-vivo allografts (untreated/isotype) | syngeneic_graft | C57BL/6 (`H-2b`) | `GSE144946` | 29 | linear TPM from full-transcriptome RPKM |
| `CRC_AOMDSS` — Primary AOM/DSS carcinogen-induced colorectal carcinoma | carcinogen_primary | C57BL/6 (`H-2b`) | `GSE178145` | 6 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `MAMMARY_PYMT` — Primary MMTV-PyMT mammary carcinoma GEMM | primary_gemm | C57BL/6J (`H-2b`) | `GSE196626` | 12 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `MAMMARY_MULTI` — Multi-GEMM untreated in-vivo mammary / TNBC tumor atlas | primary_gemm | FVB/BALB/c/C57BL/6 (`H-2q/H-2d/H-2b`) | `GSE124821` | 175 | linear TPM from UQ-normalized counts and Ensembl 115 exonic_bp |
| `MAMMARY_MM9` — Primary MMTV-PyMT/Myc/Neu mammary GEMM cohort (49 distinct mice) | primary_gemm | Multi-strain (FVB/CAST/MOLF/BL10/BL6) (`H-2q/H-2b/multi`) | `GSE150928` | 49 | linear TPM from full-transcriptome RPKM |
| `SS_SNF5_GEMM` — Primary SS18-SSX synovial sarcoma and Smarcb1-/- mouse tumor GEMM | primary_gemm | C57BL/6 (`H-2b`) | `GSE153856` | 22 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `SS18SSX_GEMM` — Primary SS18::SSX1/2 synovial sarcoma GEMM | primary_gemm | C57BL/6 (`H-2b`) | `GSE269772` | 46 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `NEPC_GEMM` — Primary NPp53SBT2 neuroendocrine & adenocarcinoma prostate GEMM | primary_gemm | C57BL/6 (`H-2b`) | `GSE271053` | 40 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `CCRCC_VHL_GEMM` — Primary Vhl-deficient clear-cell renal cell carcinoma GEMM | primary_gemm | C57BL/6 (`H-2b`) | `GSE275231` | 10 | linear TPM from raw counts and gene_length |
| `RMS_GEMM` — Primary aP2-Cre;SmoM2 and Ptch1-/- rhabdomyosarcoma GEMM | primary_gemm | C57BL/6 (`H-2b`) | `GSE283870` | 8 | author stranded RSEM linear TPM |
| `CSCC_GEMM` — Primary K14-Cre;Trp53 / Wwox cutaneous squamous cell carcinoma GEMM (FACS-sorted tumor cells) | primary_gemm | C57BL/6 (`H-2b`) | `GSE300269` | 5 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `STS_TWIST2_GEMM` — Primary Twist2+ FN-RMS & UPS soft-tissue sarcoma GEMM (FACS-sorted tumor cells) | primary_gemm | C57BL/6 (`H-2b`) | `GSE344298` | 9 | linear TPM from raw counts and Ensembl 115 exonic_bp |

### Pure *in vitro* murine cancer cell-line purity & model-selection panel (7 lines)

| Cell line | Histology | Strain (MHC) | Accession | Samples | Quantification |
| --- | --- | --- | --- | --- | --- |
| `4T1` — 4T1 triple-negative mammary carcinoma cell line | `MAMMARY` | BALB/c (`H-2d`) | `GSE332912` | 3 | author linear TPM |
| `P815` — P815 mastocytoma cell line (native DBA/2 source of P1A/Trap1a) | `MAST` | DBA/2 (`H-2d`) | `GSE181773` | 3 | within-sample linear TPM from FPKM |
| `EO771` — EO771 mammary adenocarcinoma cell line (WT untreated) | `MAMMARY` | C57BL/6 (`H-2b`) | `GSE309307` | 6 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `Hepa1-6` — Hepa1-6 hepatocellular carcinoma cell line (DMSO controls) | `HCC` | C57BL/6L (`H-2b`) | `GSE329164` | 3 | linear TPM from raw counts and Ensembl 115 exonic_bp |
| `ID8` — ID8 ovarian surface epithelial carcinoma cell line (vehicle) | `OV` | C57BL/6 (`H-2b`) | `GSE349387` | 3 | linear TPM from expected counts and Ensembl 115 exonic_bp |
| `GL261_LINE` — GL261 glioma cell line (in-vitro untreated controls) | `GLIOMA` | C57BL/6 (`H-2b`) | `GSE349688` | 3 | author linear TPM |
| `MB49` — MB49 urothelial bladder carcinoma cell line (control medium) | `BLCA` | C57BL/6 (`H-2b`) | `GSE350232` | 3 | author linear TPM |

### Top murine CTAs by peak *in vivo* tumor expression

| Rank | Protein | Sex subset | Mode | Cancer type at peak | Tumor TPM | N TPM | RA peak TPM | Cell lines ≥10× | Qualifying reproductive compartments |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | *Svs5* | `CTA-M` | `lineage_retained` | `NEPC_GEMM` | 61,850.95 | 2.99 | 362,272.66 | — | coagulating_gland  /  seminal vesicle |
| 2 | *Svs4* | `CTA-M` | `lineage_retained` | `NEPC_GEMM` | 60,907.5 | 1.88 | 201,128.4 | — | coagulating_gland  /  seminal vesicle |
| 3 | *Csn2* | `CTA-MF` | `lineage_retained` | `MAMMARY_MM9` | 46,137.37 | 1.26 | 122,488.06 | — | testis  /  lactating_mammary  /  resting_mammary |
| 4 | *Svs6* | `CTA-M` | `lineage_retained` | `NEPC_GEMM` | 11,146.21 | 3.11 | 87,701.33 | — | seminal vesicle |
| 5 | *Wap* | `CTA-F` | `lineage_retained` | `MAMMARY_MULTI` | 9,909.11 | 1.33 | 120,292.37 | — | lactating_mammary  /  resting_mammary |
| 6 | *Aoc1l3* | `CTA-M` | `lineage_retained` | `NEPC_GEMM` | 7,626.65 | 0.24 | 31,000.51 | — | epididymis  /  seminal vesicle |
| 7 | *Sbp* | `CTA-M` | `lineage_retained` | `NEPC_GEMM` | 6,033.11 | 2.3 | 279,428.94 | — | prostate  /  coagulating_gland |
| 8 | *Svs3a* | `CTA-M` | `lineage_retained` | `NEPC_GEMM` | 6,029.9 | 1.16 | 18,096.5 | — | seminal vesicle |
| 9 | *Svs3b* | `CTA-M` | `lineage_retained` | `NEPC_GEMM` | 4,456.99 | 1.22 | 13,886.69 | — | seminal vesicle |
| 10 | *Sva* | `CTA-M` | `lineage_retained` | `NEPC_GEMM` | 4,440.13 | 9.02 | 44,073.75 | — | seminal vesicle |
| 11 | *Spinkl* | `CTA-M` | `lineage_retained` | `NEPC_GEMM` | 2,488.76 | 3.48 | 22,944.83 | — | epididymis  /  seminal vesicle |
| 12 | *Krt42* | `CTA-F` | `ectopic_and_lineage_retained` | `MAMMARY_MULTI` | 2,303.16 | 1.3 | 180.21 | — | lactating_mammary  /  resting_mammary |
| 13 | *Lao1* | `CTA-F` | `lineage_retained` | `MAMMARY_MULTI` | 1,942.71 | 1.38 | 5,365.19 | — | lactating_mammary  /  resting_mammary |
| 14 | *Cst12* | `CTA-MF` | `lineage_retained` | `HGSOC_INVIVO` | 1,372.3 | 2.38 | 1,966.9 | — | testis  /  ovary  /  epididymis |
| 15 | *Col6a6* | `CTA-F` | `ectopic` | `SS_SNF5_GEMM` | 1,192.13 | 3.05 | 78.13 | — | endometrium  /  cervix |

### Historical murine nomination check (`P1A` / `Trap1a`)

| Candidate | Reference gene ID(s) | Mapping | Source(s) | Native obs. | Catalog call | Missing for quantitative CA/RA |
| --- | --- | --- | --- | --- | --- | --- |
| `P1A (Trap1a)` | `ENSMUSG00000051257` | unique | vandeneynde1991, sarma1999 | 6 | `Reproductive Antigen only` | complete_tissue_panel; independent_sample_total; independent_donor_total; measured_negative_or_censored_observations; quantification_reference |

`P1A` (`Trap1a`, `ENSMUSG00000051257`, 224 aa) clears quantitative adult somatic safety across bulk and 5.09M-cell scRNA atlases, reaches strong reproductive (`1,023×` placenta, embryo, testis) and pure `P815` cell-line (`811 TPM`) expression, yet peaks at only `6.26×` across all 32 *in vivo* murine tumor cohorts—classifying `Trap1a` holistically as `Reproductive Antigen only` rather than admitting it to *in vivo* `CTA` (while preserving Sarma et al. 1999 as literature provenance).

## Appendix J. Human malignant cancer cell-line purity panel and cross-species CTA orthology

### Segregated human malignant cancer cell-line panel (1,037 verified lines)

To establish full three-species purity parity alongside canine (`19` lines) and murine (`7` lines) panels without allowing culture drift to grant `CA`/`CTA` admission, OncoRef packages **1,037** verified malignant human cancer cell lines (`human.cell_lines()`, `oncoref/data/species/human/cell-lines.csv`) built by intersecting SHA-256-pinned **HPA v23 `rna_celline.tsv.zip`** (native linear `TPM`) against **DepMap 24Q4 Public `Model.csv`**. All non-cancerous, fibroblast, and normal immortalized lines (`BJ`, `HaCaT`, `HEK293`, `HUVEC/TERT2`, `MCF-10A`, `RPTEC/TERT1`, `hTERT-RPE1`) are strictly excluded, every retained line passes OncoRef's uniform `≤ 2.5%` ectopic OR-share gDNA QC, and multi-copy protein groups are summed canonically inside each cell line.

- **6.2× malignant-cell purity separation:** **`122/257` (`47.5%`)** of replicated human CTAs qualify at `≥ 10× H₀` in pure malignant human cell lines versus **`6/78` (`7.7%`)** of single-sample CTAs (`128/335` total CTAs).

| OncoTree lineage | Verified malignant lines | Share of panel |
| --- | --- | --- |
| Lung | 192 | 18.5% |
| Lymphoid | 135 | 13.0% |
| Esophagus/Stomach | 64 | 6.2% |
| CNS/Brain | 62 | 6.0% |
| Breast | 60 | 5.8% |
| Bowel | 60 | 5.8% |
| Myeloid | 57 | 5.5% |
| Skin | 54 | 5.2% |
| Ovary/Fallopian Tube | 53 | 5.1% |
| Pancreas | 45 | 4.3% |
| Head and Neck | 39 | 3.8% |
| Kidney | 37 | 3.6% |
| Uterus | 31 | 3.0% |
| Bladder/Urinary Tract | 26 | 2.5% |
| Liver | 24 | 2.3% |

### Cross-species CTA orthology across human, dog, and mouse

With independent genome-wide catalogs evaluated natively across **human (`335` CTAs)**, **dog (`102` CTAs)**, and **mouse (`194` CTAs)**, OncoRef quantifies directly how often a `CTA` in one mammal maps to a `CTA` in another ([download full `594`-family ortholog concordance CSV](antigen-whitepaper/cross-species-orthologs.csv)):

| Cross-species orthology regime (union of human, dog & mouse CTAs) | Ortholog families | Biological mechanism |
| --- | --- | --- |
| **Conserved multi-species CTA** | 33 | Independently passes Stage 1 somatic safety AND 10× cancer + reproductive enrichment in ≥2 species (`ANTXRL`, `BTN1A1`/`Btn1a1`, `CCDC182`/`Ccdc182`, `CER1`/`Cer1`, `CHRNG`/`Chrng`, `CSN2`/`Csn2`, `DDI1`/`Ddi1`, `DMRT1`/`Dmrt1`, `DPPA5`, `ENTHD1`/`Enthd1`, `ESX1`/`Esx1`, `FOXL3`/`Foxl3`, `FSCN3`/`Fscn3`, `GK2`/`Gk2`, `H2AP`/`H2ap`, `H2BC1`/`H2bc1`, `HOXB1`/`Hoxb1`, `LUZP4`/`Luzp4`, `MAGEA8`/`Magea8`, `MAGEA9/B`/`Magea9`, `ODF4`/`Odf4`, `PASD1`, `PLAC1`/`Plac1`, `PRAME`, `PRDM14`, `PSMA8`, `RFPL4B`, `TBC1D21`, `TBXT`/`T`, `TCP11X2`/`Tcp11x2`, `TEX19`/`Tex19.1`, `TRIM42`, `TRIML1`) |
| **CTA + conserved RA-only ortholog** | 116 | Conserved germline/reproductive restriction (`RA`) in ≥2 species, with ≥10× tumor reactivation observed in the broader cohort panel of one species (`DPPA5`, `MAGEB18`, `CYLC1`, `ACTL8`, `ADAM2`, `AKAP4`) |
| **Divergent somatic / review gate** | 169 | 1:1 ortholog exists across species, but somatic expression diverges evolutionary or is caught by deeper human single-cell/IHC screens (`HORMAD1`, `DDX43`, `CLDN6`, `IGF2BP1`) |
| **Lineage-specific / paralog-diverged CTA** | 276 | Primate-amplified CT-X/subtelomeric families (`NY-ESO-1`, `SPANX*`, `VCX/Y`, `GAGE*`, `XAGE*`, `CT45A*`, `CT47A*`, `PRAMEF*`, `DUX4`), canine-specific loci, or murine `Gm*`/`Pramel*`/`Mageb*`/`Pbsn`/`Sbp` expansions |

1. **Rapid mammalian lineage amplification of CT-X and ZGA arrays:** Nearly half of human CTAs (`NY-ESO-1`, `SPANX*`, `VCX/Y`, `GAGE*`, `XAGE1A/B`, `CT45A*`, `CT47A*`, `DUX4`, `PRAMEF*`) amplified after primate divergence (`human_cta_with_dog_orth_n = 134 / 335`, `human_cta_with_mouse_orth_n = 164 / 335`), while rodents expanded `Pramel*`, `Mageb*`, and `Sbp`/`Pbsn`.
2. **Conserved boreoeutherian germline/lactation core (`149` families):** Single-copy autosomal and ancient X-linked germline, placental, and milk genes yield **33** conserved multi-species CTAs (`ANTXRL`, `BTN1A1`/`Btn1a1`, `CCDC182`/`Ccdc182`, `CER1`/`Cer1`, `CHRNG`/`Chrng`, `CSN2`/`Csn2`, `DDI1`/`Ddi1`, `DMRT1`/`Dmrt1`, `DPPA5`, `ENTHD1`/`Enthd1`, `ESX1`/`Esx1`, `FOXL3`/`Foxl3`, `FSCN3`/`Fscn3`, `GK2`/`Gk2`, `H2AP`/`H2ap`, `H2BC1`/`H2bc1`, `HOXB1`/`Hoxb1`, `LUZP4`/`Luzp4`, `MAGEA8`/`Magea8`, `MAGEA9/B`/`Magea9`, `ODF4`/`Odf4`, `PASD1`, `PLAC1`/`Plac1`, `PRAME`, `PRDM14`, `PSMA8`, `RFPL4B`, `TBC1D21`, `TBXT`/`T`, `TCP11X2`/`Tcp11x2`, `TEX19`/`Tex19.1`, `TRIM42`, `TRIML1`).
3. **Divergent somatic regulation:** Even among clean 1:1 orthologs, normal-tissue safety diverges in both directions (`HORMAD1`, `DDX43`, `CLDN6`, `IGF2BP1` fail human ultra-deep scRNA/IHC gates while `Sycp1` passes human yet fails adult mouse cerebellar Purkinje cells)—confirming that safety must always be evaluated natively in each species.

<details markdown="1">
<summary>Conserved multi-species CTA and RA-ortholog concordance table (149 families; download full CSV)</summary>

Download all `594` ortholog families: [`cross-species-orthologs.csv`](antigen-whitepaper/cross-species-orthologs.csv).

| Ortholog family | Human call (subset) | Dog call (subset) | Mouse call (subset) | Regime |
| --- | --- | --- | --- | --- |
| `ACCSL` | `CTA` (`CTA-F`) | `absent` | `Reproductive Antigen only` (`RA-MF-only`) | CTA + conserved RA-only ortholog |
| `ACTL7A` | `CTA` (`CTA-M`) | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `ACTL8` | `CTA` (`CTA-MF`) | `Reproductive Antigen only` (`RA-M-only`) | `absent` | CTA + conserved RA-only ortholog |
| `ACTL9` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `ACTRT2` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `ADAD1` | `CTA` (`CTA-MF`) | `Reproductive Antigen only` (`RA-MF-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `ADAM2` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `AKAP4` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `ANKRD60` | `CTA` (`CTA-MF`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `ANTXRL` | `CTA` (`CTA-M`) | `CTA` (`CTA-M`) | `Unsafe` | Conserved multi-species CTA |
| `ARRDC5` | `Unsafe` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-MF-only`) | CTA + conserved RA-only ortholog |
| `BTN1A1` | `CTA` (`CTA-P`) | `Unsafe` | `CTA` (`CTA-MF`) | Conserved multi-species CTA |
| `C10ORF120` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `absent` | CTA + conserved RA-only ortholog |
| `C12ORF50` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `absent` | CTA + conserved RA-only ortholog |
| `C16ORF90` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `absent` | CTA + conserved RA-only ortholog |
| `C2ORF78` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `absent` | CTA + conserved RA-only ortholog |
| `C3ORF22` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `absent` | CTA + conserved RA-only ortholog |
| `CAPZA3` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `CBY2` | `CTA` (`CTA-MF`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `CCDC116` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `CCDC166` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `CCDC179` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `CCDC182` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `CCDC185` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `CCDC27` | `CTA` (`CTA-MF`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-MF-only`) | CTA + conserved RA-only ortholog |
| `CCDC63` | `CTA` (`CTA-MF`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `CCER1` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `CCT8L2` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `absent` | CTA + conserved RA-only ortholog |
| `CER1` | `CTA` (`CTA-P`) | `Other:Expression` | `CTA` (`CTA-P`) | Conserved multi-species CTA |
| `CHRNG` | `Unsafe` | `CTA` (`CTA-P`) | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `CIMAP1A` | `CTA` (`CTA-M`) | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `CIMIP4` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Other:Review` | CTA + conserved RA-only ortholog |
| `CSN2` | `CTA` (`CTA-F`) | `CTA` (`CTA-MF`) | `CTA` (`CTA-MF`) | Conserved multi-species CTA |
| `CSTL1` | `Other:Expression` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `CTAG2` | `CTA` (`CTA-MF`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `CYLC1` | `Reproductive Antigen only` (`RA-MF-only`) | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `DDI1` | `CTA` (`CTA-M`) | `Unsafe` | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `DEFB112` | `CTA` (`CTA-M`) | `Other:Review` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `DEFB123` | `CTA` (`CTA-M`) | `Unsafe` | `Reproductive Antigen only` (`RA-MF-only`) | CTA + conserved RA-only ortholog |
| `DEFB126` | `CTA` (`CTA-M`) | `Other:Review` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `DEFB128` | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |
| `DEFB129` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `DMRT1` | `CTA` (`CTA-M`) | `CTA` (`CTA-M`) | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `DMRTC2` | `CTA` (`CTA-MF`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `DPPA5` | `CTA` (`CTA-MF`) | `CTA` (`CTA-MF`) | `absent` | Conserved multi-species CTA |
| `DPRX` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-F-only`) | `absent` | CTA + conserved RA-only ortholog |
| `DUSP21` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `ENTHD1` | `Unsafe` | `CTA` (`CTA-M`) | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `ESX1` | `CTA` (`CTA-M`) | `Other:Expression` | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `FAM187B` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `FAM47C` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `FMR1NB` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `FOXL3` | `CTA` (`CTA-M`) | `absent` | `CTA` (`CTA-MF`) | Conserved multi-species CTA |
| `FSCB` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `FSCN3` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-MF-only`) | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `GARIN5B` | `CTA` (`CTA-M`) | `Other:Review` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `GK2` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `GLIPR1L2` | `Unsafe` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `H2AP` | `CTA` (`CTA-M`) | `absent` | `CTA` (`CTA-MF`) | Conserved multi-species CTA |
| `H2BC1` | `CTA` (`CTA-M`) | `Unsafe` | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `HDGFL1` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `HMGB4` | `CTA` (`CTA-M`) | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `HORMAD1` | `Unsafe` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `HOXB1` | `CTA` (`CTA-P`) | `Other:Expression` | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `IQCA1L` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `IQCF6` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `IZUMO3` | `Unsafe` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `KHDC3L` | `CTA` (`CTA-F`) | `Reproductive Antigen only` (`RA-F-only`) | `absent` | CTA + conserved RA-only ortholog |
| `LCN9` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `LELP1` | `CTA` (`CTA-M`) | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `LIPI` | `Unsafe` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `LRCOL1` | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |
| `LRRC52` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `LRRIQ4` | `CTA` (`CTA-M`) | `Other:Review` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `LUZP4` | `CTA` (`CTA-M`) | `CTA` (`CTA-M`) | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `LYPD4` | `CTA` (`CTA-MF`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `LYZL1` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `MAGEA1` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-F-only`) | CTA + conserved RA-only ortholog |
| `MAGEA10` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-MF-only`) | CTA + conserved RA-only ortholog |
| `MAGEA2` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-P-only`) | CTA + conserved RA-only ortholog |
| `MAGEA8` | `CTA` (`CTA-M`) | `absent` | `CTA` (`CTA-P`) | Conserved multi-species CTA |
| `MAGEA9` | `CTA` (`CTA-M`) | `absent` | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `MAGEB18` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `MAGEB4` | `CTA` (`CTA-M`) | `Other:Review` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `MAGEC2` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `MBD3L2` | `CTA` (`CTA-P`) | `absent` | `Reproductive Antigen only` (`RA-F-only`) | CTA + conserved RA-only ortholog |
| `MEIOC` | `Unsafe` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `MEIOSIN` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Other:Expression` | CTA + conserved RA-only ortholog |
| `MROH2B` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Other:Review` | CTA + conserved RA-only ortholog |
| `MROH9` | `Unsafe` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `NUTM1` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `NXF3` | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |
| `ODF1` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Other:Review` | CTA + conserved RA-only ortholog |
| `ODF4` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `OOSP2` | `CTA` (`CTA-MF`) | `absent` | `Reproductive Antigen only` (`RA-F-only`) | CTA + conserved RA-only ortholog |
| `PASD1` | `CTA` (`CTA-M`) | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | Conserved multi-species CTA |
| `PATE1` | `CTA` (`CTA-M`) | `Other:Review` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `PATE3` | `CTA` (`CTA-M`) | `Other:Review` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `PKDREJ` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `PLAC1` | `CTA` (`CTA-M`) | `absent` | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `PRAME` | `CTA` (`CTA-MF`) | `CTA` (`CTA-MF`) | `absent` | Conserved multi-species CTA |
| `PRDM14` | `CTA` (`CTA-P`) | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | Conserved multi-species CTA |
| `PRR19` | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |
| `PRR27` | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |
| `PRSS58` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `PSMA8` | `CTA` (`CTA-M`) | `CTA` (`CTA-MF`) | `Unsafe` | Conserved multi-species CTA |
| `RBM46` | `Other:Review` | `Reproductive Antigen only` (`RA-MF-only`) | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |
| `RBMXL2` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `RBMY1A1` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `REDIC1` | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |
| `RFPL4B` | `CTA` (`CTA-M`) | `CTA` (`CTA-F`) | `Reproductive Antigen only` (`RA-P-only`) | Conserved multi-species CTA |
| `RFX8` | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |
| `RNASE11` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `RNF151` | `CTA` (`CTA-M`) | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `SMCP` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `SPACA3` | `Unsafe` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `SPACA7` | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |
| `SPAG11A` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `SPAG11B` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `SPATA19` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `SPEM2` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `SPMIP9` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `STK31` | `Unsafe` | `CTA` (`CTA-MF`) | `Reproductive Antigen only` (`RA-MF-only`) | CTA + conserved RA-only ortholog |
| `SYCP1` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Unsafe` | CTA + conserved RA-only ortholog |
| `TBC1D21` | `CTA` (`CTA-M`) | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | Conserved multi-species CTA |
| `TBXT` | `CTA` (`CTA-F`) | `Other:Expression` | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `TCP11X2` | `CTA` (`CTA-M`) | `absent` | `CTA` (`CTA-M`) | Conserved multi-species CTA |
| `TEKTL1` | `Unsafe` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `TEX19` | `CTA` (`CTA-M`) | `absent` | `CTA` (`CTA-MF`) | Conserved multi-species CTA |
| `TEX36` | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |
| `TEX38` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-MF-only`) | CTA + conserved RA-only ortholog |
| `TEX44` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `TEX55` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-MF-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `TGIF2LX` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `absent` | CTA + conserved RA-only ortholog |
| `TMEM239` | `CTA` (`CTA-M`) | `Other:Review` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `TMEM270` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `TPD52L3` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `absent` | CTA + conserved RA-only ortholog |
| `TPTE` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `TRIM42` | `CTA` (`CTA-MF`) | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | Conserved multi-species CTA |
| `TRIM60` | `CTA` (`CTA-MF`) | `absent` | `Reproductive Antigen only` (`RA-F-only`) | CTA + conserved RA-only ortholog |
| `TRIML1` | `CTA` (`CTA-M`) | `CTA` (`CTA-MF`) | `Reproductive Antigen only` (`RA-M-only`) | Conserved multi-species CTA |
| `TRIML2` | `Unsafe` | `CTA` (`CTA-MF`) | `Reproductive Antigen only` (`RA-P-only`) | CTA + conserved RA-only ortholog |
| `TXNDC8` | `CTA` (`CTA-M`) | `absent` | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `UBQLN3` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | CTA + conserved RA-only ortholog |
| `UBTFL1` | `CTA` (`CTA-P`) | `absent` | `Reproductive Antigen only` (`RA-P-only`) | CTA + conserved RA-only ortholog |
| `VRTN` | `CTA` (`CTA-F`) | `Reproductive Antigen only` (`RA-F-only`) | `Reproductive Antigen only` (`RA-P-only`) | CTA + conserved RA-only ortholog |
| `WBP2NL` | `Unsafe` | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |
| `WFDC10A` | `CTA` (`CTA-M`) | `Reproductive Antigen only` (`RA-M-only`) | `absent` | CTA + conserved RA-only ortholog |
| `ZNRF4` | `Reproductive Antigen only` (`RA-M-only`) | `Reproductive Antigen only` (`RA-M-only`) | `CTA` (`CTA-M`) | CTA + conserved RA-only ortholog |

</details>

### Programmatic Python and CLI reference

```python
from oncoref import antigens, canine, human, mouse

antigens.summary()  # human (335 CTAs, 1,037 lines), dog (102, 19), mouse (194, 7)
female_safe_ctas = antigens.table("CTA", sex="female", ectopic_only=True)
pregnancy_only = antigens.table("CTA-P")
dog_ctas = antigens.table("CTA", species="dog", ectopic_only=True, replicated_only=True)
mouse_ctas = antigens.table("CTA", species="mouse")
human.cell_lines()  # 1,037 verified malignant human cancer cell lines
```

```sh
oncoref antigens summary
oncoref antigens list --sex female --ectopic-only
oncoref antigens explain PRAME --species dog --sex female
oncoref antigens explain AMELX --species human
```

[gtex]: https://gtexportal.org/home/downloads/adult-gtex
[hpa]: https://v23.proteinatlas.org/about/download
[dice]: https://pmc.ncbi.nlm.nih.gov/articles/PMC6289654/
[monaco]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107011
[census]: https://chanzuckerberg.github.io/cellxgene-census/
[siletti]: https://doi.org/10.1126/science.add7046
[collin]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE155683
[home]: audits/unmeasured-home-panels-20261122/index.md
[tcga]: https://www.cancer.gov/ccg/research/genome-sequencing/tcga
[treehouse]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294351
[target]: https://ccgdata.cancer.gov/programs/target
[beat]: https://portal.gdc.cancer.gov/projects/BEATAML1.0-COHORT
[pbta]: https://doi.org/10.1016/j.xgen.2023.100340
[mmrf]: https://portal.gdc.cancer.gov/projects/MMRF-COMMPASS
[cgci]: https://portal.gdc.cancer.gov/projects/CGCI-BLGSP
[cll]: https://data.broadinstitute.org/cllmap/downloads.html
[follicles]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107746
[petropoulos]: https://doi.org/10.1016/j.cell.2016.03.023
[tyser]: https://doi.org/10.1038/s41586-021-04158-y
[mole]: https://doi.org/10.1038/s41467-021-23758-w
