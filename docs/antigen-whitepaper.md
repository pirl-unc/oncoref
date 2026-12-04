# Cancer-selective and cancer–testis antigens in OncoRef

Quantitative multi-assay definition, adult normal-tissue safety screening, and cross-species classification across human, dog, and mouse

**December 2026** · **OncoRef v1.60.1** · [Download PDF](antigen-whitepaper/oncoref-antigen-whitepaper.pdf) · [Compact LaTeX Preprint PDF](preprint/oncoref-antigen-preprint.pdf) · [Interactive Explorer](antigen-explorer.html) · [Multi-species Whitepaper](species-antigen-whitepaper.md)

## Abstract

Published studies disagree on which proteins qualify as cancer–testis antigens (CTAs). Some require expression confined to testis and tumors. Others allow expression in ovary or placenta. [Hofmann et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2603434/) · [Comparison of three published lists](#three-published-cta-gene-lists).

OncoRef first screens for expression in healthy adult organs and immune cells. Among proteins that pass, a **cancer antigen (CA)** shows enrichment in at least one tumor and a **reproductive antigen (RA)** shows enrichment in a reproductive tissue or developing embryo. Each comparison uses the protein’s own non-reproductive adult reference. A protein that qualifies in both is a CTA, regardless of prior literature nominations.

> **CTA = CA ∩ RA**

Using each species’ own expression data, OncoRef classifies **19,893** human, **20,082** dog and **21,433** mouse protein groups. In humans, **53** qualify only in cancer, **146** only in reproduction and **322** in both. The healthy-tissue screen flags **18,256** as Unsafe. The remaining **1,116** are Other.

In a retrospective comparison, OncoRef flagged the primary targets in **2 of 2** regimens with documented grade 4–5 target-related injury and retained **5 of 5** tolerated CTA examples. Some outcomes informed curation. Withholding clinical organ-clearance evidence moved *CTAG2* from CTA to review. [Clinical comparison](#retrospective-clinical-concordance-in-tcr-t-and-tcr-bispecific-trials) · [*CTAG2* replay](#appendix-a-ctag2-and-the-rare-cell-review-gate).

<a id="how-oncoref-assigns-antigen-labels-in-humans-dogs-and-mice"></a>

## Graphical abstract

[![Tissue RNA bars, a mouse kidney single-cell map, protein staining, the human Unsafe screen, twelve human examples plotted against the enrichment cutoffs, and released counts by species.](antigen-whitepaper/graphical-abstract.png)](antigen-whitepaper/graphical-abstract.png)

The three examples show human *PRDM9* RNA in selected tissues, individual mouse kidney cells and human protein staining. Each dot is one cell from Tabula Muris. Teal marks proximal straight tubule cells. Brown marks stained membranes in the micrograph. [HPA measurements](audits/antigen-evidence-review-20261118/hpa-assay-measurements.csv.gz) · [Tabula Muris cell coordinates](https://github.com/czbiohub-sf/tabula-muris/blob/dedd8352d4348150e199162f966f7442976acdd3/00_data_ingest/03_tissue_annotation_csv/Kidney_droplet_annotation.csv) · [Micrograph by M. Urezkova](https://commons.wikimedia.org/wiki/File:HER2_IHC_happy_stain.png) ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).

| Species | Tissue RNA examples | Single-cell RNA examples | Protein evidence |
|---|---|---|---|
| Human | [GTEx][gtex], [HPA][hpa] | [HPA][hpa], [CELLxGENE][census] | [HPA immunohistochemistry][hpa] |
| Dog | [Bgee](https://www.bgee.org/), [multi-organ atlas][organ-atlas] | [Circulating leukocytes](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225599) | [38-tissue mass spectrometry](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000099744) |
| Mouse | [Bgee](https://www.bgee.org/), [multi-organ atlas][organ-atlas] | [Tabula Muris](https://doi.org/10.1038/s41586-018-0590-4) | [MGI GXD immunohistochemistry and immunoblot](https://www.informatics.jax.org/expression.shtml) |

[organ-atlas]: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE219045

### Human evidence in the figure

| Evidence | What it tells us | Sources |
|---|---|---|
| Healthy tissue and immune-cell RNA | For each protein group, OncoRef uses the highest supported RNA level across non-reproductive adult tissues and immune cells. It excludes thymus and uses a minimum of 1 TPM. [How tissue levels are calculated](#categories) | [GTEx v11][gtex], [Human Protein Atlas (HPA) v23][hpa], [DICE][dice], [Monaco et al.][monaco] |
| Normal cell and tissue panels | Which cell types express the protein at levels that bulk tissue can obscure? | [HPA single-cell clusters][hpa], [CELLxGENE Census][census], [Siletti brain atlas][siletti], [Collin cornea atlas][collin], [specialized adult tissue panels][home] |
| Tumor RNA | Does any tumor specimen reach 10 times that healthy RNA level? Specimens include resections, biopsies, blood and marrow. | [TCGA][tcga] and other tumors in [Treehouse][treehouse], [TARGET][target], [Beat AML][beat], [OpenPBTA][pbta], [CoMMpass][mmrf], [CGCI Burkitt lymphoma][cgci], [CLLmap][cll]. [All 135 cohorts and their sources](#human-tumor-rna-sources) |
| Reproductive and embryo RNA | How much RNA is present in gonads, placenta and embryonic lineages? | [GTEx][gtex], [HPA][hpa], [ovarian follicles][follicles], [Petropoulos][petropoulos] and [Tyser][tyser] embryo atlases. [Molè et al.][mole] provide additional developmental context. |
| Protein staining | Which healthy cells stain? Among tumor patients assessed, how many stain positive? | [HPA normal tissue and pathology assays][hpa]. [Scoring and patient counts](hpa-cancer-reference.md) |

Bulk RNA flagged **17,507** human protein groups as Unsafe. Other evidence flagged **749** more. The figure includes [*TTN*](antigen-explorer.html?gene=TTN), [*INS*](antigen-explorer.html?gene=INS) and [*ERBB2*](antigen-explorer.html?gene=ERBB2) as examples. Reliable negative staining can raise the RNA cutoff for the same tissue. [Human screening thresholds](#evidence-sources-and-native-tpm-coverage) · [Dog and mouse sources](species-antigen-whitepaper.md) · [Versioned source files](#versioned-source-files).

*[Interactive antigen explorer](antigen-explorer.html) · [Antigen preprint (full paper & PDF)](preprint/index.md) · [Multi-species whitepaper](species-antigen-whitepaper.md) · [Tissue injury hierarchy](tissue-hierarchy.md) · [Data & downloads](antigen-data.md)*

<p class="section-nav"><strong>Jump to:</strong> <a href="#goals-and-high-level-conceptual-architecture">Goals &amp; architecture</a> · <a href="#categories">Categories</a> · <a href="#why-bulk-rna-alone-is-insufficient">Multi-assay safety</a> · <a href="#retrospective-clinical-concordance-in-tcr-t-and-tcr-bispecific-trials">Retrospective clinical concordance</a> · <a href="#decision-tree-attrition-and-the-10-enrichment-rule">Decision tree, 10× &amp; purity</a> · <a href="#published-cta-oncofetal-and-placental-lists">Published lists</a> · <a href="#peak-tumor-expression-and-edge-cases">Top tumor targets</a> · <a href="#tissue-injury-tiers-patient-profiles-and-sex-restricted-ctas">Sex-restricted CTAs</a> · <a href="#comparative-multi-species-framework-human-dog-and-mouse">Multi-species</a> · <a href="#methods-protein-grouping-sources-and-thresholds">Methods</a> · <a href="#reproducing-the-catalog-and-downloads">Reproducibility &amp; downloads</a> · <a href="#appendices">Case studies</a></p>

## Goals and high-level conceptual architecture

1. **Check healthy tissues.** A tumor can strongly express a protein that healthy cells also need. OncoRef checks bulk tissue RNA, individual cell populations, activated immune cells and protein measurements. Each assay has its own cutoffs.
2. **Check whether the evidence identifies the protein.** Missing normal-tissue coverage, ambiguous reads or extensive sequence overlap can leave a group in Other. Only tumors sampled *in vivo* can support a CA call.
3. **Compare tumor and reproductive expression.** Either can qualify on its own. A group that qualifies in both is a CTA regardless of its literature history. The catalog records whether a tumor retained expression typical of its tissue of origin. For example, prostate tumors can retain expression of *SEMG2*. [*SEMG2* record](antigen-explorer.html?gene=SEMG2) · [Prostate adenocarcinoma cohort (PRAD)](#prostate-adenocarcinoma-prad).
4. **Apply the patient’s organ profile.** After classification, users can filter candidates by the organs a patient has and wants to protect.

![Steps from protein sequence to antigen label](antigen-whitepaper/antigen-screening-steps.png)

*Figure 1.* Within each species, OncoRef groups identical proteins, checks healthy tissues and assesses tumor and reproductive enrichment. Patient organ preferences apply after classification.

![Screening outcomes in humans, dogs and mice](antigen-whitepaper/species-screening-outcomes.png)

*Figure 2.* Each bar represents one species’ protein groups. Bar segments show the share assigned at each step. The counts at right give the three candidate categories.

## Categories

The five released categories are **Unsafe, Other, CA only, RA only and CTA**. The inclusive CA and RA counts each include CTA.

- **Unsafe** (18,256) groups have normal-tissue or immune-cell evidence that meets an exclusion rule.
- **Other** (1,116) groups either lack sufficient evidence to resolve a call or fall below both enrichment thresholds.
- **Cancer antigen** (CA, 375 groups) requires at least one qualifying tumor specimen after the eligibility checks.
- **Reproductive antigen** (RA, 468 groups) requires qualifying expression in reproductive tissue or a supported developmental lineage. A specified germ-cell assay can also establish membership.
- **Cancer–testis antigen** (CTA, 322 groups) requires both CA and RA membership.

For each protein, OncoRef compares tumor and reproductive RNA against the same healthy adult reference. It takes the larger of the normal and disposable tissue measurements, with a floor of 1 TPM.

> **Healthy reference = max(normal RNA, disposable-tissue RNA, 1 TPM)**
>
> **Qualifying RNA abundance ≥ 10 × healthy reference**

The normal RNA term is the highest supported donor 95th percentile across vital, protected and manageable organs and sorted immune subsets. The disposable tissue term covers selected tissues such as tonsil and gallbladder. Thymus and reproductive tissues are excluded from the reference.

![Antigen classification overview](audits/target-selection-20261110/rebuild/summary/classification-overview.png)

*Figure 3.* The overlap of CA and RA contains **322** CTAs. Across both sets there are **521** distinct candidate groups.

> [!IMPORTANT]
> These classifications are expression- and sequence-screening calls, not clinical target certifications. Translation efficiency, proteasomal processing, peptide–MHC presentation, surface topology, and receptor-specific off-target cross-reactivity require direct experimental validation.

## Why bulk RNA alone is insufficient

Relying on bulk tissue RNA medians or P95 summaries alone leaves fatal normal-tissue blind spots. OncoRef layers seven complementary normal-tissue modalities so each assay covers the structural blind spots of the others:

- **Paired bulk RNA atlases and sorted/activated immune panels.** Bulk RNA removes ubiquitously expressed housekeeping genes, but individual atlases differ in organ sampling and postmortem artifacts. Pairing deconvolved GTEx v11 donor P95s (after stoichiometric multiplex-bleed removal) with HPA v23 biopsies and brain subregions prevents single-atlas gaps from reading as silence, while sorted and stimulated leukocyte subsets (`HPA`, `DICE`, `Monaco` in human; `ImmGen`, `LPS`/`IL-4` BMDM, `IL-15`/`IL-2` NK and Treg panels in mouse; `GSE225599` scRNA + activated-TIL gates in dog) catch effector transcripts diluted in whole blood.
- **Single-cell clusters and consortium-deduplicated rare-cell UMI atlases.** Bulk RNA averages across millions of cells, diluting a transcript expressed at `50 TPM` inside `1%–3%` of a vital cell population (such as alveolar type 2 pneumocytes, cardiac myocytes, ocular melanocytes, or cortical neurons) below `1 TPM`. Single-cell cluster `nTPM` (`HPA`, adult cornea `GSE155683`) and donor-resolved `UMI` atlases (`CELLxGENE Census` + `Siletti` brain; `Tabula Muris`; `GSE225599`) catch these localized risks. Requiring `≥2` UMIs per cell replicated across independent studies and donors avoids discarding real targets over droplet ambient soup, while intronic nuclear `snRNA-seq` readthrough (*PLAC1*, *DUX4*) is separated from genuine cytoplasmic mRNA (*MAGEA12*).
- **Normal-tissue protein staining (`IHC`) and quantitative proteomics.** Steady-state mRNA does not always mirror protein abundance: long-lived structural proteins persist at modest transcript levels, whereas untranslated chromatin leakage (*LALBA* in spermatids; *PRAME* in adrenal fibroblasts) produces `4–12 TPM` RNA with zero detectable protein. Reliable positive HPA immunohistochemistry (or `>25–50 ppm` canine tissue TMT proteomics / murine `GXD` `TS28` staining) independently marks a protein `Unsafe`, whereas routine negative human IHC provides calibrated headroom (`2×` Approved, `4×` Supported, `8×` Enhanced) above low bulk RNA.
- **Specialized adult home-tissue panels and monogenic chemosensory GPCR guards.** Standard multi-organ atlases omit mineralized bone, dental pulp, hair cortex, olfactory sensory neurons, and taste buds. Integrating SHA-256-pinned adult bone and olfactory panels excludes ceiling-violating proteins (*SP7* `193 TPM` in mandible bone; *GFY* in `94.1%` of mature olfactory neurons) as `Unsafe`, while holding unscreened micro-niches (*DSPP*) and monogenic chemosensory GPCRs (`OR*`, `TAS1R*`, `TAS2R*`, `VN1R*`) out of `CA`/`CTA`.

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

Across **16** curated regimens, the primary targets in **2/2** examples with documented grade 4–5 target-related injury were Unsafe. **5/5** tolerated CTA examples retained CTA status, and **3** other tolerated regimens had Unsafe primary targets. These comparisons use a retrospective panel.

The baseline replay reproduced all 19,893 released classifications. Disabling the clinical organ-clearance layer, including its coupled CTAG2 locus attribution, changed one call. CTAG2 moved from CTA to Other:Review. Both regimens with fatal injury still had Unsafe primary targets. Four of the five tolerated CTA examples retained CTA status, and the three other tolerated regimens still had Unsafe primary targets. Withholding one product’s ledger entries at a time gave the same result. Removing lete-cel evidence moved CTAG2 to Other:Review while NY-ESO-1 stayed CTA. The held-out unit in a future evaluation should therefore be the product or receptor, with a dated policy and evidence cutoff fixed before outcomes become available. This replay retains previously calibrated assay rules. No independent held-out clinical result is available here. [Per-regimen calls and clearance provenance](antigen-whitepaper/clinical-clearance-ablation.csv).

[Appendix A. CTAG2 and the rare-cell review gate](#appendix-a-ctag2-and-the-rare-cell-review-gate) · [Appendix C. Clinical regimens and receptor-specific outcomes](#appendix-c-clinical-regimens-and-receptor-specific-outcomes).

![Clinical response or relapse-free survival versus normal-tissue signal](antigen-whitepaper/clinical-response-vs-normal-expression.png)

*Figure 5.* Clinical response across 16 retrospective regimens, with post-transplant relapse-free survival shown for the AML study. The dashed line marks the normal-tissue expression ceiling. The gray band identifies regimens with zero reported response or pending results.

![Normal-tissue assays and clinical clearance for each regimen](antigen-whitepaper/clinical-assay-attribution.png)

*Figure 6.* Each row is one regimen. Crosses mark an Unsafe finding, checkmarks identify staining or clinical evidence used in curation, and exclamation marks flag sequence similarity. The right column gives the observed clinical outcome.

## Decision tree, attrition, and the 10× enrichment rule

The normal-tissue and eligibility checks leave **833** human protein groups for comparison. **521** qualify as cancer antigens, reproductive antigens or both.

![Qualifying tumor samples per human CA-only or CTA protein group](antigen-whitepaper/tumor-sample-support.png)

*Figure 7.* One qualifying tumor sample supports 74 of 322 CTAs and 20 of 53 CA-only groups. The remaining groups have support from two or more samples. [Tumor ranking table](antigen-whitepaper/tumor-ranks.csv).

![Cumulative distribution of reproductive enrichment by released category](antigen-whitepaper/reproductive-fold-distribution.png)

*Figure 8.* The curves show the fraction of protein groups at or below each reproductive fold value among the 908 groups measured on both axes. The dashed line marks 10×. The other 18,985 groups have at least one missing fold measurement, including all 18,256 Unsafe groups.

![Tumor and reproductive enrichment for 908 measured human protein groups](antigen-whitepaper/joint-enrichment.png)

*Figure 9.* Each point is one group. LIPJ reaches 17.43× in tumor and 9.64× in testis. Three CTAs below the bulk reproductive threshold qualify through a germ-cell assay rule. Four RA-only olfactory receptors above the tumor threshold lack coverage of normal olfactory epithelium. [Assay adjudications](audits/assay-boundary-near-self-20261123/index.md).

Each protein group carries one released category. Unresolved proposals appear alongside it with a reason, date and sources. [Appendix B. TRIM49 and a pending retinal adjudication](#appendix-b-trim49-and-a-pending-retinal-adjudication) · [Pending reviews](antigen-explorer.html#pending).

![OncoRef classification decision tree](audits/target-selection-20261110/rebuild/summary/decision-tree.png)

*Figure 10.* Exact classification decision tree showing every binary gate, precedence order, and historical baseline leaf count across the coding proteome.

![Proteome-wide attrition across screening gates](audits/target-selection-20261110/rebuild/summary/funnel-all.png)

*Figure 11.* Sequential attrition across screening gates, assigning each excluded protein once at its first failing gate. The broken x-axis above 3,000 keeps post-bulk filters readable. [Baseline step counts (CSV)](audits/target-selection-20261110/rebuild/summary/funnel-all.csv).

The following plots show the **908** groups with complete healthy-panel measurements. These include **75** groups held in Other. A group can cross the expression threshold while its normal-cell coverage or locus attribution is still unresolved.

![Cancer enrichment relative to the healthy adult baseline](audits/target-selection-20261110/rebuild/summary/cancer-enrichment.png)

*Figure 12.* Cancer enrichment (<span class="cat cat-ca">CA</span>) across compared protein groups (values below 0.05 TPM clipped to the axis floor).

![Reproductive and developmental enrichment relative to the healthy adult baseline](audits/target-selection-20261110/rebuild/summary/reproductive-enrichment.png)

*Figure 13.* Reproductive and developmental enrichment (<span class="cat cat-ra">RA</span>) against the identical healthy adult baseline (values below 0.05 TPM clipped to the axis floor).

Exclusive category and locus counts across the current `oncoref.target-selection.2026-11-27.1` catalog:

| Exclusive category | Protein records | Member loci |
| --- | --- | --- |
| CTA | 322 | 354 |
| Cancer Antigen only | 53 | 59 |
| Other:Expression | 285 | 292 |
| Other:Review | 737 | 738 |
| Other:Sequence | 48 | 50 |
| Other:Unscreened tissue | 46 | 46 |
| Reproductive Antigen only | 146 | 147 |
| Unsafe | 18,256 | 18,413 |

The catalog records whether tumor expression arises outside the normal reproductive tissue of origin. Cultured cell lines can help interpret a tumor signal. Cancer membership requires a qualifying *in vivo* witness. [Appendix D. Tumor lineage, assay attribution and anatomical coverage](#appendix-d-tumor-lineage-assay-attribution-and-anatomical-coverage).

![Ectopic and lineage-retained tumor expression by species](antigen-whitepaper/tumor-lineage-activation.png)

*Figure 14.* Tumor expression can occur outside the source organ, in the corresponding lineage, or in both. Counts are protein groups.

![Mouse expression in tumors compared with pure cancer cell lines](antigen-whitepaper/mouse-tumors-and-cell-lines.png)

*Figure 15.* High expression in a graft paired with low expression in cultured cancer cells can reflect infiltrating immune cells. The comparison includes nine pure mouse cancer cell lines.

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

### The broader literature curation

OncoRef maps **149** curated papers across four antigen families: classical CTA / cancer–germline catalogs, oncofetal / DUX4 / early-embryo programs, placental and reproductive catalogs, and focused single-gene or tumor-vasculature studies. Literature citations are provenance metadata; a published nomination never overrides normal-tissue expression.

Retention tracks how strictly each paper screened healthy tissues. Focused modern CTA and DUX4 studies (`Seager et al. 2024`, `Chew et al. 2019`, `Carter et al. 2023`, `Loriot et al. 2025`) retain **34%–67% CTAs**, whereas broad germ-cell, microarray, ZGA, and cancer–placenta lists (`Bruggeman et al. 2018`, `Smith et al. 2023`, `Jamin et al. 2021`, `Bradley et al. 2020`) are **92%–100% `Unsafe`** under modern adult somatic screening.

![Published CTA, oncofetal, and placental lists under OncoRef screening](audits/target-selection-20261110/rebuild/summary/literature-sources-retention.png)

*Figure 20.* Share of mapped protein groups (`n` shown per study) retained as <span class="cat cat-cta">CTA</span>, <span class="cat cat-ca">CA only</span>, or <span class="cat cat-ra">RA only</span> versus assigned to <span class="cat cat-other">Other</span> or <span class="cat cat-unsafe">Unsafe</span>. [Full 149-source table (CSV)](audits/target-selection-20261110/rebuild/summary/literature-sources.csv).

### Human CTA literature overlap

![Three-way Venn diagram of human CA, RA and published CTA or cancer-germline nominations. The entire CA and RA intersection is OncoRef CTA.](antigen-whitepaper/literature-cta-overlap.png)

*Figure 21.* **OncoRef CTA = CA ∩ RA**, regardless of literature membership. The teal region includes 245 groups nominated in the curated CTA or cancer-germline sources and 77 without a nomination in those sources. The dashed circle counts each mapped protein group once when any member gene has a nomination. Region counts are exact and circle areas are schematic. [Protein groups and source DOIs](antigen-whitepaper/literature-cta-overlap.csv) · [Source classifications](audits/target-selection-20261110/rebuild/summary/literature-sources.csv).

The broader analysis below also includes placental and oncofetal nominations. Across those sources, **360** of **2,233** published nominations meet CA or RA criteria and **1,873** fall outside both sets.

![Attrition of published CTA and oncofetal nominations](audits/target-selection-20261110/rebuild/summary/funnel-published.png)

*Figure 22.* Sequential attrition of **2,233** published CTA/oncofetal nominations through the same gates, leaving **360** candidates. [Baseline step counts (CSV)](audits/target-selection-20261110/rebuild/summary/funnel-published.csv).

## Peak tumor expression and edge cases

Across the **521** candidate union, **149** protein groups reach **≥100 TPM** in at least one QC-passing tumor sample, **28** reach **≥1,000 TPM**, and **132** have **≥10 known independent patients** crossing the `10×` cutoff. Median peak tumor expression is **71.47 TPM** for `CTA` and **39.77 TPM** for `CA only`.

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

Biological <span class="cat cat-cta">CTA</span>, <span class="cat cat-ca">CA</span>, and <span class="cat cat-ra">RA</span> labels record where a protein is expressed, not what a particular patient can safely lose. Default biological sets leave reproductive tissues unprotected until you opt in. Downstream patient profiles (`female-patient`, `male-patient`, lactation, pregnancy, or custom overrides) mark each compartment as <span class="cat cat-protect">Protect</span>, <span class="cat cat-loss">Accept loss</span>, or <span class="cat cat-absent">Absent</span> ([rules and limits](host-selection.md)). Protecting testis narrows the **322** biological CTAs to **74** retained candidates; pregnancy leaves **0** retained (**140** unresolved due to incomplete developmental coverage, **182** excluded by expression in a protected organ).

![Patient anatomy and organ-loss choices across profiles](audits/target-selection-20261110/rebuild/summary/host-profiles-matrix.png)

*Figure 23.* Compartment choices (<span class="cat cat-protect">Protect</span>, <span class="cat cat-loss">Accept loss</span>, <span class="cat cat-absent">Absent</span>, or unprotected) across standard patient profiles.

![Patient-profile screening outcomes for biological CTAs](audits/target-selection-20261110/rebuild/summary/host-profiles-outcomes.png)

*Figure 24.* Downstream screening outcomes across biological CTAs under each patient profile. Filtering a candidate out for one patient narrows the target list and expands the peptide-subtraction background without relabeling its biological <span class="cat cat-cta">CTA</span> identity.

### Sex-restricted reproductive antigens and cross-sex CTAs

Because male and female reproductive organs are anatomically distinct, an antigen restricted to one sex's reproductive tract has no normal target organ in non-pregnant, non-lactating patients of the opposite sex. Crucially, `HostContext` (`oncoref.host_context`) uses the **same `Protected` + negative-IHC calibration as Stage 1 somatic safety (`8.0 TPM / 8.0 nTPM` base ceiling, raised `2×` to `16.0 TPM / 16.0 nTPM` in human compartments where routine IHC is `not_detected`)**—empirically anchored by the Clinical TCR Gold Standard (`IMA203` on *PRAME* at `10.93 TPM` adrenal / `12.0 nTPM` heart fibroblasts with negative IHC and `0` organ toxicity at `52.5%` ORR). Every Reproductive Antigen (**468** RAs) and Cancer–Testis Antigen (**322** CTAs) belongs to **one of four mutually exclusive host-physiology classes** (**`RA-M` / `CTA-M`**, **`RA-P` / `CTA-P`**, **`RA-F` / `CTA-F`**, **`RA-MF` / `CTA-MF`**, with `RA-{M,P,F,MF}-only` denoting `RA \ CA` rows):

| Sex-restriction class | All RAs (`RA-*`) | CTAs (`CTA-*`) | RA-only (`RA-*-only`) | Adult host-protection criterion | Representative proteins |
| --- | --- | --- | --- | --- | --- |
| **Male-restricted** | `RA-M` (`MRA`): **342** | `CTA-M`: **222** | `RA-M-only`: **120** | Clears all non-pregnant, non-lactating female adult organs (`ovary`, female tract, `XX resting_breast` < 8; < 16 with `IHC−`) | `NY-ESO-1`, `MAGEA4`, `XAGE1A/B`, `VCY/1B`, `CT83`, `SEMG2`, `PLAC1`, `XAGE3`, `DKKL1`, `SYCP1`, `KRTAP20-4` |
| **Pregnancy / peripartum-only** | `RA-P` (`PRA`/`RA-E`): **60** | `CTA-P` (`CTA-E`): **48** | `RA-P-only`: **12** | Clears all non-pregnant, non-lactating adult reproductive and resting-mammary organs in **both** sexes (< 8; < 16 with `IHC−`) | `DUX4`, `ERVV-1`, `ERVV-2`, `LGALS16`, `BTN1A1`, `CER1`, `LEUTX`, `PSG7` (`RA-P-only`), `NLRP8` (`RA-P-only`) |
| **Female-restricted** | `RA-F` (`FRA`): **18** | `CTA-F`: **12** | `RA-F-only`: **6** | Clears all male adult organs (`testis`, `epididymis`, `prostate`, `seminal vesicle`, non-secretory `XY resting_breast` < 8; < 16 with `IHC−`) | `CSN2`, `LALBA`, `ZP4`, `DPPA3`, `CPSF4L`, `IZUMO1R`, `ACCSL`, `TBXT`, `KHDC3L`, `ZAR1L`, `VRTN`, `PRR23E`, `BMP15` (`RA-F-only`), `WEE2` (`RA-F-only`), `PABPN1L` (`RA-F-only`) |
| **Shared male & female** | `RA-MF` (`SRA`): **48** | `CTA-MF`: **40** | `RA-MF-only`: **8** | ≥ 8 TPM/nTPM (or ≥ 16 with `IHC−`, or positive IHC) in adult organs of both sexes | `PRAME`, `SCGB1D4`, `CTAG2`, `MOS`, `ACTL8`, `NLRP4`, `OOSP2`, `SPO11`, `DMRTC2`, `PIWIL3`, `FOXR1`, `NLRP13` (`RA-MF-only`) |

The cross-sex asymmetry remains stark even after rescuing adult female oocyte expression: **270** of **322** CTAs (`CTA-M + CTA-P`, **83.9%**) clear every adult female organ in non-pregnant, non-lactating women, whereas **60** (`CTA-F + CTA-P`, **18.6%**) pass the specified adult male host-organ screen, with **`CTA-M` outnumbering `CTA-F` by 18.5 to 1 (`222` vs. `12`)** and **`RA-M` outnumbering `RA-F` by 19.0 to 1 (`342` vs. `18`)** ([download full sex-restricted table](antigen-whitepaper/sex-restricted-antigens.csv)).

![Classification by reproductive lineage](antigen-whitepaper/reproductive-lineage-classifications.png)

*Figure 25.* Each row follows a set of mammary, oocyte, meiotic, Müllerian or placental genes through classification. Segment widths show the share of each lineage in each category. [Gene-level audit](antigen-whitepaper/female-lineage-audit.csv).

![Expression in adult male and female organs](antigen-whitepaper/adult-organ-exposure.png)

*Figure 26.* Each point is a human CTA. The axes show its highest expression in adult male and non-pregnant, non-lactating female organs. Dashed lines mark the organ-screen cutoffs.

[Appendix E. Mammary, ovarian and placental lineages](#appendix-e-mammary-ovarian-and-placental-lineages).

## Comparative multi-species framework: human, dog, and mouse

OncoRef applies one mathematical definition of <span class="cat cat-ca">CA</span>, <span class="cat cat-ra">RA</span>, <span class="cat cat-cta">CTA</span>, `tumor_activation_mode`, pure *in vitro* cell-line purity tracking, and the 4-way physiological sex-restriction partition (`RA-M`/`CTA-M`, `RA-F`/`CTA-F`, `RA-P`/`CTA-P`, `RA-MF`/`CTA-MF`) across **human (`9606`)**, **domestic dog (`9615`)**, and **laboratory mouse (`10090`)**—with **all `8/8` screening pillars active in every species** and zero cross-species label borrowing ([full multi-species whitepaper](species-antigen-whitepaper.md), [dataset bindings CSV](antigen-whitepaper/species-datasets.csv), [cross-species ortholog concordance CSV](antigen-whitepaper/cross-species-orthologs.csv)).

| Species (taxon) | Pinned references | Comparison unit(s) | Evidence pillars | Packaged catalog status |
| --- | --- | --- | --- | --- |
| Homo sapiens (`human`, 9606) | `ensembl115` | `TPM` | 8/8 active | 322 CTA · 53 CA only · 146 RA only · 1,116 Other · 18,256 Unsafe |
| Canis lupus familiaris (`dog`, 9615) | `ensembl98`, `refseq106` | `TPM`, `TMM-CPM` | 8/8 active | 118 CTA · 127 CA only · 313 RA only · 2,201 Other · 17,323 Unsafe |
| Mus musculus (`mouse`, 10090) | `ensembl115` | `TPM` | 8/8 active | 8 CTA · 30 CA only · 303 RA only · 2,514 Other · 18,578 Unsafe |

![Tumor specimens in each dog cohort](antigen-whitepaper/dog-tumor-cohorts.png)

*Figure 27.* The released dog catalog includes 935 specimens in 19 cohorts. The annotations count CTAs whose highest tumor measurement came from each cohort.

![Tumor specimens in each mouse cohort](antigen-whitepaper/mouse-tumor-cohorts.png)

*Figure 28.* The released mouse catalog includes 57 tumor specimens in 14 cohorts. The cohorts include grafts, genetically engineered tumors and carcinogen-induced tumors.

![Reproductive organ profiles of CTAs by species](antigen-whitepaper/species-cta-organ-profiles.png)

*Figure 29.* Colors show the share of released CTAs in each organ profile. Male reproductive restriction is the most frequent profile in all three species.

### *Homo sapiens* (taxon 9606)

The human catalog groups **20,099** coding loci into **19,893** protein groups. Across **135** tumor cohorts, **311** of **322** CTAs reached the tumor threshold outside their reproductive tissue of origin.

### *Canis lupus familiaris* (taxon 9615)

The dog catalog includes **935** tumor specimens in **19** cohorts. Of **20,082** protein groups, **118** qualify on both expression routes, **127** only in cancer and **313** only in reproductive tissue. The **12** cultured lines provide a separate comparison. [Dog cohorts and normal-tissue sources](species-antigen-whitepaper.md#canis-lupus-familiaris-domestic-dog-taxon-9615).

### *Mus musculus* (taxon 10090)

The mouse catalog includes **57** tumors in **14** cohorts and **9** cultured lines. Of **21,433** groups, **8** qualify on both routes, **30** only in cancer and **303** only in reproductive tissue. [Mouse cohorts and cross-species comparisons](species-antigen-whitepaper.md#cross-species-cta-orthology-across-human-dog-and-mouse).

A parallel expansion audit evaluated 22 additional *in vivo* animal cohorts using OncoRef's shipped AA21 (`U` selenocysteine-aware), all-isoform sequence-anchored cross-assembly synonym indexes (`oncoref.species_synonyms`, spanning `mm9`/`mm10`→`GRCm39` and `CanFam3.1`/`RefSeq 106`/`ROS_Cfam_1.0`→Ensembl 98), strict `≥200` OR/`Olfr` gDNA QC (`NaN` fail-closed on low-OR panels), and zero-fill elimination—projecting mouse CTAs from `8 → 50` (`+42` across `+14` cohorts / `+423` mice; `32` ectopic, `2` mixed, `8` lineage-retained) and dog CTAs from `118 → 124` (`+6` ectopic across `+8` spontaneous cohorts / `+96` dogs) ahead of catalog promotion. [Parallel expansion audit (2026-12-03)](audits/animal-tumor-expansion-20261203/index.md) · [Earlier intake manifests](audits/animal-tumor-intake-20261130/index.md).

## Methods: protein grouping, sources, and thresholds

### Protein-group counting unit

Source gene identifiers across RNA, single-cell, and protein atlases map to human **Ensembl 115** loci. Each locus gets one qualified reference translation—preferring **MANE Select** on the primary assembly, then **Ensembl canonical**—checked for coding biotype, complete start/stop codons, uninterrupted ORF, and absence of translation conflicts ([transcript selection audit](audits/cta-transcript-selection-20261108/index.md)).

Paralogous loci encoding identical proteins (`SPANXA1/2`, `XAGE1A/B`, `VCY/1B`) collapse into one protein group by representative amino-acid sequence even when cDNAs differ. Wherever sample identities exist, member-locus expression is summed within each sample before comparing across cohorts. The **563** records lacking a qualified representative sequence stay visible; missing translation blocks admission even when RNA is measured ([sequence and peptide-subtraction API](antigen-sequences.md)).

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
| **[Adult follicles][follicles] and embryos ([Petropoulos][petropoulos], [Tyser][tyser], [Molè][mole])** | Primordial-to-antral human oocyte/granulosa TPM (`GSE107746`) and preimplantation/CS7 embryo lineage TPM | Quantify adult female germ-cell `HostContext` and developmental `RA` enrichment on native scales. |
| **[Tumor cohorts](#human-tumor-rna-sources)** | Per-sample matrices, sample/patient IDs, `≤2.5%` OR gDNA QC, homologous vs. ectopic cohort provenance | **135** *in vivo* cohorts qualify `CA` and populate `tumor_activation_mode`. |
| **[Curated papers and proteomics](cta-publication-sources.md) and [TCR trials](#retrospective-clinical-concordance-in-tcr-t-and-tcr-bispecific-trials)** | Nominated gene lists, normal counterevidence, **16** clinical `TCR-T`/`ImmTAC` benchmarks | Calibrate proxy safety ceilings and enforce isoform-scoped clinical organ clearance. |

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
| tumor expression | [per-sample:FL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/FL_per_sample_tpm.parquet) |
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
| tumor expression | [per-sample:MCL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MCL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MDS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MDS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MENINGIOMA](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.13/MENINGIOMA_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MESO](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MESO_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MM](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MM_per_sample_tpm.parquet) |
| tumor expression | [per-sample:MPN](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/MPN_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NBL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NBL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NBL_MYCNamp](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NBL_MYCNamp_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NBL_MYCNnonamp](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NBL_MYCNnonamp_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NEC_LUNG_LARGECELL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NEC_LUNG_LARGECELL_per_sample_tpm.parquet) |
| tumor expression | [per-sample:NEC_MERKEL](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/NEC_MERKEL_per_sample_tpm.parquet) |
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
| tumor expression | [per-sample:SARC_CCS](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_CCS_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_CHON](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_CHON_per_sample_tpm.parquet) |
| tumor expression | [per-sample:SARC_CHOR](https://github.com/pirl-unc/oncoref/releases/download/source-v5.22.10/SARC_CHOR_per_sample_tpm.parquet) |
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

Every external reference file and per-sample tumor matrix required for a clean rebuild (policy `oncoref.target-selection.2026-11-27.1`) is SHA-256-pinned and fetched through OncoRef's uniform CLI (no out-of-band downloads or machine-local paths):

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

### Limitations

Cross-cohort tumor matrices come from distinct studies and processing pipelines; OncoRef enforces nonnegative comparable TPM and `≤2.5%` olfactory-receptor gDNA library QC rather than cross-study batch correction. Unlike dog and mouse—where segregated pure cancer cell lines separate malignant expression from host leukocyte infiltrates—human bulk cohorts (`74` single-sample CTAs) lack systematic `DepMap`/`CCLE` or tumor `scRNA-seq` malignant-cell corroboration. Under AA20 canonical-isoform qualification, `563` zero-sequence human protein groups (including selenoproteins and non-AUG initiations) remain blocked from admission pending full AA21 bipartite isoform modeling. In rare-cell atlases, count matrices cannot separate paralog cross-mapping from genuine sparse transcription without read-level realignment or locus-specific assays (as in *CTAG2*), and while known consortium collections and integrated-atlas donor overlaps are deduplicated, undocumented donor reuse across unrelated public studies cannot be ruled out. Single-sample RNA peaks do not measure intratumoral clonality, translated protein abundance, peptide–MHC presentation, or receptor-specific structural mimicry (such as *MAGEA3* `a3a → TTN`).

### Reference and download index

| Resource | Contents |
|---|---|
| [Interactive antigen explorer](antigen-explorer.html) | Multi-species interactive browser across human, dog, and mouse with physiological sex presets, ectopic/replication toggles, and CSV export |
| [Antigen preprint (`preprint/index.md` & PDF)](preprint/index.md) | Standalone manuscript unifying multi-species architecture, clinical `TCR-T` calibration, the 66-protein `CA only` review, and 24 surface-ectodomain `CAR-T`/`ADC`/`RLT` candidates ([surface topology CSV](preprint/tables/candidate-surface-topology.csv)) |
| [66-protein `CA only` functional review](audits/ca-only-functional-review-20261127/index.md) | Primary-literature molecular biology and adult human micro-niche resolution across all 66 baseline `CA only` proteins (`7 → Unsafe`, `6 → Other:Review`, `53` retained) |
| [Multi-species antigen whitepaper](species-antigen-whitepaper.md) | Full human (`9606`), canine (`9615`), and murine (`10090`) parameterization, *in vivo* cohorts, *in vitro* cell-line references, and ortholog ledgers |
| [Summary figures and distributions](audits/target-selection-20261110/rebuild/summary.md) | Threshold heatmaps, scale distributions, rare-cell plots, and stage breakdowns |
| [Classification rules](target-selection.md) · [Build guide](curation.md) | Policy contract, CLI commands, and reproducible build instructions |
| [Tissue injury hierarchy](tissue-hierarchy.md) · [Tissue tiers](tissue-tiers.md) · [Patient-specific filtering](host-selection.md) | Cited adult organ and cell-type injury assessments and patient-profile filtering |
| [Sequence API and peptide subtraction](antigen-sequences.md) · [Data download API](antigen-data.md) | Ensembl 115 reference translations, k-mer subtraction, and programmatic dataset retrieval |
| [Registered file inventory (`sources.csv`)](antigen-whitepaper/sources.csv) | All **324** pinned source files, catalog selectors, and SHA-256 digests |
| [Studied CTA dispositions (`studied-proteins.csv`)](antigen-whitepaper/studied-proteins.csv) | Full measurements and exclusion reasons for all **2,238** published or clinical anchor proteins |
| [Candidate tumor rankings (`tumor-ranks.csv`)](antigen-whitepaper/tumor-ranks.csv) | Peak tumor TPM, folds, cohort/sample IDs, and patient counts for all **521** candidates |
| [Curated literature sources (`literature-sources.csv`)](audits/target-selection-20261110/rebuild/summary/literature-sources.csv) | Disposition counts across all **149** catalog-mapped papers grouped by antigen class |
| [Clinical TCR gold-standard benchmark (`clinical-tcr-gold-standard.csv`)](antigen-whitepaper/clinical-tcr-gold-standard.csv) | Potency-proven human `TCR-T` and `ImmTAC` target, response, and clinical toxicity curation (**16** regimens) evaluated against OncoRef's safety proxies |
| [Sex-restricted antigens (`sex-restricted-antigens.csv`)](antigen-whitepaper/sex-restricted-antigens.csv) | Disjoint 4-way `RA-M`/`CTA-M`, `RA-F`/`CTA-F`, `RA-P`/`CTA-P`, and `RA-MF`/`CTA-MF` calls across all **468** human RAs with organ TPMs |
| [Female-lineage CTA audit (`female-lineage-audit.csv`)](antigen-whitepaper/female-lineage-audit.csv) | Gene-by-gene disposition, BRCA/`TNBC`/OV/UCEC/UCS/CESC tumor peaks, and gating normal/male measurements across **159** canonical mammary, oocyte, meiotic, Müllerian, and placental genes |
| [Cross-species CTA orthologs (`cross-species-orthologs.csv`)](antigen-whitepaper/cross-species-orthologs.csv) | Ortholog mapping and native catalog calls across **433** mammalian CTA families in human (`9606`), dog (`9615`), and mouse (`10090`) |
| [Normal RNA coverage](audits/target-selection-20261110/rebuild/normal-rna/index.md) · [Tumor coverage ledger](audits/target-selection-20261110/rebuild/tumor-source-coverage.csv) · [Literature adjudication](audits/target-selection-20261110/rebuild/literature.md) | Audit ledgers for healthy panels, tumor cohorts, and literature reviews |

## Appendices

- [Appendix A. CTAG2 and the rare-cell review gate](#appendix-a-ctag2-and-the-rare-cell-review-gate)
- [Appendix B. TRIM49 and a pending retinal adjudication](#appendix-b-trim49-and-a-pending-retinal-adjudication)
- [Appendix C. Clinical regimens and receptor-specific outcomes](#appendix-c-clinical-regimens-and-receptor-specific-outcomes)
- [Appendix D. Tumor lineage, assay attribution and anatomical coverage](#appendix-d-tumor-lineage-assay-attribution-and-anatomical-coverage)
- [Appendix E. Mammary, ovarian and placental lineages](#appendix-e-mammary-ovarian-and-placental-lineages)
- [Appendix F. Protein rankings and literature anchors](#appendix-f-protein-rankings-and-literature-anchors)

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

**[*TRIM49*](antigen-explorer.html?gene=TRIM49) is released as `CTA`. Reviewers proposed `Unsafe` on 2026-11-29.** TRIM49 illustrates how new evidence enters the catalog before a policy revision. The proposal is attached to its exact protein group, `PEG:7aaac9e721e000424fdf`. Related TRIM49-family genes have separate records. [Pending reviews in the explorer](antigen-explorer.html#pending) · [Dated adjudication](audits/cta-nomination-adjudications-20261129/index.md).

Yi and colleagues localized TRIM49 protein to the retinal pigment epithelium (RPE) in human retina. They also found homozygous TRIM49 variants in two unrelated people with retinitis pigmentosa and reported impaired autophagy and photoreceptor outer-segment handling in RPE cell models. For the catalog, localization in a healthy human sensory tissue matters directly. The genetics and cell biology help explain why loss of function there could matter. [Primary TRIM49 study, especially Fig. 3](https://doi.org/10.1002/advs.202512305).

These observations support the proposed normal-tissue exclusion. The study did not measure receptor-specific toxicity or the abundance of a particular peptide–HLA complex in an intact human eye. The dated proposal and its rationale appear alongside the current CTA label until a versioned decision changes it. [Adjudication records](audits/cta-nomination-adjudications-20261129/adjudications.csv).

## Appendix C. Clinical regimens and receptor-specific outcomes

Healthy-tissue bulk `TPM`, single-cell `nTPM`, immunohistochemistry, donor-resolved rare-cell `UMI` counts, and `1-mismatch` peptide-overlap screens are **mechanistic proxies**—not direct measurements of human T-cell toxicity. The empirical gold standard for intracellular target safety is **human clinical experience with peptide–MHC-directed T-cell receptors (`TCR-T` and soluble `ImmTAC` bispecifics) targeting endogenous self-encoded proteins in trials that achieved objective anti-tumor responses (`ORR > 0%`)**. Requiring confirmed clinical tumor regression (or fulminant *in vivo* target-cell cytolysis) is essential: when a trial sees `0% ORR` (`IMA202` against *MAGEA1*, `0/16` responses), the absence of healthy-organ injury cannot prove the target tissue is antigen-negative, because receptor avidity, cell dose, or engraftment may simply have been insufficient to lyse antigen-bearing cells (`oncoref.tcr_trials.gold_standard`, `oncoref tcr-trials --table benchmark`).

Across **16** curated endogenous-protein clinical `TCR-T` / `ImmTAC` benchmark entries (**14** potency-proven regimens plus **2** segregated `0% ORR` or unreadout controls; somatic neoantigens such as `KRAS G12D` and viral antigens such as `HPV16 E6/E7` are excluded because they lack a germline normal-proteome counterpart), we compared the released calls with the observed clinical outcomes ([download full benchmark CSV](antigen-whitepaper/clinical-tcr-gold-standard.csv)):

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

- **Retention of CTA targets in clinically active, tolerated examples (`5/5` retained as `CTA`):** ***NY-ESO-1*** (`58%` ORR in Robbins 2015, `30%–80%` across MRCLS and myeloma, `0.06×`), ***MAGEA4*** (FDA-approved `afami-cel`, `37%` Phase 2 ORR, `0.01×`), ***PRAME*** (`IMA203`, `52.5%` u/cORR [`28.9%` overall / `54.5%` Ph1b cORR] across `40` patients without nephrotoxicity or adrenal insufficiency, `0.75×`), ***CTAG2* (`LAGE-1a`)** (`lete-cel`, `30%` pooled / `40%` standard-LDR MRCLS and `80%` myeloma ORR without pulmonary or urothelial toxicity, `0.78×`), and ***MAGEA10*** (`ADP-A2M10`, `9.1%` ORR, `0.30×`). Notably, **two of the five retained CTA examples (*PRAME* and *CTAG2*) require OncoRef's multi-modal calibration**—matched negative-IHC RNA headroom (*PRAME* shifts from `3.0×` naive RNA to `0.75×` under negative IHC) and isoform-scoped vascular perfusion clearance (*CTAG2* `ENST00000369585`)—to avoid false exclusion.
- **Conservative gene-level precision frontier (`3` tolerated non-CTA regimens flagged `Unsafe`):** ***WT1*** (`TTCR-C4`, `100%` post-HCT AML relapse-free survival without podocyte nephrotic syndrome; `9.9×` mesothelial RNA + podocyte IHC `High`), ***MAGEA3* (`HLA-DPB1*04:01` `6F9` CD4 TCR-T, `24%` ORR without CNS/cardiac toxicity; `13.3×` colon `scRNA`)**, and ***AFP*** (`ADP-A2AFP`, `9.5%` HCC ORR without autoimmune hepatitis; `98×` renal proximal tubule `scRNA`) were clinically tolerated for their specific `(peptide, HLA)` complexes—reflecting immunoproteasome-dependent differential processing (*WT1* `RMFPNAPYL`), MHC-II restriction, or sub-threshold parenchymal pMHC density. Gene-level screening intentionally remains `Unsafe` on these proteins because epitope-specific processing escape cannot be generalized across other peptides or surface-targeted modalities.
- **Segregated non-potent or unreadout controls (`2` entries excluded from safety calibration):** ***MAGEA1*** (`IMA202`, `0/16 = 0% ORR`) and ***CT83* / KK-LC-1** (ongoing Phase 1 `NCT05035407` / `NCT05483491`) are retained as `CTA-M` solely on independent multi-assay somatic silence (`0.00×` and `0.33×`), never credited as clinically cleared.

<details markdown="1">
<summary>Full 16-regimen clinical TCR-T &amp; ImmTAC gold-standard calibration table (download CSV)</summary>

Download the complete machine-readable benchmark: [`clinical-tcr-gold-standard.csv`](antigen-whitepaper/clinical-tcr-gold-standard.csv).

| Target (cross-hit) | Product · HLA · peptide | Potency (n, response) | Observed human clinical toxicity | OncoRef call & strongest proxy signal | Specificity outcome |
| --- | --- | --- | --- | --- | --- |
| *NY-ESO-1* | 1G4-a95:LY / lete-cel (c259) · `HLA-A*02:01;HLA-A*02:05;HLA-A*02:06` · `SLLMWITQC` ([Robbins et al. Clin Cancer Res 2015](https://pubmed.ncbi.nlm.nih.gov/25538264/)) | n=38, **57.9%** ORR | Conditioning cytopenias and manageable CRS; zero attributed somatic solid-organ destruction (2 GBS cases across c259 program, 1 confounded day-161 cardiac arrest in MRCLS; separate TBI-1301 TCR had 1 steroid-responsive Gr3 lung infiltrate at 33% ORR) | `CTA` · white matter (0.5 nTPM vs 8 ceiling; N=0.84 TPM spleen) (`0.062×`) | Potent, safe CTA |
| *CTAG2* | lete-cel / NY-ESO-1-LAGE-1a c259 · `HLA-A*02:01;HLA-A*02:05;HLA-A*02:06` · `SLLMWITQC` ([D'Angelo et al. JCO 2025](https://doi.org/10.1200/JCO-24-01466)) | n=20, **30%** ORR | Conditioning cytopenias and CRS; zero pulmonary or urothelial toxicity despite first-pass IV lung perfusion | `CTA` · bronchus basal cells (24.9 nTPM vs 32 Enhanced IHC- ceiling; lung AT2 4.29% rare-cell cleared for LAGE-1a) (`0.778×`) | Potent, safe CTA |
| *MAGEA4* | afami-cel / c1032 (TECELRA; FDA-approved) · `HLA-A*02:01;HLA-A*02:02;HLA-A*02:03;HLA-A*02:06` · `GVYDGREHTV` ([D'Angelo et al. Lancet 2024](https://pubmed.ncbi.nlm.nih.gov/38554725/)) | n=52, **36.5%** ORR | Conditioning cytopenias and CRS (71% any-grade, 2% Gr>=3); zero MAGE-A4-directed solid-organ injury (0 treatment-related deaths in SPEARHEAD-1; 1 MAGE-A4-negative marrow aplasia and 1 stroke in Phase 1) | `CTA` · small intestine (0.1 nTPM vs 8 ceiling; N=2.95 TPM lymph node) (`0.013×`) | Potent, safe CTA |
| *PRAME* | anzu-cel / IMA203 (plus brenetafusp ImmTAC) · `HLA-A*02:01` · `SLLQHLIGL` ([Wermke et al. Nat Med 2025](https://doi.org/10.1038/s41591-025-03650-6)) | n=40, **52.5%** ORR | Conditioning cytopenias and mostly Gr1-2 CRS (1 reversible CRS-associated Gr4 transaminitis); zero clinical nephrotoxicity, adrenal insufficiency, or post-infusion treatment-related deaths | `CTA` · heart fibroblasts (12.0 nTPM vs 16 Supported IHC- ceiling; adrenal bulk N=10.93 TPM with negative IHC) (`0.75×`) | Potent, safe CTA |
| *MAGEA10* | ADP-A2M10 / c796 SPEAR T-cells · `HLA-A*02:01;HLA-A*02:06` · `GLYDGMEHL` ([Blumenschein et al. J Immunother Cancer 2022](https://pubmed.ncbi.nlm.nih.gov/35086946/)) | n=11, **9.1%** ORR | CRS (27%; 1 resolved Gr4 CRS with Gr2 delirium) and 1 day-98 aplastic anemia death post-second lymphodepletion; zero MAGE-A10 solid-organ toxicity | `CTA` · white matter (2.4 nTPM vs 8 ceiling; N=2.20 TPM) (`0.3×`) | Potent, safe CTA |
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

1. **Tumors can retain expression from their tissue of origin.** Examples include [*SEMG2*](antigen-explorer.html?gene=SEMG2) in prostate adenocarcinoma, [*CSN2*](antigen-explorer.html?gene=CSN2) in breast carcinoma, and *PRDM14* and *KHDC3L* in testicular germ cell tumors. The catalog records where each group crossed the tumor threshold.
   - Among the **322** human CTAs, **311 (`96.6%`)** exhibit confirmed **ectopic** activation outside any homologous reproductive/mammary organ (**214** pure `"ectopic"` such as *MAGEA4*, *CT83*, *DUX4*, *PLAC1*, `XAGE1A/B` + **97** `"ectopic_and_lineage_retained"` such as *NY-ESO-1*, *PRAME*, *CTAG2*, *LALBA*, *CSN2*), whereas **11** (`SEMG2`, `KHDC3L`, `PRDM14`, `CST9L`, `TRIM60`, `ACTL7A`, `TEX44`, `CIMIP4`, `TPD52L3`, `TMEM202`, `GOLGA6D`) are pure `"lineage_retained"` (`114/118` = `96.6%` ectopic in dog; `6/8` = `75.0%` ectopic in mouse).
   - What are the **53** human <span class="cat cat-ca">Cancer Antigen only</span> proteins (`CA \ RA`)? A dedicated primary-literature and single-cell micro-niche review across all `66` pre-adjudication `CA only` proteins ([full 66-protein functional & micro-niche review](audits/ca-only-functional-review-20261127/index.md)) adjudicated **`13` proteins** out of `CA only`—**`7` confirmed adult human `Vital`/`Protected` micro-niche exclusions (`Unsafe`)** (*GALP* hypothalamic infundibular neuroendocrine neurons, *BHLHE23* retinal rod/ON-cone bipolar neurons, *IL36B* epidermal/squamous mucosal keratinocytes, *ZACN* pancreas/brain/cardiac/mucosal Zn²⁺ channel, *HES3* pancreatic islet α/β cells, *OCSTAMP* bone-resorbing multinucleated osteoclasts, *PROKR1* adrenal chromaffin/GI smooth-muscle GPCR) and **`6` sensory/vestibular, `Manageable` C-cell, or near-self paralog holds (`Other:Review`)** (*SRMS*, *OCM2* with `100%` 1-mismatch `Unsafe` *OCM* overlap, inner-ear hair-cell *CIB3* and *OTOP1*, thyroid parafollicular C-cell *GFRA4*, DRG nociceptor *MRGPRG*). Every one of the **53 retained `CA only` proteins** (`53` ectopic, `0` homologous) belongs to five concrete somatic-silent biological mechanisms rather than mysterious "cancer-exclusive" dark matter: *(a)* **sub-`10×` male germline, meiotic, and Y/X-linked spermatogenic proteins (`24`)** whose narrow germ-cell stage or multi-copy locus sits between `1×` and `9.9×` in bulk testis (*PRDM9*, *RPS4Y2*, *RBMY1E* `8.92×`, *ZNF705D* `9.49×`, *LIPJ* `9.64×`, *SLC35G3*, *PKDREJ*, `BPY2/B/C`); *(b)* **sub-`10×` classical `CT-X` (`CSAG`/`MAGE`/`SSX`) paralogs (`4`)** (*CSAG3* in `401` patients, *CSAG2* in `65` patients, *SSX5*, *MAGEB17*); *(c)* **post-gastrulation embryonic homeobox transcription factors and fetal ameloblast morphogens (`6`)** expressed after `CS7` gastrulation and silent in adults (*AMELX* in `30` CRANIO/RT patients, *DBX1* in `74` patients, *HOXC12*, *HOXB1*, *HOXD12*, *EVX2*); *(d)* **`Disposable` cutaneous hair-shaft cortex `KRTAP` proteins (`4`)** (*KRTAP20-3*, *KRTAP21-2*, *KRTAP21-3*, *KRTAP6-2* `≤32 TPM`); and *(e)* **hominoid pericentromeric / `RS447` macrosatellite duplications, retrogenes, and blastemal ORFs (`15`)** (`PRR20A–E`, `USP17L1/4/7`, *TRIM51G*, *TRIM64C*, *C1orf232*, *CCDC195*).
2. **Separating *in vivo* tumor witnesses from pure *in vitro* cancer cell lines exposes host `TIL` infiltrate artifacts.** Bulk *in vivo* tumor biopsies and syngeneic grafts mix malignant cells with activated host tumor-infiltrating lymphocytes (`TILs`), NK cells, and macrophages, whereas pure *in vitro* cancer cell lines lack host stroma but undergo culture-induced epigenetic drift (`CLBL-1`, `4T1`, `P815`). Requiring *in vivo* tumor `≥10 × H₀` for `CA`/`CTA` while tracking pure cell lines (`12` canine lines, `9` murine lines) in `cell_line_max_tpm` immediately separates cancer-cell-intrinsic CTAs (*Hmga2*, *Tex19.1*, *Wfdc13*, *Pramel13* at `20–764 TPM` in both *in vivo* tumors and pure lines) from **activated host `LAK`/`NK` cytolytic granzymes (*Gzmd*, *Gzme*, *Gzmf*, *Gzmg*)**, which spike to `443–2,138 TPM` inside *in vivo* `MC38`/`CT26`/`B16F10` grafts (expressed in endometrial/decidual uNK cells and `IL-2`/`IL-12`/`IL-18`-activated host NK TILs) yet measure `0.05–2.26 TPM` in pure cultured `MC38`, `CT26`, `B16-F10`, `4T1`, and `EO771` cells (`Unsafe` under OncoRef's activated-NK immune gate).
3. **Cross-species monogenic chemosensory GPCR harmonization (`0 CA / 0 CTA` across all three mammals).** Mammals express `400–1,500` olfactory, trace-amine, taste, and vomeronasal GPCRs (`OR*`, `TAAR*`, `TAS1R*`, `TAS2R*`, `VN1R*` in human; `COR*`/`OR*`/`TAAR*`/`TAS*` in dog; `Olfr*`/`Or*`/`Taar*`/`Tas*`/`Vmn*r*` in mouse) under **monogenic singular-neuron choice**: each receptor is expressed at `100–500 TPM` inside `~0.1%` of mature olfactory sensory neurons or solitary chemosensory cells, which dilutes `~1,000×` to `<0.5 TPM` in whole-mucosa bulk RNA and escapes medium-depth `scRNA-seq` per-gene cell counts while carrying real cranial-nerve I / airway chemosensory risk and frequent tumor `gDNA`/pervasive-transcription noise. Harmonizing human with dog and mouse (`include_chemosensory_gpcr_guard=True`) marks all non-`Unsafe` monogenic chemosensory GPCRs without dedicated receptor-level clearance as `home_tissue_unmeasured = True`—holding **`29` human `CA only` GPCRs** (*OR8K5*, *TAS1R2*, *OR7C2*, *OR13C9*, *OR2D2*, *OR52E2* → **`46` total `Other:Unscreened tissue`**) and moving **`3` human `CTA` ORs** (*OR1N1* → `RA-F-only`, *OR4M2* → `RA-M-only`, *OR10J1* → `RA-M-only`) out of `CTA`, resulting in **`0` unvalidated chemosensory GPCRs in `CA` or `CTA` across human, dog, and mouse**.

#### LIPJ and HES3

[*LIPJ*](antigen-explorer.html?gene=LIPJ) remains CA only. Its testis peak reaches 9.64× the healthy reference, just below the standard 10× reproductive threshold, while one qualifying tumor patient supplies cancer evidence. HES3 illustrates a different decision. Review of its adult pancreatic islet evidence moved it from the earlier CA-only set to Unsafe. Reproductive enrichment determines the LIPJ boundary. Expression in protected normal cells determines the HES3 exclusion. [CA-only functional review](audits/ca-only-functional-review-20261127/index.md) · [Joint enrichment measurements](antigen-whitepaper/joint-enrichment.png).

***PLAC1* & *DUX4* → `CTA` (nuclear `snRNA-seq` spillover + closed `D4Z4` repeat equivalence).** Intron-inclusive cortical `snRNA-seq` flags *PLAC1* across a `197.7 kb` non-coding 5'-UTR intron `5.2 kb` downstream of somatic *PABIR2* (`54.1 TPM`), yet cytoplasmic polyA bulk brain RNA is `0.0051 TPM`, somatic IHC is `0/4`, and MS immunopeptidomics is strictly `CANCER_ONLY`—clearing *PLAC1* (`152.6 TPM` Wilms tumor, `187.0 TPM` placenta) to `CTA` (`CTA-M`) with `rare_cell_status = "nuclear_only"`, whereas negative-control *MAGEA12* (`0.30 TPM` bulk brain, fatal neurotoxicity precedent) stays `Unsafe` ([nuclear spillover audit](audits/nuclear-rna-spillover-20261123/index.md)). Symmetrically summing *DUX4* with all `20` primary-assembly `D4Z4` `DUX4L*` repeat units confirms `0.00 TPM` donor P95 in GTEx Skeletal Muscle (`FSHD` locus) and Skin, advancing cleavage-stage *DUX4* to `CTA` (`CTA-P`, [repeat-family audit](audits/repeat-family-equivalence-20261123/index.md)).

***GFY* (*Goofy*), *SP7*, `KRTAP*` & monogenic chemosensory GPCRs (adult unmeasured-home panels, `2.5%` OR gDNA QC & GPCR guard).** *GFY* (`1,575.56 TPM` in RT) and *SP7* (`590.49 TPM` in SARC_OS) previously sat in `Other:Unscreened tissue` because olfactory epithelium and mineralized bone are absent from GTEx/HPA bulk panels. Integrating SHA-256-pinned adult human olfactory (*GFY*: **94.1%** of mature olfactory sensory neurons, `>300 TPM`) and mandible bone (*SP7*: **193.0 TPM** donor P95 vs. `4.0 TPM` Vital ceiling) panels—paired with hair-bearing GTEx skin `P99 ≤ 0.50 TPM` / `max < 4.0 TPM` bounds across `1,405` leg/suprapubic biopsies, a **`≤ 2.5%` olfactory-receptor `≥ 5 TPM` genomic-DNA ceiling** across tumor libraries (`92` gDNA-contaminated tumor samples excluded), and the cross-species monogenic chemosensory GPCR guard—reclassifies `5` ceiling-violating proteins (*GFY*, *SP7*, *PANX3*, *BPIFB3*, *GLYATL3*) to **`Unsafe`**, admits Disposable hair-shaft keratins (*KRTAP20-3*, *KRTAP21-2*, *KRTAP21-3*, *KRTAP6-2* → `CA only`; ***KRTAP20-4* → `CTA-M`**), holds monogenic chemosensory GPCRs (*OR8K5*, *TAS1R2*, *OR7C2*, *OR13C9*, *OR2D2* → `Other:Unscreened tissue`; reproductive-positive *OR10J1*, *OR1N1*, *OR4M2* → `Reproductive Antigen only`), and keeps unmeasured anatomical sub-niches (*DSPP* odontoblast process, *CALHM3* type II taste cells) in `Other:Unscreened tissue`.

## Appendix E. Mammary, ovarian and placental lineages

- **Male-Restricted (`RA-M`, `342` RAs · `CTA-M`, `222` CTAs · `RA-M-only`, `120` — passes the specified non-pregnant, non-lactating female host-organ screen):** expressed in male reproductive organs (`testis`, `epididymis`, `prostate`, `seminal vesicle`) and cleanly clearing every non-pregnant, non-lactating female adult reproductive and mammary organ (`XAGE1A/B`, `SPANXA1/2`, *MAGEA4*, *NY-ESO-1*, `VCY/1B`, *PRM1*, *SPATA19*, *CT83*, *ODF1*, *ADAM2*, *DKKL1*, *SYCP1*, *GAGE2A*, *PAGE1*, *KRTAP20-4*, plus male-accessory/prostate targets such as *SEMG2*, `PRR23D1/2`, *SPAG11A*, *POTEH*, *EDDM3B*). Because **336 of 514** (`65.4%`) GTEx `Breast_Mammary_Tissue` biopsies come from genetically `XY` male cadavers and **~60% of `XX` GTEx donors are postmenopausal (`ages 50–79`)**, OncoRef stratifies female `HostContext` exposures across **reproductive-age `XX` women (`ages 20–49`, `gtex.donor_age()`)**, integrates stage-replicated adult human folliculogenesis/oocyte RNA-seq (`GSE107746`, `128` QC-passing libraries across primordial-to-antral oocytes and primordial-to-preovulatory granulosa cells, `oncoref.reproductive_age_female`), and backfills GTEx-v11-missing `vagina`/`uterus` measurements (*TSSK2* → `RA-M-only`, leaving `0` human CTAs or RAs unresolved for missing female-tract coverage).
- **Pregnancy / Peripartum-Only (`RA-P`, `60` RAs · `CTA-P`, `48` CTAs · `RA-P-only`, `12` — adult-absent across non-pregnant, non-lactating men & women):** expressed in `embryo`, `placenta`, or `lactating_breast` (`lactating_mammary`) and silent (`< 8` TPM/nTPM; `< 16` with `IHC−`) across **every** adult male and non-pregnant, non-lactating adult female reproductive and resting-mammary organ (*DUX4*, *ERVV-1*, *ERVV-2*, *LGALS16*, *BTN1A1*, *MBD3L2*, *SSU72L2*, *TRIM48*, *TRIM43B*, *CER1*, *LEUTX*). Embryogenesis, placentation, and postpartum lactation represent a single physiological peripartum continuum absent from non-pregnant, non-lactating adult hosts; for the `12` CTAs (`13` RAs; out of `16` total peripartum CTAs / `19` RAs) active in `placenta` or `lactating_breast` that also express in adult testis (*PLAC1*, *XAGE3*, `MAGEA4/8/10`) or resting female breast (*LALBA*, *CSN2*), `HostContext` (`pregnant=True`, `lactating=True`) and `peripartum_antigen_ids()` enforce organ-level peripartum exclusions without breaking disjointness of the 4-way partition.
- **Female-Restricted (`RA-F`, `18` RAs · `CTA-F`, `12` CTAs · `RA-F-only`, `6` — passing the male host-organ screen):** expressed in non-pregnant adult female reproductive or resting-mammary compartments (`ovary`/adult oocytes, female tract, `XX resting_breast`, alongside lactation/embryo peaks) while cleanly clearing all male adult reproductive organs and non-secretory `XY resting_breast` under the calibrated `Protected` + `IHC−` gate (*CSN2*, *LALBA*, *ZP4*, *DPPA3*, *CPSF4L*, *IZUMO1R*, *ACCSL*, *TBXT*, *KHDC3L*, *ZAR1L*, *VRTN*, *PRR23E*).
- **Shared Male & Female (`RA-MF`, `48` RAs · `CTA-MF`, `40` CTAs · `RA-MF-only`, `8`):** exceed the calibrated `HostContext` ceiling (`≥8 TPM/nTPM`, `≥16` with `not_detected` IHC, or positive IHC) in adult reproductive or resting-mammary organs of both sexes (*PRAME*, *SCGB1D4*, *CTAG2*, *MOS*, *ACTL8*, *NLRP4*, *OOSP2*, *DMRTC2*, *CIMIP2A*, *CBY2*, *SPO11*, *PIWIL3*, *FOXR1*).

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
| *LALBA* | `CTA-F` | 0.78 | 45,625.2 · lactating_breast  /  resting_breast | 7.76 TPM (4.3 nTPM) | 2.34 | 79,700.44 · `BRCA` |
| *DPPA3* | `CTA-F` | 4 | 4,090.46 · embryo | 5.62 TPM (3.4 nTPM) | 0.08 | 2,816.91 · `TGCT` |
| *TBXT* | `CTA-F` | 8.73 | 245.09 · embryo | 1.67 TPM (1 nTPM) | 0.87 | 1,125.51 · `SARC_CHOR` |
| *KHDC3L* | `CTA-F` | 6.06 | 2,953.83 · embryo  /  ovary | 3.26 TPM (1 nTPM) | 0.62 | 1,115.44 · `TGCT` |
| *IZUMO1R* | `CTA-F` | 1.75 | 57.43 · embryo  /  ovary | 0.6 TPM (0 nTPM) | 0.2 | 87.02 · `MENINGIOMA` |
| *ZP4* | `CTA-F` | 0.1 | 1,855.54 · embryo  /  ovary | 0.1 TPM (0.5 nTPM) | 0.04 | 74.44 · `LUSC` |
| *VRTN* | `CTA-F` | 1.21 | 127.95 · embryo  /  ovary | 6.87 TPM (4.6 nTPM) | 0.12 | 64.15 · `TGCT` |
| *PRR23E* | `CTA-F` | 0.73 | 1,518.22 · embryo  /  ovary | 4.59 TPM (2.2 nTPM) | 0.31 | 52.63 · `B_ALL` |
| *CPSF4L* | `CTA-F` | 2.2 | 88.55 · ovary | 1.35 TPM (0.5 nTPM) | 0.79 | 28.67 · `BLCA` |
| *ACCSL* | `CTA-F` | 0.7 | 160.22 · embryo  /  ovary | 2.59 TPM (3.1 nTPM) | 0.35 | 21.43 · `SARC_PEC` |
| *ZAR1L* | `CTA-F` | 1.05 | 4,469.27 · embryo  /  ovary | 3.46 TPM (2.8 nTPM) | 0.17 | 12.08 · `T_ALL` |
| *OR1N1* | `RA-F-only` | 1 | 12.16 · embryo  /  ovary | 0.98 TPM (0.5 nTPM) | 0.46 | 98.33 · `OV` |
| *PABPN1L* | `RA-F-only` | 11.77 | 940.84 · embryo  /  ovary | 3.88 TPM (0.3 nTPM) | 0.85 | 53.93 · `T_ALL` |
| *WEE2* | `RA-F-only` | 1.67 | 590.55 · embryo  /  ovary | 0.79 TPM (1.6 nTPM) | 0.6 | 10.7 · `STAD` |
| *OR52D1* | `RA-F-only` | 1 | 13.6 · ovary | 7.16 TPM (0 nTPM) | 0.25 | 9.01 · `B_ALL` |
| *BMP15* | `RA-F-only` | 0.25 | 322.12 · embryo  /  ovary | 1.5 TPM (2.6 nTPM) | 0.13 | 1.77 · `MESO` |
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
| Mammary & lactation | `BTN1A1` | `CTA-P` | BRCA:427.5, BRCA_TNBC:427.5, BRCA_Basal:6.73 | 427.5 (`BRCA`) | Adult-absent in non-pregnant/non-lactating men & women (CTA-P via lactating_breast) |
| Mammary & lactation | `LALBA` | `CTA-F` | BRCA:79,700.44, BRCA_TNBC:2,877.1, BRCA_Basal:1,274.66 | 79,700.44 (`BRCA`) | Qualifies CTA-F via lactating_breast  /  resting_breast; male repro max 7.76 TPM, XY resting breast 2.34 TPM (<8 / <16 IHC−) |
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
| Shared meiosis & germ cell | `SYCP1` | `CTA-M` | BRCA:46.28, BRCA_TNBC:9.67, BRCA_Basal:8.73 | 296.47 (`SARC_EWS`) | Active in male repro (127.26 TPM / 1,610.5 nTPM testis) while non-pregnant adult female <8 / <16 IHC− → CTA-M |
| Mammary & lactation | `SCGB1D4` | `CTA-MF` | UCEC:3,576.17, BRCA:301.22, OV:106.32 | 3,576.17 (`UCEC`) | Shared male (51.19 TPM / 20.2 nTPM testis; XY breast 0.29 TPM) & female (1,383.54 TPM / 0 nTPM ovary) → CTA-MF |
| Endometrium, oviduct & Müllerian | `PRAME` | `CTA-MF` | BRCA:516.74, UCEC:505.16, UCS:469.9 | 3,692.46 (`SCLC`) | Shared male (310.91 TPM / 318 nTPM testis; XY breast 0.63 TPM) & female (74.07 TPM / 22.1 nTPM ovary) → CTA-MF |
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
| Placenta & trophoblast | `PLAC1` | `CTA-M` | BRCA:88.53, UCS:52.46, OV:47.81 | 152.61 (`WILMS`) | Active in male repro (4.12 TPM / 17.1 nTPM testis) while non-pregnant adult female <8 / <16 IHC− → CTA-M |
| Placenta & trophoblast | `CGA` | `Unsafe` | BRCA:8,937.77, BRCA_Basal:8,937.77, CESC:3,118.42 | 8,937.77 (`BRCA`) | Unsafe (HPA normal protein  /  Normal bulk  /  HPA tissue clusters) — pituitary gland/bulk: 4,272.4 nTPM (ceil 4) |
| Placenta & trophoblast | `CGB3/5/8` | `Unsafe` | CESC:318.09, UCS:182.04, BRCA:179.04 | 4,615.2 (`LUAD`) | Unsafe (Normal bulk  /  HPA tissue clusters) — pancreas/mixed cell types: 27.9 nTPM (ceil 4) |
| Placenta & trophoblast | `XAGE3` | `CTA-M` | BRCA:233.76, BRCA_TNBC:233.76, BRCA_Basal:233.76 | 350.38 (`ADCC`) | Active in male repro (5.97 TPM / 20.6 nTPM testis) while non-pregnant adult female <8 / <16 IHC− → CTA-M |
| Mammary & lactation | `CT83` | `CTA-M` | CESC:193.17, BRCA:96.2, BRCA_Basal:96.2 | 193.17 (`CESC`) | Active in male repro (445.31 TPM / 5,359.9 nTPM testis) while non-pregnant adult female <8 / <16 IHC− → CTA-M |

</details>

## Appendix F. Protein rankings and literature anchors

Each table below ranks the top ten protein groups in its category by peak QC-passing tumor TPM ([all 521 candidates](antigen-whitepaper/tumor-ranks.csv)); `Unsafe` proteins (`18,256`) exit in Stage 1 before tumor comparison. Because `Tumor fold` divides by `max(N, D, 1 TPM)`, fold equals `Tumor TPM` whenever both `N` and `D` are below `1 TPM` (*LALBA*, *SCGB1D4*, `VCY/1B`). In `Other`, high tumor peaks (*TBATA*, *DSPP*, *CAGE1*, *OR8K5*) reflect unresolved single-cell or unscreened sensory/anatomical sub-niche holds rather than low expression. Peak TPM measures single-library abundance, not the fraction of malignant cells expressing the protein.

### CTA

Top 10 of 322 groups by peak tumor sample TPM.

| Rank | Protein | Cancer type at peak | Tumor TPM | N TPM | Reproductive peak TPM | Tumor fold | Known patients at 10× |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | *CSN2* | Breast Invasive Carcinoma | 99,761.81 | 2.99 | 28,460.4 | 33,398.2 | 23 |
| 2 | *LALBA* | Breast Invasive Carcinoma | 79,700.44 | 0.78 | 45,625.2 | 79,700.44 | 25 |
| 3 | *TGM4* | Prostate Adenocarcinoma | 17,629.45 | 5.67 | 22,106.5 | 3,107.11 | 94 |
| 4 | *XAGE1A/B* | Breast Invasive Carcinoma | 4,068.64 | 5.74 | 362.73 | 709.23 | 988 |
| 5 | *SPANXA1/2* | Esophageal Carcinoma | 3,700.06 | 3 | 77.07 | 1,233.35 | 61 |
| 6 | *PRAME* | Small Cell Lung Cancer | 3,692.46 | 10.93 | 310.91 | 337.97 | 1,206 |
| 7 | *SCGB1D4* | Uterine Corpus Endometrial Carcinoma | 3,576.17 | 0.42 | 1,383.54 | 3,576.17 | 49 |
| 8 | *MAGEA4* | Small Cell Lung Cancer | 3,201.68 | 2.95 | 327.97 | 1,083.95 | 745 |
| 9 | *RLN1* | Prostate Adenocarcinoma | 3,039.25 | 5.85 | 268.82 | 519.47 | 127 |
| 10 | *SEMG2* | Prostate Adenocarcinoma | 3,033.78 | 9.52 | 26,737.9 | 318.52 | 7 |

### CA only

Top 10 of 53 groups by peak tumor sample TPM.

| Rank | Protein | Cancer type at peak | Tumor TPM | N TPM | Reproductive peak TPM | Tumor fold | Known patients at 10× |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | *AMELX* | Rhabdoid Tumor | 1,696.17 | 1.9 | 1.53 | 892.72 | 30 |
| 2 | *HOXC12* | Wilms Tumor / Nephroblastoma | 1,559.28 | 11.6 | 1.35 | 134.47 | 9 |
| 3 | *RPS4Y2* | B-cell Acute Lymphoblastic Leukemia | 1,394.88 | 12.19 | 9.96 | 114.4 | 49 |
| 4 | *CSAG3* | Lung Squamous Cell Carcinoma | 336.48 | 4.27 | 5.79 | 78.72 | 401 |
| 5 | *DBX1* | Small Cell Lung Cancer | 297.51 | 0.78 | 1.47 | 297.51 | 74 |
| 6 | *HOXD12* | Neuroblastoma | 279.91 | 6.2 | 8.44 | 45.12 | 15 |
| 7 | *MAGEB17* | Pancreatic Neuroendocrine Tumor | 148.03 | 7.77 | 10.97 | 19.06 | 1 |
| 8 | *SMIM28* | Neuroblastoma | 142.45 | 11.87 | 1.13 | 12 | 1 |
| 9 | *CSAG2* | Lung Squamous Cell Carcinoma | 135.06 | 4.82 | 2.09 | 28 | 65 |
| 10 | *PGAM4* | Midgut / Small Bowel Carcinoid | 116.67 | 3.33 | 0.75 | 35.06 | 0 |

### RA only

Top 10 of 146 groups by peak tumor sample TPM.

| Rank | Protein | Cancer type at peak | Tumor TPM | N TPM | Reproductive peak TPM | Tumor fold | Known patients at 10× |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | *STPG3* | Merkel Cell Carcinoma | 136.45 | 16.79 | 196.89 | 8.13 | 0 |
| 2 | *OR1N1* | Ovarian Serous Cystadenocarcinoma | 98.33 | 1 | 12.16 | 98.16 | 12 |
| 3 | *PABPN1L* | T-cell Acute Lymphoblastic Leukemia | 53.93 | 11.77 | 940.84 | 4.58 | 0 |
| 4 | *OR51C1* | Prostate Adenocarcinoma | 50 | 2.37 | 43.5 | 21.08 | 8 |
| 5 | *TMEM262* | Large-Cell Neuroendocrine Carcinoma Lung | 47.43 | 7.03 | 123.95 | 6.74 | 0 |
| 6 | *TOMM20L* | T-cell Acute Lymphoblastic Leukemia | 46.57 | 6.16 | 73.76 | 7.57 | 0 |
| 7 | *ZNF878* | B-cell Acute Lymphoblastic Leukemia | 39.39 | 3.94 | 48.31 | 10 | 0 |
| 8 | *RSPH6A* | Thyroid Carcinoma | 37.92 | 11.62 | 157.75 | 3.26 | 0 |
| 9 | *CAPZA3* | Gallbladder Carcinoma | 35.6 | 4.46 | 1,435.97 | 7.99 | 0 |
| 10 | *ADIG* | Thyroid Carcinoma | 33.82 | 7.04 | 229.73 | 4.8 | 0 |

### Other

Top 10 of 387 groups with complete baseline TPM (out of 1,116 total `Other` groups).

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
| *DCAF4L2* | 7 | CTA | 0.12 · substantia nigra | 59.96 · testis | 310.77 · NEC_LUNG_LARGECELL |
| *MAGEA1* | 7 | CTA | 0.21 · spleen | 31.36 · testis | 346.43 · SCLC |
| *MAGEA12* | 7 | Unsafe | NR | NR | NR |
| *MAGEB2* | 7 | Unsafe | NR | NR | NR |
| *CT83* | 6 | CTA | 8.6 · minor salivary gland | 445.31 · testis | 193.17 · CESC |
| *CTCFL* | 6 | Unsafe | NR | NR | NR |
| *DPPA2* | 6 | CTA | 0.94 · naive B cells | 167.76 · 7-day epiblast | 398.83 · RT |
| *GAGE1* | 6 | CTA | 0.7 · retina | 165.18 · 5-day trophectoderm | 1,181.9 · SKCM |
| *PRAME* | 6 | CTA | 10.93 · adrenal gland | 310.91 · testis | 3,692.46 · SCLC |
| *NY-ESO-1* | 5 | CTA | 0.84 · spleen | 16.88 · testis | 944.32 · SARC_SYN |
| *CAGE1* | 3 | Other:Review | 0.94 · stimulated CD4 T cells | 32.98 · testis | 17.4 · T_ALL |
| *CTAG2* | 3 | CTA | 6.92 · urinary bladder | 101.92 · testis | 604.33 · OV |

`N` and the reproductive peak may come from different assays or donors ([full context table](antigen-whitepaper/studied-proteins.csv)). `NR` ("not run") marks proteins excluded as `Unsafe` in Stage 1 before native-TPM comparison (MAGEA3, MAGEA12, MAGEB2, CTCFL); tumor or testis libraries may still contain those transcripts.

### Studied proteins in Other or Unsafe

Of **2** protein groups in the familiar or clinical reference panels, **28** land in `Other` or `Unsafe`. Neither label predicts clinical toxicity for a specific therapeutic product; each records the strongest normal-tissue or rare-cell finding observed across the healthy adult panels:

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
