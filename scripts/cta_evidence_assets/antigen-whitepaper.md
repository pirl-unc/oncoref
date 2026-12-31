# OncoRef Technical Report: Cancer-Selective and Cancer–Testis Antigens Across Mammals

Comprehensive multi-assay definitions, adult normal-tissue safety screening, multi-species parameterization (human, dog, mouse), and forensic appendices

**December 31, 2026** · **OncoRef v$version** · [Download Technical Report PDF](antigen-whitepaper/oncoref-antigen-technical-report.pdf) · [Readable Preprint & PDF](preprint/index.md) · [Interactive Explorer](antigen-explorer.html)

## Abstract

Published studies disagree on which proteins qualify as cancer–testis antigens (CTAs). Some require expression confined to testis and tumors. Others allow expression in ovary or placenta. [Hofmann et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2603434/) · [Comparison of three published lists](#three-published-cta-gene-lists).

OncoRef first screens for expression in healthy adult organs and immune cells. Among proteins that pass, a **cancer antigen (CA)** shows enrichment in at least one tumor and a **reproductive antigen (RA)** shows enrichment in a reproductive tissue or developing embryo. Each comparison uses the protein’s own non-reproductive adult reference. A protein that qualifies in both is a CTA, regardless of prior literature nominations.

> **CTA = CA ∩ RA**

Using each species’ own expression data, OncoRef classifies **$n** human, **$dog_n** dog and **$mouse_n** mouse protein groups. In humans, **$ca_only** qualify only in cancer, **$ra_only** only in reproduction and **$cta** in both. The healthy-tissue screen flags **$unsafe_n** as Unsafe. The remaining **$other_n** are Other.

In a retrospective comparison, OncoRef flagged the primary targets in **$tcr_toxic_caught_n of $tcr_toxic_n** regimens with documented grade 4–5 target-related injury and retained **$tcr_safe_cta_kept_n of $tcr_safe_cta_n** tolerated CTA examples. Some outcomes informed curation. Withholding clinical organ-clearance evidence moved *CTAG2* from CTA to review. [Clinical comparison](#retrospective-clinical-concordance-in-tcr-t-and-tcr-bispecific-trials) · [*CTAG2* replay](#appendix-a-ctag2-and-the-rare-cell-review-gate).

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
| Healthy tissue and immune-cell RNA | For each protein group, OncoRef uses the highest supported RNA level across non-reproductive adult tissues, immune cells, and Disposable tissues (`max(normal RNA, disposable-tissue RNA, $floor TPM)`). It excludes thymus. [How tissue levels are calculated](#categories) | [GTEx v11][gtex], [Human Protein Atlas (HPA) v23][hpa], [DICE][dice], [Monaco et al.][monaco] |
| Normal cell and tissue panels | Which cell types express the protein at levels that bulk tissue can obscure? | [HPA single-cell clusters][hpa], [CELLxGENE Census][census], [Siletti brain atlas][siletti], [Collin cornea atlas][collin], [specialized adult tissue panels][home] |
| Tumor RNA | Does any tumor specimen reach $fold times that healthy RNA level? Specimens include resections, biopsies, blood and marrow. | [TCGA][tcga] and other tumors in [Treehouse][treehouse], [TARGET][target], [Beat AML][beat], [OpenPBTA][pbta], [CoMMpass][mmrf], [CGCI Burkitt lymphoma][cgci], [CLLmap][cll]. [All $total_cohorts cohorts and their sources](#human-tumor-rna-sources) |
| Reproductive and embryo RNA | How much RNA is present in gonads, placenta, accessory tracts and developmental lineages? | [GTEx][gtex], [HPA][hpa], [ovarian follicles][follicles] (`GSE107746`), [Petropoulos][petropoulos], [Tyser][tyser], plus **27** SHA-256-pinned `datacache`-managed developmental, placental (`GSE247382`/`GSE89497`/`GSE152248`/`GSE126031`), spermatogenic/PGC (`GSE106487`/`GSE86146`/`GSE142585`/`GSE109033`), epididymis (`GSE148963`), gastrulation (`E-MTAB-6967`), and safety-niche (`GSE213796`/`GSE142653`/`GSE144870`) atlases (`oncoref.developmental`). |
| Protein staining | Which healthy cells stain? Among tumor patients assessed, how many stain positive? | [HPA normal tissue and pathology assays][hpa]. [Scoring and patient counts](hpa-cancer-reference.md) |
| Non-canonical translated ORFs (`uORFs`/`ncORFs`) | Do clean target genes host empirically translated uORFs, or do canonical CTA 9-mers collide with somatic `Unsafe\|Other` uORFs/dORFs? | [`orfdata`](https://github.com/pirl-unc/orfdata) Ribo-seq + MS catalogs via `oncoref.ncorf` (`NCORF_TE_CONTRACT_ID`) and opt-in `PeptideIndex.with_somatic_ncorfs()`. |

Bulk RNA flagged **$bulk_unsafe_n** human protein groups as Unsafe. Other evidence flagged **$non_bulk_added_n** more. The figure includes [*TTN*](antigen-explorer.html?gene=TTN), [*INS*](antigen-explorer.html?gene=INS) and [*ERBB2*](antigen-explorer.html?gene=ERBB2) as examples. Reliable negative staining can raise the RNA cutoff for the same tissue. [Human screening thresholds](#evidence-sources-and-native-tpm-coverage) · [Dog and mouse parameterization (Appendices H–I)](#appendix-h-canine-9615-parameterization-spontaneous-cohorts-cell-lines-and-nomination-ledger) · [Versioned source files](#versioned-source-files).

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

- **Unsafe** ($unsafe_n) groups have normal-tissue or immune-cell evidence that meets an exclusion rule.
- **Other** ($other_n) groups either lack sufficient evidence to resolve a call or fall below both enrichment thresholds.
- **Cancer antigen** (CA, $ca groups) requires at least one qualifying tumor specimen after the eligibility checks.
- **Reproductive antigen** (RA, $ra groups) requires qualifying expression in reproductive tissue or a supported developmental lineage. A specified germ-cell assay can also establish membership.
- **Cancer–testis antigen** (CTA, $cta groups) requires both CA and RA membership.

For each protein, OncoRef compares tumor and reproductive RNA against the same healthy adult reference. It takes the larger of the normal and disposable tissue measurements, with a floor of $floor TPM.

> **Healthy reference = max(normal RNA, disposable-tissue RNA, $floor TPM)**
>
> **Qualifying RNA abundance ≥ $fold × healthy reference**

The normal RNA term is the highest supported donor 95th percentile across vital, protected and manageable organs and sorted immune subsets. The disposable tissue term covers selected tissues such as tonsil and gallbladder. Thymus and reproductive tissues are excluded from the reference.

The [cohort RNA export](api.md#cohort-rna-when-patient-rna-is-unavailable) labels reference percentiles in transcripts per million (TPM) as `oncoref_p50` through `oncoref_p90`, among other breakpoints. The optional synthesis estimate uses the selected percentile and a per-mRNA translation rate. A relative translation weight yields a separate ranking estimate. Neither estimate enters this RNA screen or substitutes for steady-state protein abundance measured by mass spectrometry.

The separate [normal RNA query](api.md#high-expression-in-normal-tissues) identifies genes with high bulk expression in selected tissues. At ≥50 nTPM, HPA v25.1 gives 7,073 genes across the 22 vital tissues in the v23 panel. HPA v23 gives 7,229 on that panel. Adding blood vessel, newly measured in v25.1, gives 7,174. This descriptive gene set has no CTA exemptions and does not change the protein classifications below.

![Antigen classification overview](antigen-whitepaper/classification-overview.png)

*Figure 3.* The overlap of CA and RA contains **$cta** CTAs. Across both sets there are **$union** distinct candidate groups.

> [!IMPORTANT]
> These classifications are expression- and sequence-screening calls, not clinical target certifications. Translation efficiency, proteasomal processing, peptide–MHC presentation, surface topology, and receptor-specific off-target cross-reactivity require direct experimental validation.

## Why bulk RNA alone is insufficient

Looking only at whole-organ bulk RNA leaves dangerous blind spots. OncoRef combines complementary normal-tissue assays—bulk organs, sorted and stimulated immune cells, single-cell clusters, donor-resolved UMI atlases, adult cornea, protein staining/proteomics, and specialized tissue panels—so each one catches what the others miss:

- **Two bulk organ atlases plus sorted and stimulated immune cells.** Bulk RNA removes common housekeeping genes, but any single atlas has sampling gaps and postmortem artifacts. Combining cleaned GTEx v11 donor 95th percentiles (after removing cross-sample sequencing bleed) with HPA v23 tissues and brain regions keeps missing tissues from looking silent. Adding sorted and stimulated immune cells (`HPA`, `DICE`, `Monaco` in human; `ImmGen`, LPS macrophages, splenic NK cells, and `GSE261667` WT IL-2/IL-15 CD8+ CTLs in mouse; `GSE226767`/`GSE247355` PHA-stimulated PBMCs and activated T cells plus 8 healthy whole-cell 10x atlases in dog) catches immune-cell and effector-lymphocyte genes that get diluted out in whole blood without hardcoded exclusion lists.
- **Single-cell RNA atlases.** Grinding up an entire organ averages millions of cells together. A gene expressed at `50 TPM` inside `1%–3%` of vital cells (such as lung alveolar cells, heart muscle cells, eye pigment cells, or brain neurons) drops below `1 TPM` in bulk RNA. Single-cell cluster data (`HPA`, adult cornea `GSE155683`) and donor-level `UMI` counts (`CELLxGENE Census` + `Siletti` brain; `Tabula Muris`; `GSE225599`) spot these localized risks. Requiring `≥2` RNA molecules (`UMIs`) per cell across multiple studies and donors avoids false alarms from background droplet noise, while unfinished nuclear readthrough (*PLAC1*, *DUX4*) is separated from real cytoplasmic mRNA (*MAGEA12*).
- **Antibody staining (`IHC`) and mass spectrometry.** RNA levels do not always match protein levels: stable structural proteins can linger at low RNA levels, while untranslated chromatin leak (*LALBA* in spermatids; *PRAME* in adrenal fibroblasts) can produce `4–12 TPM` of RNA with zero detectable protein. Reliable positive antibody staining in HPA (or `>25–50 ppm` dog tissue mass spectrometry / mouse `GXD` `TS28` staining) directly marks a protein `Unsafe`, whereas confirmed negative human antibody staining grants calibrated extra headroom (`2×` Approved, `4×` Supported, `8×` Enhanced) above borderline bulk RNA.
- **Specialized tissue panels and smell/taste receptor guards.** Standard multi-organ atlases skip mineralized bone, tooth pulp, hair shafts, smell neurons, and taste buds. Adding adult human bone and olfactory panels catches unsafe targets (*SP7* at `193 TPM` in jawbone; *GFY* in `94.1%` of mature smell neurons) as `Unsafe`, while holding unscreened niches (*DSPP*) and single-neuron smell/taste GPCRs (`OR*`, `TAS1R*`, `TAS2R*`, `VN1R*`) out of `CA` and `CTA`.

![Unsafe proteins caught beyond bulk tissue RNA](audits/target-selection-20261110/rebuild/summary/normal-evidence-layers.png)

*Figure 4.* `Unsafe` proteins passing bulk tissue RNA ceilings that are caught by single-cell clusters, sorted immune subsets, normal IHC, donor-replicated rare-cell UMI counts, curated literature, or adult cornea scRNA. Bulk tissue RNA alone flags **$bulk_unsafe_n** `Unsafe` proteins; these six non-bulk modalities catch **$non_bulk_added_n** additional `Unsafe` proteins (bars overlap where multiple non-bulk assays agree).

## Retrospective clinical concordance in TCR-T and TCR-bispecific trials

We grade each reported adverse event before asking what caused it. A systemic reaction can be life-threatening even when healthy-tissue recognition has not been established.

| Reported grade | Benchmark interpretation | Observations |
|---|---|---|
| 🔴 **4–5 · Intolerable** | Life-threatening injury (4) or death due to the event (5). | Two different MAGE-A3 receptors caused fatal cardiac or neurologic injury. Grade 4 systemic events, including cytokine release syndrome (CRS), are listed separately by attribution in [Appendix C](#appendix-c-clinical-regimens-and-receptor-specific-outcomes). |
| 🟡 **3 · Warning** | Severe. Review the injured organ, treatment required and recovery. | Two of three CEA TCR recipients had grade 3 diarrhea. One of 16 gp100 TCR recipients had grade 3 hearing loss. [CEA study](https://pubmed.ncbi.nlm.nih.gov/21157437/) · [gp100 study, Table 2](https://pubmed.ncbi.nlm.nih.gov/19451549/) |
| 🟢 **1–2 · Tolerable in this benchmark** | Mild or moderate. Record the event even when the regimen meets this tolerability criterion. | The gp100 study reported grade 1–2 skin reactions in 15 of 16 patients and grade 2 ocular toxicity in four. Under CTCAE v5, skin hypopigmentation (including vitiligo) has grades 1 and 2. [CTCAE v5, skin hypopigmentation](https://dctd.cancer.gov/research/ctep-trials/for-sites/adverse-events/ctcae-v5-8x11.pdf) |
| **Grade unreported** | Kept separate from all three bands. | The TYR study described vitiligo. We retain the observation without assigning a patient grade from the diagnosis. [TYR study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5935006/) |

Across **$tcr_gold_n** curated regimens, the primary targets in **$tcr_toxic_caught_n/$tcr_toxic_n** examples with documented grade 4–5 target-related injury were Unsafe. **$tcr_safe_cta_kept_n/$tcr_safe_cta_n** tolerated CTA examples retained CTA status, and **$tcr_conservative_n** other tolerated regimens had Unsafe primary targets. These comparisons use a retrospective panel.

The baseline replay reproduced all 19,893 released classifications. Disabling the clinical organ-clearance layer, including its coupled CTAG2 locus attribution, changed one call. CTAG2 moved from CTA to Other:Review. Both regimens with fatal injury still had Unsafe primary targets. Four of the five tolerated CTA examples retained CTA status, and the three other tolerated regimens still had Unsafe primary targets. Withholding one product’s ledger entries at a time gave the same result. Removing lete-cel evidence moved CTAG2 to Other:Review while NY-ESO-1 stayed CTA. The held-out unit in a future evaluation should therefore be the product or receptor, with a dated policy and evidence cutoff fixed before outcomes become available. This replay retains previously calibrated assay rules. No independent held-out clinical result is available here. [Per-regimen calls and clearance provenance](antigen-whitepaper/clinical-clearance-ablation.csv).

[Appendix A. CTAG2 and the rare-cell review gate](#appendix-a-ctag2-and-the-rare-cell-review-gate) · [Appendix C. Clinical regimens and receptor-specific outcomes](#appendix-c-clinical-regimens-and-receptor-specific-outcomes).

![Clinical response or relapse-free survival versus normal-tissue signal](antigen-whitepaper/clinical-response-vs-normal-expression.png)

*Figure 5.* Clinical response across $tcr_gold_n retrospective regimens, with post-transplant relapse-free survival shown for the AML study. The dashed line marks the normal-tissue expression ceiling. The gray band identifies regimens with zero reported response or pending results.

![Normal-tissue assays and clinical clearance for each regimen](antigen-whitepaper/clinical-assay-attribution.png)

*Figure 6.* Each row is one regimen. Crosses mark an Unsafe finding, checkmarks identify staining or clinical evidence used in curation, and exclamation marks flag sequence similarity. The right column gives the observed clinical outcome.

## Decision tree, attrition, and the 10× enrichment rule

The normal-tissue and eligibility checks leave **$shared** human protein groups for comparison. **$union** qualify as cancer antigens, reproductive antigens or both.

![Qualifying tumor samples per human CA-only or CTA protein group](antigen-whitepaper/tumor-sample-support.png)

*Figure 7.* One qualifying tumor sample supports 78 of $cta CTAs and 16 of $ca_only CA-only groups. The remaining groups have support from two or more samples. [Tumor ranking table](antigen-whitepaper/tumor-ranks.csv).

![Cumulative distribution of reproductive enrichment by released category](antigen-whitepaper/reproductive-fold-distribution.png)

*Figure 8.* The curves show the fraction of protein groups at or below each reproductive fold value among the 908 groups measured on both axes. The dashed line marks 10×. The other 18,985 groups have at least one missing fold measurement, including all 18,256 Unsafe groups.

![Tumor and reproductive enrichment for 908 measured human protein groups](antigen-whitepaper/joint-enrichment.png)

*Figure 9.* Each point is one group. Prior to sorted spermatogenic-stage resolution (`GSE106487`), *LIPJ* sat at 17.43× in tumor and 9.64× in bulk testis (now promoted to `CTA` at 32.1× in round spermatids). Three additional CTAs below the bulk reproductive threshold qualify through the protamine-diluted germline rule, and two fetal-organogenesis CTAs (`AMELX`, `HOXB1`) qualify via replicated developmental `UMI-CPM`. Four RA-only olfactory receptors above the tumor threshold lack coverage of normal olfactory epithelium. [Assay adjudications](audits/assay-boundary-near-self-20261123/index.md).

Each protein group carries one released category. Unresolved proposals appear alongside it with a reason, date and sources. [Appendix B. TRIM49 and a pending retinal adjudication](#appendix-b-trim49-and-a-pending-retinal-adjudication) · [Pending reviews](antigen-explorer.html#pending).

![OncoRef classification decision tree](audits/target-selection-20261110/rebuild/summary/decision-tree.png)

*Figure 10.* Exact classification decision tree showing every binary gate, precedence order, and historical baseline leaf count across the coding proteome.

![Proteome-wide attrition across screening gates](audits/target-selection-20261110/rebuild/summary/funnel-all.png)

*Figure 11.* Sequential attrition across screening gates, assigning each excluded protein once at its first failing gate. The broken x-axis above 3,000 keeps post-bulk filters readable. [Baseline step counts (CSV)](audits/target-selection-20261110/rebuild/summary/funnel-all.csv).

The following plots show the **$assessed** groups with complete healthy-panel measurements. These include **$other_compared** groups held in Other. A group can cross the expression threshold while its normal-cell coverage or locus attribution is still unresolved.

![Cancer enrichment relative to the healthy adult baseline](audits/target-selection-20261110/rebuild/summary/cancer-enrichment.png)

*Figure 12.* Cancer enrichment (<span class="cat cat-ca">CA</span>) across compared protein groups (values below 0.05 TPM clipped to the axis floor).

![Reproductive and developmental enrichment relative to the healthy adult baseline](audits/target-selection-20261110/rebuild/summary/reproductive-enrichment.png)

*Figure 13.* Reproductive and developmental enrichment (<span class="cat cat-ra">RA</span>) against the identical healthy adult baseline (values below 0.05 TPM clipped to the axis floor).

Exclusive category and locus counts across the current `$policy` catalog:

$partition

The catalog records whether tumor expression arises outside the normal reproductive tissue of origin. Cultured cell lines can help interpret a tumor signal. Cancer membership requires a qualifying *in vivo* witness. [Appendix D. Tumor lineage, assay attribution and anatomical coverage](#appendix-d-tumor-lineage-assay-attribution-and-anatomical-coverage).

![Ectopic and lineage-retained tumor expression by species](antigen-whitepaper/tumor-lineage-activation.png)

*Figure 14.* Tumor expression can occur outside the source organ, in the corresponding lineage, or in both. Counts are protein groups.

![Mouse expression in tumors compared with pure cancer cell lines](antigen-whitepaper/mouse-tumors-and-cell-lines.png)

*Figure 15.* High expression in a graft paired with low expression in cultured cancer cells can reflect infiltrating immune cells. The comparison includes `$mouse_cell_lines_n` pure mouse cancer cell lines.

![Chemosensory receptor classifications in three species](antigen-whitepaper/chemosensory-receptor-calls.png)

*Figure 16.* No chemosensory receptor group receives CA-only or CTA status in any of the three species. Colors show how the remaining groups were classified.

## Published CTA, oncofetal, and placental lists

### Three published CTA gene lists

How much do large expression surveys agree on *which* genes to call? Wang and da Silva started with expression in whole testis. Bruggeman started with individual germ-cell populations. All three examined human tumors. Their supplementary tables make it possible to compare their nominations gene by gene.

| Study | How a gene entered the published list | Genes in source list | Mapped protein groups |
| --- | --- | ---: | ---: |
| [Wang et al. (2016)](https://doi.org/10.1038/ncomms10499) | Testis-specific expression and activation across a survey of 19 cancer types. Supplementary Data 3A contains the broad protein-coding CT list. | 1,019 | $wang_groups |
| [da Silva et al. (2017)](https://doi.org/10.18632/oncotarget.21715) | Of 1,103 testis-enriched genes, 745 met the tumor-expression criterion in at least 10% of samples from at least one of 15 cancer types (Supplementary Table 2). | 745 | $dasilva_groups |
| [Bruggeman et al. (2018)](https://doi.org/10.1038/s41388-018-0357-2) | Expression in microdissected male germ cells, low expression in healthy somatic tissues and high expression in tumors. The authors called these germ cell–cancer genes (Supplementary Dataset 1D). | 756 | $bruggeman_groups |

![Venn diagram comparing the protein groups nominated by Wang, da Silva and Bruggeman.](antigen-whitepaper/three-paper-cta-overlap.png)

*Figure 17.* **$three_paper_shared of $three_paper_union distinct protein groups appear in all three lists.** Each number counts the groups in that region alone. *LIN28B* and *TTK* are examples in the three-way intersection. We mapped the source genes to the human coding catalog, counting loci that encode identical proteins once per study. The comparison includes every mapped nomination regardless of its OncoRef label. [Download membership by protein group](antigen-whitepaper/three-paper-cta-membership.csv) · [Source tables and mapping](cta-landscape-sources.md#complete-source-sets).

![Released categories for each disjoint region of the three published lists.](antigen-whitepaper/three-paper-overlap-calls.png)

*Figure 18.* Where do the nominated proteins end up? Of the 45 groups on all three lists, 10 are released CTAs, 33 are Unsafe and two are Other. Counts in each row sum to the number of distinct protein groups in that region. A pair names groups absent from the third list. The group labels below identify two examples in every region.

$three_paper_examples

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
| **OncoRef (this report)** | Human (**$cta**), Dog (**$dog_cta**), Mouse (**$mouse_cta**) | Bulk + donor scRNA UMI + cornea + IHC/MS + stimulated immune | Germline + embryo + placenta; `CTA-M`/`F`/`P`/`MF` host routing | Protein groups + 0/1/2-mm canonical & somatic ncORF subtraction | **$tcr_gold_n** TCR-T trials + **$human_cell_lines_n** cell lines; parameterizable Python API |

### The broader literature curation

OncoRef maps **$lit_sources** curated papers across four antigen families: classical CTA / cancer–germline catalogs, oncofetal / DUX4 / early-embryo programs, placental and reproductive catalogs, and focused single-gene or tumor-vasculature studies. Literature citations are provenance metadata; a published nomination never overrides normal-tissue expression.

Retention tracks how strictly each paper screened healthy tissues. Focused modern CTA and DUX4 studies (`Seager et al. 2024`, `Chew et al. 2019`, `Carter et al. 2023`, `Loriot et al. 2025`) retain **34%–67% CTAs**, whereas broad germ-cell, microarray, ZGA, and cancer–placenta lists (`Bruggeman et al. 2018`, `Smith et al. 2023`, `Jamin et al. 2021`, `Bradley et al. 2020`) are **92%–100% `Unsafe`** under modern adult somatic screening.

![Published CTA, oncofetal, and placental lists under OncoRef screening](audits/target-selection-20261110/rebuild/summary/literature-sources-retention.png)

*Figure 20.* Share of mapped protein groups (`n` shown per study) retained as <span class="cat cat-cta">CTA</span>, <span class="cat cat-ca">CA only</span>, or <span class="cat cat-ra">RA only</span> versus assigned to <span class="cat cat-other">Other</span> or <span class="cat cat-unsafe">Unsafe</span>. [Full 149-source table (CSV)](audits/target-selection-20261110/rebuild/summary/literature-sources.csv).

### Human CTA literature overlap

![Three-way Venn diagram of human CA, RA and published CTA or cancer-germline nominations. The entire CA and RA intersection is OncoRef CTA.](antigen-whitepaper/literature-cta-overlap.png)

*Figure 21.* **OncoRef CTA = CA ∩ RA**, regardless of literature membership. The teal region includes $cta_in_literature groups nominated in the curated CTA or cancer-germline sources and $cta_outside_literature without a nomination in those sources. The dashed circle counts each mapped protein group once when any member gene has a nomination. Region counts are exact and circle areas are schematic. [Protein groups and source DOIs](antigen-whitepaper/literature-cta-overlap.csv) · [Source classifications](audits/target-selection-20261110/rebuild/summary/literature-sources.csv).

The broader analysis below also includes placental and oncofetal nominations. Across those sources, **$published_surviving** of **$published_noms** published nominations meet CA or RA criteria and **$published_outside** fall outside both sets.

![Attrition of published CTA and oncofetal nominations](audits/target-selection-20261110/rebuild/summary/funnel-published.png)

*Figure 22.* Sequential attrition of **$published_noms** published CTA/oncofetal nominations through the same gates, leaving **$published_surviving** candidates. [Baseline step counts (CSV)](audits/target-selection-20261110/rebuild/summary/funnel-published.csv).

## Peak tumor expression and edge cases

Across the **$union** candidate union, **$union_ge_100** protein groups reach **≥100 TPM** in at least one QC-passing tumor sample, **$union_ge_1000** reach **≥1,000 TPM**, and **$union_patients_ge_10** have **≥10 known independent patients** crossing the `$fold×` cutoff. Median peak tumor expression is **$cta_median_tpm TPM** for `CTA` and **$ca_only_median_tpm TPM** for `CA only`.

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

Biological <span class="cat cat-cta">CTA</span>, <span class="cat cat-ca">CA</span>, and <span class="cat cat-ra">RA</span> labels record where a protein is expressed, not what a particular patient can safely lose. Default biological sets leave reproductive tissues unprotected until you opt in. Downstream patient profiles (`female-patient`, `male-patient`, lactation, pregnancy, or custom overrides) mark each compartment as <span class="cat cat-protect">Protect</span>, <span class="cat cat-loss">Accept loss</span>, or <span class="cat cat-absent">Absent</span> ([rules and limits](host-selection.md)). Protecting testis narrows the **$cta** biological CTAs to **$testis_protected_cta** retained candidates; pregnancy leaves **$pregnant_retained** retained (**$pregnant_unresolved** unresolved due to incomplete developmental coverage, **$pregnant_excluded** excluded by expression in a protected organ).

![Patient anatomy and organ-loss choices across profiles](audits/target-selection-20261110/rebuild/summary/host-profiles-matrix.png)

*Figure 23.* Compartment choices (<span class="cat cat-protect">Protect</span>, <span class="cat cat-loss">Accept loss</span>, <span class="cat cat-absent">Absent</span>, or unprotected) across standard patient profiles.

![Patient-profile screening outcomes for biological CTAs](audits/target-selection-20261110/rebuild/summary/host-profiles-outcomes.png)

*Figure 24.* Downstream screening outcomes across biological CTAs under each patient profile. Filtering a candidate out for one patient narrows the target list and expands the peptide-subtraction background without relabeling its biological <span class="cat cat-cta">CTA</span> identity.

### Sex-restricted reproductive antigens and cross-sex CTAs

Because male and female reproductive organs are anatomically distinct, an antigen restricted to one sex's reproductive tract has no normal target organ in non-pregnant, non-lactating patients of the opposite sex. Crucially, `HostContext` (`oncoref.host_context`) uses the **same `Protected` + negative-IHC calibration as Stage 1 somatic safety (`8.0 TPM / 8.0 nTPM` base ceiling, raised `2×` to `16.0 TPM / 16.0 nTPM` in human compartments where routine IHC is `not_detected`)**—empirically anchored by the Clinical TCR Gold Standard (`IMA203` on *PRAME* at `10.93 TPM` adrenal / `12.0 nTPM` heart fibroblasts with negative IHC and `0` organ toxicity at `52.5%` ORR). Every Reproductive Antigen (**$ra** RAs) and Cancer–Testis Antigen (**$cta** CTAs) belongs to **one of four mutually exclusive host-physiology classes** (**`RA-M` / `CTA-M`**, **`RA-P` / `CTA-P`**, **`RA-F` / `CTA-F`**, **`RA-MF` / `CTA-MF`**, with `RA-{M,P,F,MF}-only` denoting `RA \ CA` rows):

$sex_partition_table

The cross-sex asymmetry remains stark even after rescuing adult female oocyte expression: **$cta_female_safe_n** of **$cta** CTAs (`CTA-M + CTA-P`, **$cta_female_safe_pct%**) clear every adult female organ in non-pregnant, non-lactating women, whereas **$cta_male_safe_n** (`CTA-F + CTA-P`, **$cta_male_safe_pct%**) pass the specified adult male host-organ screen, with **`CTA-M` outnumbering `CTA-F` by $cta_m_f_ratio to 1 (`$cta_m_n` vs. `$cta_f_n`)** and **`RA-M` outnumbering `RA-F` by $ra_m_f_ratio to 1 (`$ra_m_n` vs. `$ra_f_n`)** ([download full sex-restricted table](antigen-whitepaper/sex-restricted-antigens.csv)).

![Classification by reproductive lineage](antigen-whitepaper/reproductive-lineage-classifications.png)

*Figure 25.* Each row follows a set of mammary, oocyte, meiotic, Müllerian or placental genes through classification. Segment widths show the share of each lineage in each category. [Gene-level audit](antigen-whitepaper/female-lineage-audit.csv).

![Expression in adult male and female organs](antigen-whitepaper/adult-organ-exposure.png)

*Figure 26.* Each point is a human CTA. The axes show its highest expression in adult male and non-pregnant, non-lactating female organs. Dashed lines mark the organ-screen cutoffs.

[Appendix E. Mammary, ovarian and placental lineages](#appendix-e-mammary-ovarian-and-placental-lineages).

## Comparative multi-species framework: human, dog, and mouse

OncoRef applies one mathematical definition of <span class="cat cat-ca">CA</span>, <span class="cat cat-ra">RA</span>, <span class="cat cat-cta">CTA</span>, `tumor_activation_mode`, pure *in vitro* cell-line purity tracking, and the 4-way physiological sex-restriction partition (`RA-M`/`CTA-M`, `RA-F`/`CTA-F`, `RA-P`/`CTA-P`, `RA-MF`/`CTA-MF`) across **human (`9606`)**, **domestic dog (`9615`)**, and **laboratory mouse (`10090`)**—with all species-native normal, immune, single-cell, protein, developmental, and tumor screens active in every species and zero cross-species label borrowing ([Appendices H–J](#appendix-h-canine-9615-parameterization-spontaneous-cohorts-cell-lines-and-nomination-ledger), [dataset bindings CSV](antigen-whitepaper/species-datasets.csv), [cross-species ortholog concordance CSV](antigen-whitepaper/cross-species-orthologs.csv)).

$species_summary_table

![Tumor specimens in each dog cohort](antigen-whitepaper/dog-tumor-cohorts.png)

*Figure 27.* The released dog catalog includes $dog_tumor_samples_n specimens in $dog_cohorts_n cohorts. The annotations count CTAs whose highest tumor measurement came from each cohort.

![Tumor specimens in each mouse cohort](antigen-whitepaper/mouse-tumor-cohorts.png)

*Figure 28.* The released mouse catalog includes $mouse_tumor_samples_n tumor specimens in $mouse_cohorts_n cohorts. The cohorts include grafts, genetically engineered tumors and carcinogen-induced tumors.

![Reproductive organ profiles of CTAs by species](antigen-whitepaper/species-cta-organ-profiles.png)

*Figure 29.* Colors show the share of released CTAs in each organ profile. Male reproductive restriction is the most frequent profile in all three species.

### *Homo sapiens* (taxon 9606)

The human catalog groups **$loci** coding loci into **$n** protein groups. Across **$total_cohorts** tumor cohorts, **$cta_ectopic_any_n** of **$cta** CTAs reached the tumor threshold outside their reproductive tissue of origin.

### *Canis lupus familiaris* (taxon 9615)

The dog catalog includes **$dog_tumor_samples_n** tumor specimens in **$dog_cohorts_n** cohorts. Of **$dog_n** protein groups, **$dog_cta** qualify on both expression routes, **$dog_ca_only** only in cancer and **$dog_ra_only** only in reproductive tissue. The **$dog_cell_lines_n** cultured lines provide a separate comparison. [Dog cohorts and normal-tissue sources (Appendix H)](#appendix-h-canine-9615-parameterization-spontaneous-cohorts-cell-lines-and-nomination-ledger).

### *Mus musculus* (taxon 10090)

The mouse catalog includes **$mouse_tumor_samples_n** tumors in **$mouse_cohorts_n** cohorts and **$mouse_cell_lines_n** cultured lines. Of **$mouse_n** groups, **$mouse_cta** qualify on both routes, **$mouse_ca_only** only in cancer and **$mouse_ra_only** only in reproductive tissue. [Mouse cohorts (Appendix I)](#appendix-i-murine-10090-parameterization-in-vivo-cohorts-cell-lines-and-p1a-audit) · [Cross-species orthology (Appendix J)](#appendix-j-human-malignant-cancer-cell-line-purity-panel-and-cross-species-cta-orthology).

An earlier expansion audit (`2026-12-03`) evaluated 22 additional *in vivo* animal cohorts using OncoRef's shipped AA21 (`U` selenocysteine-aware), all-isoform sequence-anchored cross-assembly synonym indexes (`oncoref.species_synonyms`, spanning `mm9`/`mm10`→`GRCm39` and `CanFam3.1`/`RefSeq 106`/`ROS_Cfam_1.0`→Ensembl 98), strict `≥200` OR/`Olfr` gDNA QC (`NaN` fail-closed on low-OR panels), and zero-fill elimination—motivating the subsequent full catalog promotion and cross-species data-source audit that established the current **$mouse_cta** mouse CTAs (`$mouse_cohorts_n` cohorts, `$mouse_tumor_samples_n` tumors) and **$dog_cta** dog CTAs (`$dog_cohorts_n` malignant cohorts, `$dog_tumor_samples_n` tumors). [Expansion audit (2026-12-03)](audits/animal-tumor-expansion-20261203/index.md) · [Earlier intake manifests](audits/animal-tumor-intake-20261130/index.md).

## Methods: protein grouping, sources, and thresholds

### Protein-group counting unit

Source gene identifiers across RNA, single-cell, and protein atlases map to human **Ensembl 115** loci. Each locus gets one qualified reference translation—preferring **MANE Select** on the primary assembly, then **Ensembl canonical**—checked for coding biotype, complete start/stop codons, uninterrupted ORF, and absence of translation conflicts ([transcript selection audit](audits/cta-transcript-selection-20261108/index.md)).

Paralogous loci encoding identical proteins (`SPANXA1/2`, `XAGE1A/B`, `VCY/1B`) collapse into one protein group by representative amino-acid sequence even when cDNAs differ. Wherever sample identities exist, member-locus expression is summed within each sample before comparing across cohorts. The **$missing_seq** records lacking a qualified representative sequence stay visible; missing translation blocks admission even when RNA is measured ([sequence and peptide-subtraction API](antigen-sequences.md)).

### Evidence sources and native-TPM coverage

The [source inventory](#versioned-source-files) records **$files** versioned files. The tissue audit lists **$tissue_rows** source and context combinations. The human tumor comparison includes **$total_cohorts** cohorts. Each assay retains its native units. [Sources by assay](#human-evidence-in-the-figure) · [Tumor cohort index](#human-tumor-rna-sources).

![Native-TPM coverage across somatic, immune, disposable, and thymic tissues](audits/target-selection-20261110/rebuild/normal-rna/tpm-coverage-somatic.png)

*Figure 30.* Native-TPM tissue coverage across somatic organs, immune subsets, disposable tissues, and thymus (empty out-of-panel columns omitted). Colored cells mark qualifying coverage for at least one assessed protein group; gray marks no qualifying coverage.

![Native-TPM coverage across neural, ocular, reproductive, and developmental tissues](audits/target-selection-20261110/rebuild/normal-rna/tpm-coverage-neural-repro.png)

*Figure 31.* Native-TPM coverage across brain, eye, nerve, reproductive, and embryonic tissues. **Qualifies RA** marks individual reproductive samples or supported embryo-lineage means capable of qualifying `RA`; **Context only** marks tissue summaries retained for display.

<details markdown="1">
<summary>Exact quantitative gate thresholds and rare-cell provenance rules</summary>

* **Bulk, cluster, and immune RNA ceilings:** Base limits in TPM and nTPM are **$rna_bases**. Matched negative IHC across routine contexts of the tissue raises the ceiling by 2× (Approved), 4× (Supported), or 8× (Enhanced), alongside limited registry clinical adjustments. Exceeding a `Vital` or `Protected` ceiling establishes `Unsafe`; `Manageable` establishes `Unsafe` only above **$manageable_ceiling**.
* **Donor-resolved rare-cell RNA and consortium provenance:** Evaluated in native UMI counts per adult donor and named cell type. In a `Vital` population, a donor signal requires **≥$cells cells** and **≥$pct%** of cells with ≥2 molecules (replicated across independent study groups), or **≥$frequent%** in a single study; `Protected` populations double those frequency cutoffs. Shared consortium collections (Baylor/Chen eye, Sanes eye, Allen reference brain, Michigan kidney, Teichmann heart) and donors embedded in integrated atlases (HLCA, Baylor/Chen eye, SEA-AD) are resolved to their original study group and biological donor ID before counting replication. Replicated signals without locus mapping risk (or with independent bulk or gene-specific confirmation) establish `Unsafe`; unresolved locus attribution or single-study signals go to `Other:Review`.
* **Structural and home-tissue gates:** Unsupported nested sequences, read-through loci, or ≥95% 9-mer containment in `Unsafe` proteins produce `Other:Sequence`. A curated adult normal tissue outside the native-TPM panels (*DSPP* odontoblasts) or an unvalidated monogenic chemosensory GPCR (`OR*`, `TAS1R*`, `TAS2R*`, `VN1R*`) assigns `Other:Unscreened tissue` when `RA` is negative (or `Reproductive Antigen only` when `RA` qualifies); fetal-only tissues (*AMELX* in developing tooth epithelium) keep their developmental scope.
* **Eligibility and Disposable cap:** Eligibility requires complete coverage across **$required** healthy contexts, target peak above every measured non-reproductive and Disposable value, and Disposable expression ≤ **$cap** TPM and ≤ **$cap** nTPM.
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
| **[Tumor cohorts](#human-tumor-rna-sources)** | Per-sample matrices, sample/patient IDs, `≤2.5%` OR gDNA QC, homologous vs. ectopic cohort provenance | **$total_cohorts** *in vivo* cohorts qualify `CA` and populate `tumor_activation_mode`. |
| **[Curated papers and proteomics](cta-publication-sources.md) and [TCR trials](#retrospective-clinical-concordance-in-tcr-t-and-tcr-bispecific-trials)** | Nominated gene lists, normal counterevidence, **$tcr_gold_n** clinical `TCR-T`/`ImmTAC` benchmarks | Calibrate proxy safety ceilings and enforce isoform-scoped clinical organ clearance. |

</details>

### Human tumor RNA sources

The release uses $baseline_cohorts baseline cohorts and three further cohorts with verified linear TPM measurements (thymic carcinoma, basal cell carcinoma and cutaneous squamous cell carcinoma). The November 10 audit assessed $cohorts of the baseline cohorts. Several diagnostic subgroups share a parent study and can share patients. [Original coverage audit](audits/target-selection-20261110/rebuild/tumor-source-coverage.csv).

<details markdown="1">
<summary>Browse all $total_cohorts cohorts by upstream source</summary>

$tumor_sources

</details>

### Versioned source files

The download links identify the exact inputs in the inventory, including processed OncoRef tables. The tumor cohort index above links to the originating studies. [Download inventory with versions and SHA-256 checksums](antigen-whitepaper/sources.csv).

<details markdown="1">
<summary>Browse $files files by evidence type</summary>

$sources

</details>

## Reproducing the catalog and downloads

Every external reference file and per-sample tumor matrix required for a clean rebuild (policy `$policy`) is SHA-256-pinned and fetched through OncoRef's uniform CLI (no out-of-band downloads or machine-local paths):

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

Cross-cohort tumor matrices come from distinct studies and processing pipelines; OncoRef enforces nonnegative comparable TPM and `≤2.5%` olfactory-receptor gDNA library QC rather than cross-study batch correction. Segregated pure malignant human cancer cell lines (`$human_cell_lines_n` HPA v23 / DepMap 24Q4 lines in `human.cell_lines()`, never granting `CA`/`CTA` on their own) corroborate **`$human_cta_rep_in_cl_n/$human_cta_rep_n` (`$human_cta_rep_in_cl_pct%`)** of replicated human CTAs at `≥10× H₀` versus **`$human_cta_single_in_cl_n/$human_cta_single_n` (`$human_cta_single_in_cl_pct%`)** of single-sample CTAs; cell-line-silent bulk tumor peaks still require tumor `scRNA-seq`, `IHC`, or `RNAscope` confirmation to exclude infiltrating normal stromal or immune cells. Under AA20 canonical-isoform qualification, `$missing_seq` zero-sequence human protein groups (including selenoproteins and non-AUG initiations) remain blocked from admission pending full AA21 bipartite isoform modeling. In rare-cell atlases, count matrices cannot separate paralog cross-mapping from genuine sparse transcription without read-level realignment or locus-specific assays (as in *CTAG2*), and while known consortium collections and integrated-atlas donor overlaps are deduplicated, undocumented donor reuse across unrelated public studies cannot be ruled out. Single-sample RNA peaks do not measure intratumoral clonality, translated protein abundance, peptide–MHC presentation, or receptor-specific structural mimicry (such as *MAGEA3* `a3a → TTN`).

### Reference and download index

| Resource | Contents |
|---|---|
| [Interactive antigen explorer](antigen-explorer.html) | Multi-species interactive browser across human, dog, and mouse with physiological sex presets, ectopic/replication toggles, and CSV export |
| [Readable Antigen Preprint (`preprint/index.md` & PDF)](preprint/index.md) | Concise, narrative manuscript covering selection rules, flagship CTAs, literature near-CTAs, clinical TCR-T safety & ORR, population burden vs. TMB/ICI, and comparative species summary ([surface topology CSV](preprint/tables/candidate-surface-topology.csv)) |
| [66-protein `CA only` functional review](audits/ca-only-functional-review-20261127/index.md) | Primary-literature molecular biology and adult human micro-niche resolution across all 66 baseline `CA only` proteins (`7 → Unsafe`, `6 → Other:Review`, `53` retained) |
| [Canine, murine & ortholog appendices (Appendices H–J)](#appendix-h-canine-9615-parameterization-spontaneous-cohorts-cell-lines-and-nomination-ledger) | Full dog (`9615`) and mouse (`10090`) dataset bindings, *in vivo* cohorts, pure cell-line panels (`$human_cell_lines_n` human / `$dog_cell_lines_n` dog / `$mouse_cell_lines_n` mouse), and `$ortholog_total_keys_n`-family ortholog ledger |
| [Near-CTA literature forensic audit (`near-cta-literature-audit.csv`)](antigen-whitepaper/near-cta-literature-audit.csv) | Assay-by-assay somatic evidence, modality notes, and `hitlist` MHC-IP MS audit for 13 iconic literature near-CTAs ([Appendix G](#appendix-g-forensic-audit-of-popular-literature-near-ctas-counterfactual-thresholds-and-mhc-ip-ms-complementarity)) |
| [Summary figures and distributions](audits/target-selection-20261110/rebuild/summary.md) | Threshold heatmaps, scale distributions, rare-cell plots, and stage breakdowns |
| [Classification rules](target-selection.md) · [Build guide](curation.md) | Policy contract, CLI commands, and reproducible build instructions |
| [Tissue injury hierarchy](tissue-hierarchy.md) · [Tissue tiers](tissue-tiers.md) · [Patient-specific filtering](host-selection.md) | Cited adult organ and cell-type injury assessments and patient-profile filtering |
| [Sequence API and peptide subtraction](antigen-sequences.md) · [Data download API](antigen-data.md) | Ensembl 115 reference translations, k-mer subtraction, and programmatic dataset retrieval |
| [Registered file inventory (`sources.csv`)](antigen-whitepaper/sources.csv) | All **$files** pinned source files, catalog selectors, and SHA-256 digests |
| [Studied CTA dispositions (`studied-proteins.csv`)](antigen-whitepaper/studied-proteins.csv) | Full measurements and exclusion reasons for all **$studied** published or clinical anchor proteins |
| [Candidate tumor rankings (`tumor-ranks.csv`)](antigen-whitepaper/tumor-ranks.csv) | Peak tumor TPM, folds, cohort/sample IDs, and patient counts for all **$union** candidates |
| [Curated literature sources (`literature-sources.csv`)](audits/target-selection-20261110/rebuild/summary/literature-sources.csv) | Disposition counts across all **$lit_sources** catalog-mapped papers grouped by antigen class |
| [Clinical TCR gold-standard benchmark (`clinical-tcr-gold-standard.csv`)](antigen-whitepaper/clinical-tcr-gold-standard.csv) | Potency-proven human `TCR-T` and `ImmTAC` target, response, and clinical toxicity curation (**$tcr_gold_n** regimens) evaluated against OncoRef's safety proxies |
| [Sex-restricted antigens (`sex-restricted-antigens.csv`)](antigen-whitepaper/sex-restricted-antigens.csv) | Disjoint 4-way `RA-M`/`CTA-M`, `RA-F`/`CTA-F`, `RA-P`/`CTA-P`, and `RA-MF`/`CTA-MF` calls across all **$ra** human RAs with organ TPMs |
| [Female-lineage CTA audit (`female-lineage-audit.csv`)](antigen-whitepaper/female-lineage-audit.csv) | Gene-by-gene disposition, BRCA/`TNBC`/OV/UCEC/UCS/CESC tumor peaks, and gating normal/male measurements across **$female_audit_n** canonical mammary, oocyte, meiotic, Müllerian, and placental genes |
| [Cross-species CTA orthologs (`cross-species-orthologs.csv`)](antigen-whitepaper/cross-species-orthologs.csv) | Ortholog mapping and native catalog calls across **$ortholog_total_keys_n** mammalian CTA families in human (`9606`), dog (`9615`), and mouse (`10090`) |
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

**[*CTAG2*](antigen-explorer.html?gene=CTAG2) is released as `$ctag2_classification`.** CTAG2 (LAGE-1, `ENSG00000126890`) qualifies on both tumor and reproductive expression. Its classification depends on how the policy handles replicated RNA signals in normal lung and brain. A replay that withholds either of two adjudications leaves the group in `Other:Review`. These are counterfactual runs of the same policy. CTAG2 has no pending category change in this release. [Released measurements](antigen-whitepaper/tumor-ranks.csv) · [Four-run replay](antigen-whitepaper/ctag2-decision-replay.csv).

### How far above threshold is CTAG2?

The limiting healthy reference is **$ctag2_reference TPM** in **$ctag2_site**, which sets the $fold× threshold at **$ctag2_bar TPM** using unrounded measurements. Testis reaches **$ctag2_repro TPM ($ctag2_fold×)**. The strongest tumor sample is ovarian carcinoma at **$ctag2_tumor TPM ($ctag2_tumor_fold×)**. Across **$ctag2_types cancer types**, **$ctag2_samples tumor samples** and **$ctag2_patients known independent patients** cross the threshold. The ovarian peak is one observation within that broader support. [Tumor ranking and sample identifier](antigen-whitepaper/tumor-ranks.csv).

### Why the normal-cell signal matters

The donor-resolved review found repeated signals in two organs. The fraction in the table is for the strongest donor in each population. It measures detection within sampled cells.

$ctag2_cells

The strongest lung finding is in alveolar type 2 cells. The brain finding comes from single-nucleus measurements. At Xq28, CTAG2 shares **$ctag2_shared** of the transcript 31-mers assessed in the locus review with close relatives, including CTAG1A/B. Shared sequence and overlapping transcription limit assignment of a sparse nuclear signal to CTAG2. The percentage describes sequence overlap. It does not quantify the fraction of neuronal reads attributable to any one gene. The policy accepts a locus-attribution review for brain and a separate product-specific review for lung. The underlying atlas findings retain their original unresolved grades. [Donor-level findings](audits/normal-cell-atlas-20261110/rare-cell/findings.csv) · [Locus and organ adjudications](audits/clinical-organ-clearance-20261123/index.md).

### Which inputs change the call?

Each run used the same $n protein groups, expression data, thresholds and other adjudications. We independently withheld the CTAG2 lete-cel ledger entry and the CTAG2 Xq28 attribution record, leaving the NY-ESO-1 entry and the TBI-1301 control in place. The policy releases the rare-cell hold only when both the attribution and a cleared CTAG2 entry covering lung are present.

$ctag2_replay

The release depends on two judgments with different evidence. With both records present, the released classification reproduces exactly. With either or both records withheld, only CTAG2 changes among the $n groups. The separate product-level replay also retained NY-ESO-1 when lete-cel evidence was withheld. [Four-run data](antigen-whitepaper/ctag2-decision-replay.csv) · [Product-level replay](antigen-whitepaper/clinical-clearance-ablation.csv).

### What the clinical record can establish

| Evidence | Finding and scope |
|---|---|
| **Lete-cel and the shared antigen** | The myxoid/round-cell liposarcoma pilot treated 20 patients selected for NY-ESO-1 expression. Two of ten and four of ten responded in the two cohorts. Because lete-cel recognizes an epitope shared with LAGE-1a, a response does not identify which gene supplied the presented antigen. The ledger credits lung and urinary bladder for this product and epitope on the basis of the clinical review. [Primary pilot report](https://doi.org/10.1200/JCO-24-01466) · [Organ-clearance ledger](audits/clinical-organ-clearance-20261123/index.md). |
| **Isoforms** | The clearance applies to LAGE-1a (`ENST00000369585`). LAGE-1b (`ENST00000247306`) lacks the clinically recognized epitope and remains unverified. The released CTA label counts one protein group. [Isoform review](audits/clinical-organ-clearance-20261123/index.md). |
| **Lung and a second receptor** | The TBI-1301 phase I study reported grade 3 lung injury. Its mechanism remained unresolved. The catalog keeps that product’s entry blocked and gives it no credit toward the lete-cel clearance. [Primary TBI-1301 report](https://pubmed.ncbi.nlm.nih.gov/35768164/). |
| **Heart and brain** | Heart RNA and cardiomyocyte immunostaining disagree. The lete-cel pilot also reported a potentially treatment-related cardiac arrest on day 161 after progression, with hypotension, renal insufficiency and intervening treatment. Causation remains unresolved. Neither heart nor brain carries clinical organ clearance. [Primary pilot report](https://doi.org/10.1200/JCO-24-01466) · [Cardiac evidence review](audits/ctag2-heart-evidence.md). |

The key uncertainty is whether the observed signals reflect CTAG2-specific protein or peptide presentation in the implicated normal cells. A locus-resolved, isoform-specific observation in those cells would bear directly on that uncertainty. Withholding evidence in a replay tests dependence on an assumption. It provides no independent estimate of toxicity risk for a future regimen.

## Appendix B. TRIM49 and a pending retinal adjudication

**[*TRIM49*](antigen-explorer.html?gene=TRIM49) is released as `$trim49_current`. Reviewers proposed `$trim49_proposed` on $trim49_date.** TRIM49 illustrates how new evidence enters the catalog before a policy revision. The proposal is attached to its exact protein group, `$trim49_entity`. Related TRIM49-family genes have separate records. [Pending reviews in the explorer](antigen-explorer.html#pending) · [Dated adjudication](audits/cta-nomination-adjudications-20261129/index.md).

Yi and colleagues localized TRIM49 protein to the retinal pigment epithelium (RPE) in human retina. They also found homozygous TRIM49 variants in two unrelated people with retinitis pigmentosa and reported impaired autophagy and photoreceptor outer-segment handling in RPE cell models. For the catalog, localization in a healthy human sensory tissue matters directly. The genetics and cell biology help explain why loss of function there could matter. [Primary TRIM49 study, especially Fig. 3](https://doi.org/10.1002/advs.202512305).

These observations support the proposed normal-tissue exclusion. The study did not measure receptor-specific toxicity or the abundance of a particular peptide–HLA complex in an intact human eye. The dated proposal and its rationale appear alongside the current CTA label until a versioned decision changes it. [Adjudication records](audits/cta-nomination-adjudications-20261129/adjudications.csv).

## Appendix C. Clinical regimens and receptor-specific outcomes

Healthy-tissue bulk `TPM`, single-cell `nTPM`, immunohistochemistry, donor-resolved rare-cell `UMI` counts, and `1-mismatch` peptide-overlap screens are **mechanistic proxies**—not direct measurements of human T-cell toxicity. The empirical gold standard for intracellular target safety is **human clinical experience with peptide–MHC-directed T-cell receptors (`TCR-T` and soluble `ImmTAC` bispecifics) targeting endogenous self-encoded proteins in trials that achieved objective anti-tumor responses (`ORR > 0%`)**. Requiring confirmed clinical tumor regression (or fulminant *in vivo* target-cell cytolysis) is essential: when a trial sees `0% ORR` (`IMA202` against *MAGEA1*, `0/16` responses), the absence of healthy-organ injury cannot prove the target tissue is antigen-negative, because receptor avidity, cell dose, or engraftment may simply have been insufficient to lyse antigen-bearing cells (`oncoref.tcr_trials.gold_standard`, `oncoref tcr-trials --table benchmark`).

Across **$tcr_gold_n** curated endogenous-protein clinical `TCR-T` / `ImmTAC` benchmark entries (**$tcr_potent_n** potency-proven regimens plus **$tcr_nonpotent_n** segregated `0% ORR` or unreadout controls; somatic neoantigens such as `KRAS G12D` and viral antigens such as `HPV16 E6/E7` are excluded because they lack a germline normal-proteome counterpart), we compared the released calls with the observed clinical outcomes ([download full benchmark CSV](antigen-whitepaper/clinical-tcr-gold-standard.csv)):

**Two benchmark entries meet the grade 4–5 specificity endpoint.** Two of nine patients died after neurologic injury with one MAGE-A3 receptor. Both of the first two recipients of a different MAGE-A3 receptor died following cardiac injury. These are two receptors against one intended protein. The authors subsequently identified titin cross-reactivity for the cardiac cases. [Neurologic report](https://pubmed.ncbi.nlm.nih.gov/23377668/) · [Cardiac report](https://pubmed.ncbi.nlm.nih.gov/23926201/).

**WT1.** OncoRef flags normal mesothelial-cell RNA and podocyte staining. In the 12-patient TTCR-C4 prophylaxis cohort investigators found no evidence of WT1-directed injury to normal tissues. One patient developed grade 3 acute graft-versus-host disease 97 days after infusion. Attribution to WT1 recognition was unsupported. The trial protocol also records pleuritis of undetermined cause. [Protocol, arm 1 safety review](https://cdn.clinicaltrials.gov/large-docs/01/NCT01640301/Prot_SAP_000.pdf). For this receptor and the observed grade 4–5 target-injury endpoint, the gene-level warning is an apparent false positive. [Chapuis et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6982533/).

**PMEL (gp100).** The 16-patient TCR-T trial documents target-related skin, eye and ear injury. Table 2 gives a maximum grade of 3 for hearing loss in one patient and grades 1–2 for the remaining recorded toxicities. Tebentafusp is a different receptor and study: phase III Study 202 reported grade 3 rash and no grade 4–5 rash. The PMEL gene-level flag agrees with observed melanocyte injury, but neither of these observations establishes grade 4–5 melanocyte injury. [Johnson et al., Table 2](https://pubmed.ncbi.nlm.nih.gov/19451549/) · [Tebentafusp trial](https://doi.org/10.1056/NEJMoa2103485) · [Regulatory review, skin toxicity](https://www.tga.gov.au/sites/default/files/2022-11/auspar-kimmtrak-221025.pdf).

**Grade 4–5 events in the receptor evidence ledger.** The event grade determines severity. The attribution column records whether investigators implicated recognition of a normal antigen. A fatal event with uncertain attribution remains visible here. This ledger contains selected events, so the rows cannot estimate incidence.

$tcr_grade45_events

- **Retention of CTA targets in clinically active, tolerated examples (`$tcr_safe_cta_kept_n/$tcr_safe_cta_n` retained as `CTA`):** ***NY-ESO-1*** (`58%` ORR in Robbins 2015, `30%–80%` across MRCLS and myeloma, `0.06×`), ***MAGEA4*** (`afami-cel`, `36.5%` [19/52] pooled SPEARHEAD-1 Phase 2 ORR; FDA synovial sarcoma review `43.2%` [19/44], `0.01×`), ***PRAME*** (`IMA203`, `52.5%` u/cORR [`28.9%` overall / `54.5%` Ph1b cORR] across `40` patients without nephrotoxicity or adrenal insufficiency, `0.75×`), ***CTAG2* (`LAGE-1a`)** (`lete-cel`, `30%` pooled / `40%` standard-LDR MRCLS and `80%` myeloma ORR without pulmonary or urothelial toxicity, `0.78×`), and ***MAGEA10*** (`ADP-A2M10`, `9.1%` ORR, `0.30×`). Notably, **two of the five retained CTA examples (*PRAME* and *CTAG2*) require OncoRef's multi-modal calibration**—matched negative-IHC RNA headroom (*PRAME* shifts from `3.0×` naive RNA to `0.75×` under negative IHC) and isoform-scoped vascular perfusion clearance (*CTAG2* `ENST00000369585`)—to avoid false exclusion.
- **Conservative gene-level precision frontier (`$tcr_conservative_n` tolerated non-CTA regimens flagged `Unsafe`):** ***WT1*** (`TTCR-C4`, `100%` post-HCT AML relapse-free survival without podocyte nephrotic syndrome; `9.9×` mesothelial RNA + podocyte IHC `High`), ***MAGEA3* (`HLA-DPB1*04:01` `6F9` CD4 TCR-T, `24%` ORR without CNS/cardiac toxicity; `13.3×` colon `scRNA`)**, and ***AFP*** (`ADP-A2AFP`, `9.5%` HCC ORR without autoimmune hepatitis; `98×` renal proximal tubule `scRNA`) were clinically tolerated for their specific `(peptide, HLA)` complexes—reflecting immunoproteasome-dependent differential processing (*WT1* `RMFPNAPYL`), MHC-II restriction, or sub-threshold parenchymal pMHC density. Gene-level screening intentionally remains `Unsafe` on these proteins because epitope-specific processing escape cannot be generalized across other peptides or surface-targeted modalities.
- **Segregated non-potent or unreadout controls (`$tcr_nonpotent_n` entries excluded from safety calibration):** ***MAGEA1*** (`IMA202`, `0/16 = 0% ORR`) and ***CT83* / KK-LC-1** (ongoing Phase 1 `NCT05035407` / `NCT05483491`) are retained as `CTA-M` solely on independent multi-assay somatic silence (`0.00×` and `0.33×`), never credited as clinically cleared.

<details markdown="1">
<summary>Full $tcr_gold_n-regimen clinical TCR-T &amp; ImmTAC gold-standard calibration table (download CSV)</summary>

Download the complete machine-readable benchmark: [`clinical-tcr-gold-standard.csv`](antigen-whitepaper/clinical-tcr-gold-standard.csv).

$tcr_gold_standard_table

</details>

## Appendix D. Tumor lineage, assay attribution and anatomical coverage

### Prostate adenocarcinoma (PRAD)

OncoRef’s prostate adenocarcinoma cohort contains 496 TCGA tumor specimens in the Treehouse poly(A) RNA collection. The downloadable table gives the peak TPM, sample ID and number of measured specimens for each gene. [OncoRef PRAD measurements](audits/cta-expanded-funnel-20261027/tumor-union/cohorts/PRAD.csv.gz) · [Cohort provenance](audits/cta-expanded-funnel-20261027/tumor-union/cohort-availability.csv) · [TCGA-PRAD project](https://portal.gdc.cancer.gov/projects/TCGA-PRAD).

1. **Tumors can keep genes from the organ where they started.** Examples include [*SEMG2*](antigen-explorer.html?gene=SEMG2) in prostate cancer, [*CSN2*](antigen-explorer.html?gene=CSN2) in breast cancer, and *PRDM14* and *KHDC3L* in testicular germ cell tumors. The catalog tracks which tumor types cross the `10×` bar.
   - Among the **$cta** human CTAs, **$cta_ectopic_any_n (`$cta_ectopic_any_pct%`)** turn on **ectopically** outside their normal reproductive or breast organ (**$cta_ectopic_n** pure `"ectopic"` such as *MAGEA4*, *CT83*, *DUX4*, *PLAC1*, `XAGE1A/B` + **$cta_both_mode_n** `"ectopic_and_lineage_retained"` such as *NY-ESO-1*, *PRAME*, *CTAG2*, *LALBA*, *CSN2*). Only **$cta_lineage_only_n** ($cta_lineage_only_genes) are pure `"lineage_retained"` (`$dog_cta_ectopic_any_n/$dog_cta` = `$dog_cta_ectopic_any_pct%` ectopic in dog; `$mouse_cta_ectopic_any_n/$mouse_cta` = `$mouse_cta_ectopic_any_pct%` ectopic in mouse).
   - What are the **$ca_only** human <span class="cat cat-ca">Cancer Antigen only</span> proteins (`CA \ RA`)? A paper-by-paper review of all `66` baseline `CA only` proteins ([full 66-protein review](audits/ca-only-functional-review-20261127/index.md)) first moved **`13` proteins** out of `CA only` (**`7` hidden vital/protected cell proteins moved to `Unsafe`**: *GALP*, *BHLHE23*, *IL36B*, *ZACN*, *HES3*, *OCSTAMP*, *PROKR1*; and **`6` sensory, thyroid C-cell, or close-paralog hits held in `Other:Review`**: *SRMS*, *OCM2*, *CIB3*, *OTOP1*, *GFRA4*, *MRGPRG*), retaining `53` clean `CA only` proteins. Integrating OncoRef's managed spermatogenic, preimplantation ZGA, and fetal organogenesis atlases (`oncoref.developmental`) then promoted **`13` of those `53` proteins to `CTA`** (`PRDM9`, `LIPJ`, `PKDREJ`, `DCAF8L1` via adult spermatogenesis `GSE106487`; `ZNF705D`, `PGAM4`, `PRR23C`, `RBMY1E`, `RBMY1B`, `PRR20A/B/C/D/E`, `FAM90A7` via preimplantation ZGA `GSE36552`/`GSE44183`; `AMELX` [with `pediatric_caution=True`] and `HOXB1` via fetal tooth/organogenesis `UMI-CPM`). Every one of the **$ca_only remaining `CA only` proteins** (`$ca_only_ectopic_n` ectopic, `$ca_only_lineage_n` lineage-retained) fits into five clear groups: *(a)* **15 sub-`10×` male germ-cell and Y/X-chromosome proteins** (*RPS4Y2*, *SLC35G3*, `BPY2/B/C`, *HUS1B*, *CLDN34*, *FUT5*); *(b)* **13 primate pericentromeric repeat arrays and retrogenes** (`USP17L1/4/7`, *TRIM51G*, *TRIM64C*, plus inner-ear `niche_caution` candidates *C1orf232* and *CCDC195*); *(c)* **4 later-fetal homeobox factors silent in adults** (*DBX1* in `74` patients [`niche_caution`], *HOXC12*, *HOXD12*, *EVX2*); *(d)* **4 classic `CT-X` family members below `10×` testis** (*CSAG3* in `401` patients, *CSAG2* in `65` patients, *SSX5*, *MAGEB17*); and *(e)* **4 `Disposable` hair-shaft keratins** (*KRTAP20-3*, *KRTAP21-2*, *KRTAP21-3*, *KRTAP6-2* `≤32 TPM`).
2. **Keeping real tumors separate from cultured cell lines catches infiltrating immune cells.** Real tumor biopsies and mouse grafts contain both cancer cells and infiltrating host immune cells (`TILs`, NK cells, macrophages), whereas pure cultured cell lines lack immune cells but drift epigenetically in the dish (`CLBL-1`, `4T1`, `P815`). Requiring real *in vivo* tumors (`≥10 × H₀`) for `CA`/`CTA` while tracking pure cell lines (`$dog_cell_lines_n` dog lines, `$mouse_cell_lines_n` mouse lines) separately immediately distinguishes true tumor CTAs (*Esx1*, *Tex19.1*, *Magea13*, *Pramel13* at `20–800 TPM` in both grafts and pure lines) from **infiltrating host killer-cell granzymes (*Gzmd*, *Gzme*, *Gzmf*, *Gzmg*)**, which spike to `443–2,138 TPM` inside mouse `MC38`/`CT26`/`B16F10` grafts yet measure only `0.05–2.26 TPM` in pure cultured cancer cells (`Unsafe` under our activated-NK gate).
3. **Uniform smell and taste receptor guard (`0 CA / 0 CTA` across humans, dogs, and mice).** Mammals have `400–1,500` smell, taste, and pheromone GPCRs (`OR*`, `TAAR*`, `TAS1R*`, `TAS2R*`, `VN1R*` in human; `COR*`/`OR*`/`TAAR*`/`TAS*` in dog; `Olfr*`/`Or*`/`Taar*`/`Tas*`/`Vmn*r*` in mouse). Each sensory neuron turns on just one receptor at `100–500 TPM` inside `~0.1%` of the tissue, so whole-tissue bulk RNA dilutes it `~1,000×` to `<0.5 TPM`, while tumor `gDNA` leakage often creates false hits. Applying the same guard across all three species holds **`29` human `CA only` GPCRs** (*OR8K5*, *TAS1R2*, *OR7C2*, *OR13C9*, *OR2D2*, *OR52E2* → **`$unscreened_n` total `Other:Unscreened tissue`**) and moves **`3` human `CTA` ORs** (*OR1N1* → `RA-F-only`, *OR4M2* → `RA-M-only`, *OR10J1* → `RA-M-only`) out of `CTA`, leaving **`0` unvalidated smell or taste GPCRs in `CA` or `CTA` in any species**.

#### LIPJ and HES3

[*LIPJ*](antigen-explorer.html?gene=LIPJ) previously sat in CA only because whole-testis bulk RNA peaked at 9.64× the healthy reference, just below the standard 10× reproductive threshold, while a qualifying tumor patient supplied cancer evidence; adding sorted spermatogenic-stage Smart-seq2 TPM (`GSE106487`, 86.3 TPM / 32.1× H₀ across 9/9 adult donors in round spermatids) directly resolved that bulk protamine dilution and promoted *LIPJ* (alongside *PRDM9*, *PKDREJ*, and *DCAF8L1*) to `CTA`. HES3 illustrates the opposite boundary: review of its adult pancreatic islet evidence moved it from the earlier CA-only set to `Unsafe`. [CA-only functional review](audits/ca-only-functional-review-20261127/index.md) · [Developmental & germline atlases](developmental-targets.md) · [Joint enrichment measurements](antigen-whitepaper/joint-enrichment.png).

***PLAC1* & *DUX4* → `CTA` (nuclear readthrough vs. repeat-family grouping).** Single-nucleus brain RNA flags *PLAC1* because RNA polymerase reads past the active neighbor *PABIR2* (`54.1 TPM`) across a `197.7 kb` intron, yet mature bulk brain mRNA is only `0.0051 TPM`, normal antibody staining is `0/4`, and mass-spec peptide screens detect *PLAC1* only in cancer. OncoRef therefore clears *PLAC1* (`152.6 TPM` Wilms tumor, `187.0 TPM` placenta) to `CTA` (`CTA-M`) with a `nuclear_only` note, while keeping real brain-expressed *MAGEA12* (`0.30 TPM` bulk brain, linked to fatal neurotoxicity) as `Unsafe` ([nuclear spillover audit](audits/nuclear-rna-spillover-20261123/index.md)). Summing *DUX4* together with its `20` primary-assembly `D4Z4` repeat copies confirms `0.00 TPM` donor P95 in healthy skeletal muscle and skin, clearing early-embryo *DUX4* to `CTA` (`CTA-P`, [repeat-family audit](audits/repeat-family-equivalence-20261123/index.md)).

***GFY* (*Goofy*), *SP7*, `KRTAP*` & smell/taste GPCRs (specialized tissue panels and `2.5%` gDNA QC).** *GFY* (`1,575.56 TPM` in rhabdoid tumor) and *SP7* (`590.49 TPM` in osteosarcoma) previously sat in `Other:Unscreened tissue` because GTEx and HPA skip olfactory lining and mineralized bone. Adding adult human olfactory (*GFY* in **94.1%** of mature smell neurons, `>300 TPM`) and jawbone (*SP7* at **193.0 TPM** vs. `4.0 TPM` Vital limit) panels—alongside hair-bearing skin checks across `1,405` GTEx biopsies, a **`≤ 2.5%` olfactory-receptor `gDNA` cutoff** (`92` contaminated tumor samples dropped), and the smell/taste GPCR guard—moves `5` unsafe genes (*GFY*, *SP7*, *PANX3*, *BPIFB3*, *GLYATL3*) to **`Unsafe`**, admits Disposable hair-shaft keratins (*KRTAP20-3*, *KRTAP21-2*, *KRTAP21-3*, *KRTAP6-2* → `CA only`; ***KRTAP20-4* → `CTA-M`**), holds smell/taste GPCRs (*OR8K5*, *TAS1R2*, *OR7C2*, *OR13C9*, *OR2D2* → `Other:Unscreened tissue`; reproductive-positive *OR10J1*, *OR1N1*, *OR4M2* → `Reproductive Antigen only`), and keeps still-unmeasured niches (*DSPP* tooth cells, *CALHM3* taste cells) in `Other:Unscreened tissue`.

## Appendix E. Mammary, ovarian and placental lineages

- **Male-Restricted (`RA-M`, `$ra_m_n` RAs · `CTA-M`, `$cta_m_n` CTAs · `RA-M-only`, `$ra_m_only_n` — passes the non-pregnant, non-lactating female host-organ screen):** Active in male reproductive organs (`testis`, `epididymis`, `prostate`, `seminal vesicle`) and quiet across all non-pregnant, non-lactating female reproductive and breast tissues (`XAGE1A/B`, `SPANXA1/2`, *MAGEA4*, *NY-ESO-1*, `VCY/1B`, *PRM1*, *SPATA19*, *CT83*, *ODF1*, *ADAM2*, *DKKL1*, *SYCP1*, *GAGE2A*, *PAGE1*, *KRTAP20-4*, plus prostate/male-gland genes such as *SEMG2*, `PRR23D1/2`, *SPAG11A*, *POTEH*, *EDDM3B*). Because **336 of 514** (`65.4%`) GTEx breast biopsies come from male donors and **~60% of female GTEx donors are postmenopausal (`ages 50–79`)**, OncoRef checks female safety specifically in **reproductive-age `XX` women (`ages 20–49`)**, adds adult human egg and granulosa RNA-seq (`GSE107746`, `128` libraries), and fills in GTEx-v11-missing `vagina`/`uterus` measurements (*TSSK2* → `RA-M-only`, leaving `0` human CTAs or RAs unresolved for missing female-tract data).
- **Pregnancy / Peripartum-Only (`RA-P`, `$ra_p_n` RAs · `CTA-P`, `$cta_p_n` CTAs · `RA-P-only`, `$ra_p_only_n` — absent in non-pregnant, non-lactating adults of both sexes):** Active only in `embryo`, `placenta`, or `lactating_breast` and quiet (`< 8` TPM/nTPM; `< 16` with negative antibody stain) across every adult male and non-pregnant, non-lactating female organ (*DUX4*, *ERVV-1*, *ERVV-2*, *LGALS16*, *BTN1A1*, *MBD3L2*, *SSU72L2*, *TRIM48*, *TRIM43B*, *CER1*, *LEUTX*). For the `$peri_dual_cta_n` CTAs (`$peri_dual_ra_n` RAs; out of `$peri_cta_n` total peripartum CTAs / `$peri_ra_n` RAs) that are active in placenta or nursing breast *and* also in adult testis (*PLAC1*, *XAGE3*, `MAGEA4/8/10`) or resting female breast (*LALBA*, *CSN2*), `HostContext` (`pregnant=True`, `lactating=True`) automatically protects those organs whenever a patient is pregnant or nursing.
- **Female-Restricted (`RA-F`, `$ra_f_n` RAs · `CTA-F`, `$cta_f_n` CTAs · `RA-F-only`, `$ra_f_only_n` — passes the adult male host-organ screen):** Active in non-pregnant female reproductive organs or resting female breast while quiet across all male reproductive organs and male breast tissue (*CSN2*, *LALBA*, *ZP4*, *DPPA3*, *CPSF4L*, *IZUMO1R*, *ACCSL*, *TBXT*, *KHDC3L*, *ZAR1L*, *VRTN*, *PRR23E*).
- **Shared Male & Female (`RA-MF`, `$ra_mf_n` RAs · `CTA-MF`, `$cta_mf_n` CTAs · `RA-MF-only`, `$ra_mf_only_n`):** Above the host-organ safety limit in adult reproductive or resting-breast organs of both sexes (*PRAME*, *SCGB1D4*, *CTAG2*, *MOS*, *ACTL8*, *NLRP4*, *OOSP2*, *DMRTC2*, *CIMIP2A*, *CBY2*, *SPO11*, *PIWIL3*, *FOXR1*).

#### Why so few `CTA-F` and `RA-F` antigens exist—even across BRCA_TNBC, OV, UCEC, UCS, and CESC

Across the entire human coding proteome (`$n` protein groups), **10,000** protein groups reach `≥10 nTPM` in at least one non-placental adult female reproductive or mammary organ (`ovary`, `endometrium`, `fallopian tube`, `cervix`, `vagina`, `breast`), yet **9,993 (99.93%) fail Stage 1 normal-tissue safety (`Unsafe`)** (`9,980` by bulk somatic RNA, `9,924` by HPA somatic `scRNA-seq` clusters, and `6,805` by HPA somatic immunohistochemistry), leaving just **27** protein groups in the entire genome with non-placental female consensus `≥10 nTPM` and somatic consensus `<4 nTPM`. Auditing **$female_audit_n** canonical female-program genes across five biological lineages reveals four distinct quantitative mechanisms driving this attrition:

$female_audit_summary_table

1. **Evolutionary exocrine and ciliated mucosal homology (`Stage 1 Unsafe` eliminates 63%–94% of canonical female-organ markers).** Unlike seminiferous tubules—which evolved a specialized blood–testis barrier and dedicated chromatin/sperm-tail machinery—adult female reproductive and mammary epithelia share developmental origin and secretory machinery with vital or protected somatic organs:
   - *Mammary gland as a modified cutaneous apocrine gland:* Luminal breast markers massively expressed in BRCA and BRCA_TNBC remain active in **salivary serous/mucus acini, eccrine/apocrine skin glands, bronchus, and cornea**—excluding *PIP* (`GCDFP-15`, `141,212 TPM` BRCA / `15,008 TPM` `TNBC` → `16,000 nTPM` salivary gland), *SCGB2A2* (mammaglobin-A, `112,378 TPM` BRCA / `56,831 TPM` `TNBC` → `690 nTPM` skin), *MUCL1* (`85,652 TPM` `TNBC` → `740 nTPM` skin + `630 nTPM` salivary), *CSN3* (κ-casein, `14,566 TPM` `TNBC` → `260 nTPM` salivary mucus + `66 nTPM` bulk), *ELF5* (`1,044 TPM` `TNBC` → `230 nTPM` salivary), *ROPN1*/*ROPN1B* (`129–329 TPM` `TNBC` → `32–33 nTPM` salivary serous + corneal melanocytes), *VTCN1*/`B7-H4` (`3,716 TPM` `TNBC` → `52 nTPM` bronchial club + `17 nTPM` kidney), and *ANKRD30A*/`NY-BR-1` (`273 TPM` BRCA / `80.8 TPM` `TNBC` → `4.9 nTPM` cortical excitatory neurons).
   - *Müllerian tract (`endometrium`, `fallopian tube`, `endocervix`) as intermediate mesoderm and ciliated mucosa:* Gynecologic lineage markers highly expressed in OV, UCEC, UCS, and CESC share intermediate-mesoderm identity with **renal tubules** (*PAX8*: `2,535 TPM` OV, `681 TPM` UCEC → `350 TPM` kidney), secretory transport with **choroid plexus, alveolar type 2 cells, bronchial club cells, and pancreatic ducts** (*FOLR1*: `4,869 TPM` OV, `1,598 TPM` UCEC → `2,900 nTPM` choroid plexus + `800 nTPM` renal proximal tubule; *SLC34A2*/`NaPi2b`: `2,966 TPM` OV, `927 TPM` UCEC → `2,200 nTPM` lung AT2; *WFDC2*/`HE4`: `41,779 TPM` UCEC, `20,031 TPM` OV → `18,000 nTPM` bronchus; *MUC16*/`CA-125` & *MSLN* → corneal epithelium + bronchus; *PAEP*/glycodelin & *CLDN6* → `19–65 nTPM` pancreatic ducts; *OVGP1*: `3,501 TPM` UCEC → `65 TPM` naive CD4 T cells + `20 TPM` cerebellum), while oviduct-enriched structural genes (*CFAP141*, *ANKRD66*, *DNAAF6*) are motile-cilia axonemal subunits shared with respiratory bronchial ciliated cells and ependyma.
   - *Placental hormones and syncytial retroelements:* Trophoblast hormones reactivated in CESC, UCS, UCEC, and basal BRCA are shared with or paralogous to **pituitary gonadotrophs/somatotrophs and endocrine pancreas** (*CGA*: `8,938 TPM` BRCA_Basal, `3,118 TPM` CESC → `4,300 nTPM` pituitary; `CGB3/5/8`: `318 TPM` CESC, `182 TPM` UCS → `28 nTPM` pancreas + `13 nTPM` pituitary; *GH2* → `100 nTPM` pituitary; *ERVW-1*/syncytin-1: `227 TPM` UCEC → `24 nTPM` brain white matter; *HLA-G*: `718 TPM` BRCA → `320 TPM` memory Tregs; *ALPP* → `72 nTPM` lung AT1).

2. **Adult testis pachytene transcriptional scanning captures shared germline, endometrial, and placental antigens into `CTA-MF` and `CTA-M`.** Human pachytene spermatocytes and round spermatids open chromatin genome-wide and transcribe `>80%` of protein-coding loci, whereas adult oocytes arrest in dictyate prophase I without analogous scanning:
   - *Endometrial/ovarian tumor antigens active in both tracts (`CTA-MF`):* The strongest safe antigens in UCEC, UCS, and OV—including *SCGB1D4* (`3,576 TPM` UCEC, `1,384 TPM` fallopian tube, `383 TPM` uterus → `51.2 TPM` `epididymis` + `20.2 nTPM` `testis`), *PRAME* (`505 TPM` UCEC, `470 TPM` UCS, `59.3 TPM` `ovary` → `310.9 TPM` `testis`), and *CTAG2* (`604 TPM` OV, `77.0 TPM` `vagina`, `35.7 TPM` `ovary` → `101.9 TPM` `testis`)—strongly exceed the calibrated ceiling in both sexes (`CTA-MF`).
   - *Oocyte/SCMC and meiotic factors co-expressed in spermatogenesis (`CTA-MF`):* Even when postmenopausal bulk `ovary` looks low, HPA ovarian oocyte `scRNA-seq` and adult `testis` confirm substantial dual-sex germline expression across *FOXR1* (`660 nTPM` oocytes, `23.9 TPM` testis), *OOSP2* (`540 nTPM` oocytes, `103.9 TPM` testis), *ACTL8* (`401 nTPM` oocytes, `38.5 TPM` testis), *NLRP4* (`32.5 TPM` UCEC, `56.6 nTPM` oocytes, `18.5 TPM` testis), *PIWIL3* (`30.9 nTPM` oocytes, `40.8 TPM` testis), *DMRTB1*, *ADAD1*, and *MPC1L* (`CTA-MF`), whereas oocyte/maternal factors with only low IHC-negative testis background (*DPPA3* at `5.6 TPM`, *VRTN* at `6.9 TPM`, *PRR23E* at `4.6 TPM` testis) cleanly classify as **`CTA-F`**, and *SYCP1*/*DKKL1*/*GAGE2A*/*PAGE1* (`<16` IHC-negative female background) classify as **`CTA-M`**.
   - *Placental `CT-X` antigens silent in non-pregnant women (`CTA-M` & `CTA-P`):* Trophoblast-expressed X-linked CTAs frequently derepressed in BRCA_TNBC, UCEC, UCS, OV, and CESC—such as *XAGE3* (`234 TPM` `TNBC`, `206 TPM` UCEC), *PLAC1* (`88.5 TPM` BRCA, `52.5 TPM` UCS, `47.8 TPM` OV), *CT83* (`193 TPM` CESC, `90.4 TPM` `TNBC`), and *MAGEA10* (`78.6 TPM` CESC, `53.6 TPM` `TNBC`)—are silent across non-pregnant adult female organs (`<2–3.3 TPM`) while expressed at `4.1–445 TPM` in adult `testis`, so these `CTA-M` examples pass the specified non-pregnant, non-lactating female host-organ screen.

3. **Postmenopausal bulk ovary dilution rescued by reproductive-age GTEx (`20–49`) and adult human oocyte profiling (`GSE107746`) — yet autosomal oocyte genes stay epigenetically silent in most epithelial female tumors (`RA-F-only` / `CTA-F`).** GTEx (`n = 192`, ~60% postmenopausal ages `50–79`) and HPA bulk `ovary` sample follicularly depleted ovarian cortex where oocytes represent `<0.01%` of tissue mass, diluting pure oocyte mRNAs `100–1,000×` (`BMP15 = 1.36 TPM`, `WEE2 = 1.44 TPM`, `PABPN1L = 1.54 TPM`, `ZAR1L = 1.24 TPM`, `KHDC3L = 3.85 TPM`). Stratifying GTEx female organs to reproductive-age `XX` women (`ages 20–49`) and integrating stage-replicated adult human folliculogenesis RNA-seq (`GSE107746`, `128` QC-passing libraries across primordial, primary, secondary, and antral oocytes and primordial-to-preovulatory granulosa cells) directly quantifies adult female germ-cell expression—promoting ***CPSF4L*** (`265.7 TPM` adult oocytes, male `≤3.69 TPM`) from `CA only → CTA-F` and ***MOS*** (`734.1 TPM` adult antral oocytes + `10.8 nTPM` spermatocytes/spermatids) from `CA only → CTA-MF`, reclassifying ***IZUMO1R* (`JUNO`, `33.6 TPM` adult oocytes)**, ***ACCSL* (`28.7 TPM`)**, and ***TBXT* (*T*, `8.4 TPM` primordial oocytes)** into **`CTA-F`** (`$cta_f_n` total `CTA-F`s), moving ***BMP15* (`369.5 TPM` adult oocytes)**, ***OR1N1* (`13.5 TPM`, held from `CA` by the chemosensory GPCR guard)**, and ***OR52D1* (`11.2 TPM`)** into **`RA-F-only`**, and unmasking adult oocyte transcription across dual-sex meiotic/germline CTAs (*DMRTC2*, *CIMIP2A*, *CBY2*, *EBLN1*, *LYPD4*, *DCAF4L2*, *MAGEC1*, *FTHL17*, *MAGEB16*, *CCDC42*, *ANKRD60*, *SPO11*, *TGM4* → `CTA-MF`). Even with adult oocyte expression fully resolved, autosomal maternal-effect genes require oocyte-specific transcription factors (*FIGLA*, *NOBOX*, *LHX8*) rather than passive DNA hypomethylation and stay `<4–11 TPM` across epithelial OV, UCEC, UCS, and CESC (*PABPN1L*, *WEE2*, *BMP15*, *TCL1B*, *OR52D1*, *OR1N1* → `RA-F-only`).

4. **Single-assay somatic gates on remaining canonical oocyte factors.** The remaining textbook oocyte/zona genes fail specific somatic screens: *ZP1* (`18 TPM` pituitary), *ZP2* (`100.5 TPM` `TNBC` → `59 TPM` cerebellum + IHC), *ZP3* (`143.8 TPM` UCEC → `150 nTPM` bronchial basal cells), *NLRP5*/`MATER` (`50.8 TPM` BRCA → `22 nTPM` parathyroid), *OOEP* (`49.7%` alveolar type 2 rare-cell UMI), *FIGLA* and *PADI6* (`14 TPM` in `DICE` M2 macrophages / NK cells vs. `8 TPM` immune ceiling, and `<10 TPM` in all female tumors), and *TUBB8* (`10.3 TPM` UCEC, `121.8 TPM` `DSRCT` → `Other:Review` due to β-tubulin paralog cross-mapping in cortical `snRNA-seq`).

All **$ra_f_n** human `RA-F` antigens (**$cta_f_n** `CTA-F` and **$ra_f_only_n** `RA-F-only`):

$ra_f_all_table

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
<summary>Representative gene-by-gene disposition table across mammary, oocyte, meiotic, Müllerian, and placental lineages (download all $female_audit_n genes as CSV)</summary>

Download the complete machine-readable audit: [`female-lineage-audit.csv`](antigen-whitepaper/female-lineage-audit.csv).

$female_audit_highlights_table

</details>

## Appendix F. Protein rankings and literature anchors

Each table below ranks the top ten protein groups in its category by peak QC-passing tumor TPM ([all $union candidates](antigen-whitepaper/tumor-ranks.csv)); `Unsafe` proteins (`$unsafe_n`) exit in Stage 1 before tumor comparison. Because `Tumor fold` divides by `max(N, D, $floor TPM)`, fold equals `Tumor TPM` whenever both `N` and `D` are below `$floor TPM` (*LALBA*, *SCGB1D4*, `VCY/1B`). In `Other`, high tumor peaks (*TBATA*, *DSPP*, *CAGE1*, *OR8K5*) reflect unresolved single-cell or unscreened sensory/anatomical sub-niche holds rather than low expression. Peak TPM measures single-library abundance, not the fraction of malignant cells expressing the protein.

$peaks

### Most-nominated individual proteins

Across **$studied** studied protein groups (**$published_noms** with a CTA nomination paper plus **$study_extra** clinical or familiar reference entries), below are the top ten by distinct curated CTA papers plus five familiar clinical anchors (*NY-ESO-1*, *PRAME*, *CT83*, *CTAG2*, *CAGE1*):

$publications

`N` and the reproductive peak may come from different assays or donors ([full context table](antigen-whitepaper/studied-proteins.csv)). `NR` ("not run") marks proteins excluded as `Unsafe` in Stage 1 before native-TPM comparison ($nr_proteins); tumor or testis libraries may still contain those transcripts.

### Studied proteins in Other or Unsafe

Of **$anchors** protein groups in the familiar or clinical reference panels, **$held** land in `Other` or `Unsafe`. Neither label predicts clinical toxicity for a specific therapeutic product; each records the strongest normal-tissue or rare-cell finding observed across the healthy adult panels:

$excluded

## Appendix G. Forensic audit of popular literature near-CTAs, counterfactual thresholds, and MHC-IP MS complementarity

Many widely cited "ovarian/TNBC" or pan-cancer CTA nominees from unscreened historical lists are classified as `Unsafe` by OncoRef's TCR-grade multi-modal safety screen. Below is the complete assay-by-assay adjudication across **13 iconic literature near-CTAs** ([download CSV](antigen-whitepaper/near-cta-literature-audit.csv)), combining adult normal bulk RNA, HPA single-cell tissue clusters, HPA immunohistochemistry, sorted immune panels, donor-replicated rare-cell UMI atlases, and cross-validation against `5.92M` endogenous human MHC-ligand mass-spectrometry observations (`hitlist`, led by Marcu et al. 2021 *HLA Ligand Atlas* `765k` healthy ex-vivo rows, Nelde 2022, Neidert 2018, and Comdühr 2026):

$near_cta_audit_table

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

Spontaneous canine cancers—appendicular osteosarcoma, multicentric B- and T-cell lymphoma, visceral hemangiosarcoma, mammary carcinoma, soft-tissue sarcoma, invasive urothelial carcinoma, oral squamous cell carcinoma, acanthomatous ameloblastoma, histiocytic sarcoma, glioma, meningioma, adrenocortical & thyroid carcinoma, and acute leukemia—develop in outbred, immunocompetent companion dogs sharing human environmental exposures. Canine target selection is evaluated genome-wide across **$dog_n** Ensembl 98 `CanFam3.1` (`GCA_000002285.2`, cross-referenced to NCBI `RefSeq 106` `UU_Cfam_GSD_1.0`) protein groups (**$dog_loci** coding loci, with all species-native normal, immune, single-cell, proteomic, developmental, and tumor screens active): **$dog_cta** <span class="cat cat-cta">CTA</span> (`$dog_cta_ectopic_any_n/$dog_cta = $dog_cta_ectopic_any_pct%` with ectopic activation; `$dog_cta_in_cell_lines_n` also ≥10× in pure canine cell lines), **$dog_ca_only** <span class="cat cat-ca">CA only</span>, **$dog_ra_only** <span class="cat cat-ra">RA only</span> (**$dog_union** total candidates), **$dog_other_n** <span class="cat cat-other">Other</span>, and **$dog_unsafe_n** <span class="cat cat-unsafe">Unsafe</span>. Across the **$dog_ra** canine Reproductive Antigens (**$dog_cta** CTAs), comparative canine `HostContext` partitioning yields **$dog_mra_n** `RA-M` (**$dog_cta_m_n** `CTA-M`), **$dog_era_n** `RA-P` (**$dog_cta_p_n** `CTA-P`), **$dog_fra_n** `RA-F` (**$dog_cta_f_n** `CTA-F`), and **$dog_sra_n** `RA-MF` (**$dog_cta_mf_n** `CTA-MF`).

### Canine dataset and threshold parameterization

$dog_datasets_table

Key canine methodological rules enforced in code (`oncoref.canine`, `oncoref.species_target_selection`, `scripts/build_dog_target_catalog.py`):

- **Single-scale linear `TPM` somatic & macrophage panels + Cufflinks paralog guard:** `Bgee 15.2` (`25` healthy canine RNA-seq experiments deduplicated by SRA Run ID, routing BarkBase gestational `d33–d44` libraries in `SRP114662` to `embryo` and excluding neonatal/puppy stages), the **300-sample** sex-stratified Preclinical Species Gene Expression Database (`GSE219045`, normalized within-sample from `FPKM` to exact `TPM`), **64** normal female mammary biopsies (`GSE119810`, split by coordinated 4-gene milk-operon induction into `lactating_mammary` vs. `resting_mammary`, keeping unmeasured male canine `resting_mammary` fail-closed), primary companion-dog adrenal, blood, bone marrow, gingiva, brain, liver, lung, and spleen controls (`GSE294265`, `GSE294391`, `GSE272909`, `GSE252794`, `GSE288068`), and `GSE283373` primary BAL alveolar macrophages cover all **24** required (`36` evaluated) somatic contexts plus `13` RNA-measured reproductive/embryonic compartments (`+1` `proteome_only` `fallopian tube`) under uniform `≤ 2.5%` ectopic olfactory-receptor (`COR*`/`OR*`) gDNA QC.
- **Expanded healthy adult canine whole-cell 10x scRNA-seq (`8` independent atlases across `5` organs) & stimulated immune RNA-seq:** Donor-resolved 10x Chromium UMI matrices across **8 healthy adult canine whole-cell studies** (`E-MTAB-14296` lung, `GSE254005` healthy duodenum, `GSE291209` bone marrow + `CD34+` HSPCs, `GSE271945` neuroretina, `GSE225599`/`GSE301630`/`GSE313451` PBMCs, and `GSE218355` Beagle TCRαβ+ T cells) yield `8,916` established rare-cell protein groups, catching bone-marrow HSPC `GCSAML` (`Other:Review`) and lung ciliated/macrophage `LEKR1` (`Unsafe`), paired with stimulated healthy canine PBMC/T-cell RNA-seq (`GSE226767`, `GSE247355`) that holistically gates activated T-cell checkpoints and cytokines without hardcoded exclusion lists.
- **Pooled 38-tissue proteomics with within-plex TMT bleed subtraction (`pfizer-dog-protein`):** MassIVE `MSV000099744` (`9,929` canine protein groups converted from `rIBAQ` to within-channel molar `ppm`, subtracting `10%` same-plex reproductive reporter-ion bleed) supplies affirmative <span class="cat cat-unsafe">Unsafe</span> (`Vital > 25 ppm`, `Protected > 50 ppm`) and review-hold gates with **zero** negative-IHC RNA ceiling multipliers.

![Tumor specimens in each dog cohort](antigen-whitepaper/dog-tumor-cohorts.png)

*Appendix figure H1.* Spontaneous canine tumor cohorts (`$dog_tumor_samples_n` specimens across `$dog_cohorts_n` cohorts).

### Spontaneous canine patient tumor cohorts ($dog_cohorts_n *in vivo* cohorts, $dog_tumor_samples_n samples)

$dog_cohorts_table

### Pure *in vitro* canine cancer cell-line purity & model-selection panel ($dog_cell_lines_n lines)

$dog_cell_lines_table

### Top canine CTAs by peak *in vivo* tumor expression

$dog_top_cta_table

### Packaged canine nomination ledger (14 literature RT-PCR candidates)

$dog_nominations_table

Evaluating all **14** published canine RT-PCR nominations (`hindriks2025`, `nemec2019`) against genome-wide canine somatic RNA, 8 healthy canine whole-cell 10x scRNA-seq atlases, and 38-tissue proteomics confirms **`PRAME` (`$dog_prame_call`, `$dog_prame_sex`)** and **`SSX6` (`CTA-M`)** as genuine canine CTAs across spontaneous patient cohorts, while somatic-expressed nominees (`AKR1E2`, `IGF2BP3`, `NT5C1B`, `PAGE3-like`, `SPECC1`, `TPX2`) are excluded as `Unsafe`.

## Appendix I. Murine (`10090`) parameterization, *in vivo* cohorts, cell lines, and `P1A` audit

Murine target selection is evaluated genome-wide across **$mouse_n** Ensembl 115 `GRCm39` protein groups (**$mouse_loci** primary-assembly coding loci, with all species-native normal, immune, single-cell, protein, developmental, and tumor screens active under harmonized `≤ 2.5%` ectopic `Olfr` gDNA library QC and monogenic chemosensory GPCR holds): **$mouse_cta** <span class="cat cat-cta">CTA</span> (`$mouse_cta_ectopic_any_n/$mouse_cta = $mouse_cta_ectopic_any_pct%` with ectopic activation; `$mouse_cta_in_cell_lines_n` also ≥10× in pure murine cancer cell lines), **$mouse_ca_only** <span class="cat cat-ca">CA only</span>, **$mouse_ra_only** <span class="cat cat-ra">RA only</span> (**$mouse_union** total candidates), **$mouse_other_n** <span class="cat cat-other">Other</span>, and **$mouse_unsafe_n** <span class="cat cat-unsafe">Unsafe</span>. Across the **$mouse_ra** murine Reproductive Antigens (**$mouse_cta** CTAs), 16-compartment `HostContext` partitioning yields **$mouse_mra_n** `RA-M` (**$mouse_cta_m_n** `CTA-M`), **$mouse_era_n** `RA-P` (**$mouse_cta_p_n** `CTA-P`), **$mouse_fra_n** `RA-F` (**$mouse_cta_f_n** `CTA-F`), and **$mouse_sra_n** `RA-MF` (**$mouse_cta_mf_n** `CTA-MF`).

### Murine dataset and threshold parameterization

$mouse_datasets_table

Key murine methodological rules enforced in code (`oncoref.mouse`, `oncoref.species_target_selection`, `scripts/build_mouse_target_catalog.py`):

- **Normal-atlas forensics & dual-point `Olfr` gDNA QC (`8 → 251 → $mouse_cta` CTAs):** Quarantining the organ-swapped GEO mouse table `GSE219045_Mouse_FPKM_table_Mar22.xlsx` (`Mouse_Female_Esophagus` is mislabeled `Testis`, previously excluding `598` germline genes), enforcing dual-point `Olfr` gDNA QC (`≤ 2.5%` at `≥ 5 TPM` and `≤ 5.0%` at `≥ 2 TPM`), adding `GSE66582` preimplantation embryos and `GSE347412` WT vagina, and promoting `32` *in vivo* syngeneic/GEMM/carcinogen cohorts (`$mouse_tumor_samples_n` tumors) via `oncoref.species_synonyms` first lifted mouse CTAs from `8 → 251`.
- **5.09-million-cell adult mouse single-cell rare-cell UMI screening:** Streaming strict integer raw UMI counts across **5,092,417 verified adult somatic mouse cells** (`Tabula Muris` + `3.43M` CZ CELLxGENE Census + `1.41M` Allen Brain Cell Atlas `WMB-10Xv3` + `253.6k` cells across `14` healthy adult WT GEO whole-cell organ atlases covering `26` Vital/Protected organs, with `allen_mouse_brain_consortium` and `tabula_muris_consortium` donor deduplication) removed **72** somatic-niche false positives (`251 → $mouse_cta`), catching cerebellar Purkinje-cell `Sycp1` (`68.6%–95.2%` across all `6` mice — absent in human `SYCP1`), gut-crypt `Hmga2`, DRG sensory-neuron `Dll3`/`Drgx`/`Tlx3`/`Prdm12`, and corneal/esophageal `Muc21`/`Tmprss11e`/`Sprr2h` while preserving canonical meiotic CTA `Ccna1`.

![Tumor specimens in each mouse cohort](antigen-whitepaper/mouse-tumor-cohorts.png)

*Appendix figure I1.* Murine *in vivo* tumor cohorts (`$mouse_tumor_samples_n` tumors across `$mouse_cohorts_n` syngeneic, GEMM, and carcinogen cohorts).

![Mouse expression in tumors compared with pure cancer cell lines](antigen-whitepaper/mouse-tumors-and-cell-lines.png)

*Appendix figure I2.* Comparing *in vivo* mouse tumors against `$mouse_cell_lines_n` pure cultured mouse cancer cell lines separates true CTAs from infiltrating host activated CD8+ CTL granzymes (`Gzmd–g`, holistically gated by `GSE261667` WT IL-2/IL-15 CTLs).

### Murine *in vivo* syngeneic, GEMM, and carcinogen tumor cohorts ($mouse_cohorts_n cohorts, $mouse_tumor_samples_n samples)

$mouse_cohorts_table

### Pure *in vitro* murine cancer cell-line purity & model-selection panel ($mouse_cell_lines_n lines)

$mouse_cell_lines_table

### Top murine CTAs by peak *in vivo* tumor expression

$mouse_top_cta_table

### Historical murine nomination check (`P1A` / `Trap1a`)

$mouse_nominations_table

`P1A` (`Trap1a`, `ENSMUSG00000051257`, 224 aa) clears quantitative adult somatic safety across bulk and 5.09M-cell scRNA atlases, reaches strong reproductive (`1,023×` placenta, embryo, testis) and pure `P815` cell-line (`811 TPM`) expression, yet peaks at only `6.26×` across all 32 *in vivo* murine tumor cohorts—classifying `Trap1a` holistically as `$mouse_p1a_call` rather than admitting it to *in vivo* `CTA` (while preserving Sarma et al. 1999 as literature provenance).

## Appendix J. Human malignant cancer cell-line purity panel and cross-species CTA orthology

### Segregated human malignant cancer cell-line panel ($human_cell_lines_n verified lines)

To establish full three-species purity parity alongside canine (`$dog_cell_lines_n` lines) and murine (`$mouse_cell_lines_n` lines) panels without allowing culture drift to grant `CA`/`CTA` admission, OncoRef packages **$human_cell_lines_n** verified malignant human cancer cell lines (`human.cell_lines()`, `oncoref/data/species/human/cell-lines.csv`) built by intersecting SHA-256-pinned **HPA v23 `rna_celline.tsv.zip`** (native linear `TPM`) against **DepMap 24Q4 Public `Model.csv`**. All non-cancerous, fibroblast, and normal immortalized lines (`BJ`, `HaCaT`, `HEK293`, `HUVEC/TERT2`, `MCF-10A`, `RPTEC/TERT1`, `hTERT-RPE1`) are strictly excluded, every retained line passes OncoRef's uniform `≤ 2.5%` ectopic OR-share gDNA QC, and multi-copy protein groups are summed canonically inside each cell line.

- **6.2× malignant-cell purity separation:** **`$human_cta_rep_in_cl_n/$human_cta_rep_n` (`$human_cta_rep_in_cl_pct%`)** of replicated human CTAs qualify at `≥ 10× H₀` in pure malignant human cell lines versus **`$human_cta_single_in_cl_n/$human_cta_single_n` (`$human_cta_single_in_cl_pct%`)** of single-sample CTAs (`$human_cta_in_cell_lines_n/$cta` total CTAs).

$human_cell_lines_lineage_table

### Cross-species CTA orthology across human, dog, and mouse

With independent genome-wide catalogs evaluated natively across **human (`$cta` CTAs)**, **dog (`$dog_cta` CTAs)**, and **mouse (`$mouse_cta` CTAs)**, OncoRef quantifies directly how often a `CTA` in one mammal maps to a `CTA` in another ([download full `$ortholog_total_keys_n`-family ortholog concordance CSV](antigen-whitepaper/cross-species-orthologs.csv)):

$ortholog_summary_table

1. **Rapid mammalian lineage amplification of CT-X and ZGA arrays:** Nearly half of human CTAs (`NY-ESO-1`, `SPANX*`, `VCX/Y`, `GAGE*`, `XAGE1A/B`, `CT45A*`, `CT47A*`, `DUX4`, `PRAMEF*`) amplified after primate divergence (`human_cta_with_dog_orth_n = $human_cta_with_dog_orth_n / $cta`, `human_cta_with_mouse_orth_n = $human_cta_with_mouse_orth_n / $cta`), while rodents expanded `Pramel*`, `Mageb*`, and `Sbp`/`Pbsn`.
2. **Conserved boreoeutherian germline/lactation core (`$conserved_cta_or_ra_n` families):** Single-copy autosomal and ancient X-linked germline, placental, and milk genes yield **$conserved_cta_pairs_n** conserved multi-species CTAs ($conserved_cta_examples).
3. **Divergent somatic regulation:** Even among clean 1:1 orthologs, normal-tissue safety diverges in both directions (`HORMAD1`, `DDX43`, `CLDN6`, `IGF2BP1` fail human ultra-deep scRNA/IHC gates while `Sycp1` passes human yet fails adult mouse cerebellar Purkinje cells)—confirming that safety must always be evaluated natively in each species.

<details markdown="1">
<summary>Conserved multi-species CTA and RA-ortholog concordance table ($conserved_cta_or_ra_n families; download full CSV)</summary>

Download all `$ortholog_total_keys_n` ortholog families: [`cross-species-orthologs.csv`](antigen-whitepaper/cross-species-orthologs.csv).

$conserved_ortholog_ctas_table

</details>

### Programmatic Python and CLI reference

```python
from oncoref import antigens, canine, human, mouse

antigens.summary()  # human ($cta CTAs, $human_cell_lines_n lines), dog ($dog_cta, $dog_cell_lines_n), mouse ($mouse_cta, $mouse_cell_lines_n)
female_safe_ctas = antigens.table("CTA", sex="female", ectopic_only=True)
pregnancy_only = antigens.table("CTA-P")
dog_ctas = antigens.table("CTA", species="dog", ectopic_only=True, replicated_only=True)
mouse_ctas = antigens.table("CTA", species="mouse")
human.cell_lines()  # $human_cell_lines_n verified malignant human cancer cell lines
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
