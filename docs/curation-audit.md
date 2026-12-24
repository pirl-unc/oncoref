# TMB, ICI and aPD1 curation audit

Updated 23 December 2026 for OncoRef 1.67.37. The initial review used baseline `52f423e` on 16 September 2026.

The former `UCEC_POLE` 100% response anchor was a selected exceptional-responder
case, not a population response rate. It has been withdrawn. The broader audit
found unrelated citations, means entered as medians, mismatched source populations,
combined treatment arms, control arms labeled as ICI, and incorrect response
denominators. This change corrects confirmed failures and makes unresolved source
verification explicit; it does **not** certify every remaining number.

Issues were filed before their corresponding fixes:
[#523](https://github.com/pirl-unc/oncoref/issues/523) (POLE),
[#524](https://github.com/pirl-unc/oncoref/issues/524) (complete audit tracker),
[#525](https://github.com/pirl-unc/oncoref/issues/525) (regimens/populations/pooling),
[#526](https://github.com/pirl-unc/oncoref/issues/526) (TMB statistics/provenance),
[#527](https://github.com/pirl-unc/oncoref/issues/527) (incorrect citations), and
[#528](https://github.com/pirl-unc/oncoref/issues/528) (anchors/denominators), and
[#530](https://github.com/pirl-unc/oncoref/issues/530) (PR review and source recovery),
[#532](https://github.com/pirl-unc/oncoref/issues/532) (means and all withdrawn claims),
[#533](https://github.com/pirl-unc/oncoref/issues/533) (STK11 subgroup denominators), and
[#534](https://github.com/pirl-unc/oncoref/issues/534) (neuroblastoma source recovery), and
[#535](https://github.com/pirl-unc/oncoref/issues/535) (retained statistics/cohort review).

## Scope and reproducible evidence

Every row in the four numerical reference tables is inventoried, including blanks
and contextual estimates: 131 TMB, 111 ICI anchors, 85 aPD1 anchors, and 787 endpoint
estimates (1,114 total). All estimate IDs are preserved. The
[row ledger](audits/tmb-ici-apd1.csv) records each value, citation, locator status and
unresolved checks. Run:

```bash
python scripts/audit_tmb_ici_apd1.py --output docs/audits/tmb-ici-apd1.csv
```

The audit checks numeric validity, response/count arithmetic, confidence-interval
ordering, drug/regimen consistency, compact-anchor agreement, missing denominators,
and provenance. Its output is tested for reproducibility. These checks cannot prove
that a source supports the biological population assigned to a row.

The [citation inventory](audits/source-citations.csv) includes 193 distinct original
and current references. PMID/DOI metadata identifies the actual article behind a
citation; resolving an identifier is **not** numerical source validation. The
[TMB review table](https://github.com/pirl-unc/oncoref/blob/main/oncoref/data/cancer-tmb-source-audit.csv) records a disposition
for all 131 rows, including rejected legacy values, assay, locator, and review notes.

### Round 14. Which patients contributed to each result?

The review updated 43 endpoint records from seven trials, two site-specific
tumor mutation burden (TMB) cohorts and the two colorectal model notes.
All 787 endpoint identifiers remain available. The 20 unresolved endpoints
listed below still need the original tables at the specified cutoffs.

* [SARC028, Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC7939029/)
  separates Ewing sarcoma (0/13), osteosarcoma (1/22) and chondrosarcoma
  (1/5). Each subtype's pool now uses its own arm. The four comparisons
  under different histologies remain available as context.
  [KEYNOTE-024, Table 2 and Figures 1–2](https://www.nejm.org/doi/full/10.1056/NEJMoa1606774)
  includes multiple non-small-cell lung cancer histologies. All six
  projections under LUAD and LUSC now retain that scope and stay out of
  subtype pools ([#961](https://github.com/pirl-unc/oncoref/issues/961)).
* [KEYNOTE-016, Table 1 and Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4481136/)
  reports one mismatch-repair-proficient colorectal cohort. Its 0/18 immune
  responses (95% CI 0–20%) remain visible under both site codes as context.
  Both ICI and anti-PD-1 lookups return a documented gap for `COAD_MSS`
  and `READ_MSS`. The [survival curves](https://cinj.org/sites/cinj/files/documents/PD-1%20Blockade%20in%20Tumors%20with%20Mismatch-Repair%20Deficiency.pdf#page=7)
  start with 21 proficient and 11 deficient cases. The immune response
  denominators are 18 and 10, and the 20-week progression-free survival
  denominators are 18 and 9 ([#962](https://github.com/pirl-unc/oncoref/issues/962)).
* [CheckMate 032, Findings](https://doi.org/10.1016/S1470-2045(16)30098-5)
  describes three responding dose groups at the 6 November 2015 cutoff.
  Seven records repeat three objective response results (10/98, 14/61 and
  10/54). One extraction per arm remains eligible. The combination doses
  stay separate ([#963](https://github.com/pirl-unc/oncoref/issues/963)).
* [KEYNOTE-164](https://pmc.ncbi.nlm.nih.gov/articles/PMC7031958/)
  reports 33% response in both cohorts, with 61 and 63 participants.
  Both IDs remain in the source list even when the rounded percentages and
  labels match. When a pool is blocked, the reference list includes every
  retained source ([#968](https://github.com/pirl-unc/oncoref/issues/968)).
* [JAVELIN Merkel 200](https://clinicaltrials.gov/study/NCT02155647)
  spans a [previously treated cohort](https://pubmed.ncbi.nlm.nih.gov/27592805/)
  and a [first-line cohort](https://pubmed.ncbi.nlm.nih.gov/29566106/).
  Both now use the same trial ID so the 28/88 and 18/29 results stay separate.
  The first-line interim analysis included 39 enrollees, 29 assessed for
  response and 18 responders assessed for duration.
  [KEYNOTE-017](https://pmc.ncbi.nlm.nih.gov/articles/PMC6424137/) separates
  the virus-positive and virus-negative subgroups from the overall population
  ([#969](https://github.com/pirl-unc/oncoref/issues/969)).
* [Van Riet et al., Figures 1b and 2 and results preceding Figure 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC8322054/)
  identify 20 pancreatic and 39 midgut cases among 69 advanced neuroendocrine
  tumors. The genome-wide medians remain 1.35 and 1.05 mutations per megabase,
  respectively. All 116 numeric TMB rows now carry sample sizes
  ([#964](https://github.com/pirl-unc/oncoref/issues/964)).

The [ledger](audits/tmb-ici-apd1.csv) now records the underlying endpoint ID,
unit, cohort size, endpoint denominator, responder count and value basis.
For 41 nonnumeric endpoints with verified locators, `value_status` preserves
the clinical outcome independently of source review. One more nonnumeric
endpoint awaits verification. The audit flags possible repeat extractions
for review when the citation, regimen, metric, timepoint, counts and value
agree across eligible records. Only a source check can establish overlap
([#965](https://github.com/pirl-unc/oncoref/issues/965)).

Three historical models remain excluded. The assumed colon weight of 13%
gives 5.694% from 43.8% and 0%, so the stored 5% cannot be reproduced by
rounding to the nearest percent. The rectal weight of 4.5% gives 1.971%.
Both models use the same colorectal 0/18. The uterine model combines 48%
and 7% with a 20% weight on the first component, giving 15.2%. All three
weights remain unsourced. These calculations describe the legacy models
and do not establish response rates in those populations.

### Round 13. Which results can support a clinical lookup?

Of 131 TMB rows, 116 contain estimates and 15 are reviewed gaps. Direct source
checks cover 54 published medians, two published means, 52 medians recomputed
from samples and four summaries with an unspecified statistic. Three estimates
use population proxies (`CTCL`, `LUAD_EGFR` and `NPC`). The `HCL` estimate uses a
reviewed approximation of the capture size.

Of 787 response endpoints, **761 have verified locators**. Twenty still need
review against the original reports. Three prevalence blends and three
rejected `LUAD_STK11` estimates account for the other six rows and all six
missing denominator flags. The audit retains the distinctions between these
groups even when a single record has several flags.

| Primary report | Pending | Evidence still needed |
| --- | ---: | --- |
| [AcSé sarcomas](https://doi.org/10.1016/S1470-2045(23)00282-6) | 12 | Histology-specific best response, disease control and survival, plus overall survival. The abstract reports the week-12 endpoint across histologies. |
| [KEYNOTE-028 nasopharyngeal carcinoma](https://doi.org/10.1200/JCO.2017.73.3675) | 6 | Progression-free and overall survival landmarks and medians, plus response duration at the published cutoff. |
| [KEYNOTE-158 mesothelioma](https://doi.org/10.1016/S2213-2600(20)30515-4) | 2 | Six- and twelve-month progression-free survival. The median in the abstract cannot verify these rates. |

Filter the [record mapping](audits/issue-524-references/flagged-records.csv)
for `endpoint_locator_pending` to see all 20 rows, including the chordoma
median overall survival recorded as **not reached**. That row has a lower
confidence bound of 14.9 months to check even though its median is blank.
Each pending record links to the article through its DOI. The `source_section`
status identifies where to look.

#### Why the other reports cannot confirm these values

* The [2021 AcSé abstract](https://doi.org/10.1200/JCO.2021.39.15_suppl.11520)
  reports three best responses among 34 patients with chordoma. The later
  candidate is four of 34. The [2023 abstract](https://pubmed.ncbi.nlm.nih.gov/37429302/)
  reports six responses at week 12 among 97 patients across histologies.
  It groups SMARCA4-deficient sarcomas with malignant rhabdoid tumours.
  Neither figure establishes a thoracic sarcoma response rate.
* The [posted KEYNOTE-028 results](https://clinicaltrials.gov/study/NCT02054806?tab=results)
  describe later follow-up. Median progression-free survival was 6.4 months
  and median response duration was 15.0 months. The range of response duration
  (4.8–34.0 months) describes seven responders. It cannot be used as a confidence
  interval or to verify the [2017 report](https://pubmed.ncbi.nlm.nih.gov/28837405/).
* The [KEYNOTE-158 abstract](https://pubmed.ncbi.nlm.nih.gov/33836153/) gives
  median progression-free survival. A median alone cannot establish the
  proportions progression-free at six and twelve months.

#### Effect on clinical estimates

Both compact tables now return a documented gap for `SARC_CHOR`, `SARC_DSRCT`,
`SARC_EPITH` and `SARC_SMARCA4` ([#947](https://github.com/pirl-unc/oncoref/issues/947)).
The provisional rates remain in the endpoint table for review.
The four outcomes in the combined SMARCA4 and rhabdoid group remain context
for thoracic sarcoma. The study-wide AcSé response rate and median progression-free
and overall survival are context only for chordoma ([#948](https://github.com/pirl-unc/oncoref/issues/948)).
The [corrected chordoma median progression-free survival](https://pubmed.ncbi.nlm.nih.gov/37797643/)
of 6.1 months remains available. The primary checkpoint analysis (Figure S1 in the 20 December revision) already excluded
pending responses. Historical sensitivity inputs still reconcile to the original
endpoint records.

The [issue #524 reference inventory](audits/issue-524-references/bibliography.html)
contains 67 flagged records across 21 cited response references and three
uncited blends. Of the 67 records, 46 have small denominators, 25 have
unverified numeric locators, 20 need endpoint review and six lack denominators.
These counts overlap. Small samples alone do not imply a source error.
Fourteen references have PubMed Central identifiers and document links.
Download the
[reference list](audits/issue-524-references/references.csv),
[record mapping](audits/issue-524-references/flagged-records.csv), and
[source-chain notes](audits/issue-524-references/source-traces.csv).
Citation identity does not validate the values or populations. The three records
without direct citations are modeled blends; their component papers are mapped,
but their prevalence weights still lack explicit citations. The skull-base
chordoma median (`SARC_CHOR`, 0.53 mut/Mb, n=80) is now cited directly to
[Bai 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7859411/) with skull-base scope
explicit, and `NPC` uses an explicit broader-cohort proxy (2.7 mut/Mb, n=105) from
Chalmers Table S1 rather than an unsupported review figure.

The bibliographic metadata and manually traced source chains are frozen inputs.
Rebuild the exports offline, or verify that they match the current audit tables:

```bash
python scripts/build_issue_524_reference_inventory.py
python scripts/build_issue_524_reference_inventory.py --check
```

The [lookup audit](audits/issue-524-references/lookup-audit.json) records the
acquisition time and input hashes. This export does not change numeric reference
tables, their source-review dispositions, or the open status of #524.

## POLE: strong biology does not establish a response-rate ranking

[Mehnert 2016](https://www.jci.org/articles/view/84940) describes one patient's
partial response. The retained estimate now records a patient response count as
context, with no population ORR or binomial CI. Both ICI and aPD1 lookups for
`UCEC_POLE` return an explicit gap. Its unsourced TMB value of 100 mut/Mb is replaced
by a separately supported genomic median of **150.8 mut/Mb in 61 patients** from
[Nero 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11771542/), Results and Figure 1B.
That study uses a tumor-only TSO500 panel and the 11 pathogenic hotspot definition,
including 16 multiple-classifier cases. It is not an ICI response trial.

The supplied critique correctly rejects the 100% population claim, but several of
its supporting statements also need qualification:

* Prospective POLE-selected evidence exists. [Rousseau 2022, AcSé nivolumab](https://pmc.ncbi.nlm.nih.gov/articles/PMC9167784/)
  studied MMR-proficient advanced solid tumors, reporting responses in 5/11
  assessable patients with proofreading-deficient POLE variants. This is a
  pan-cancer result; it does not establish UCEC_POLE as the most responsive
  indication, and progression occurred in endometrial cancer despite pathogenic
  variants.
* [GARNET](https://pmc.ncbi.nlm.nih.gov/articles/PMC10643997/), Table 2, reports 2/5
  responses in its exploratory POLE-mutant category. Both responders were dMMR.
  That small, overlapping biomarker category is not a clean pathogenic-EDM UCEC
  population estimate.
* The final [avelumab endometrial trial](https://pmc.ncbi.nlm.nih.gov/articles/PMC9798913/)
  enrolled **no POLE-mutated tumors**. Its dMMR result cannot be treated as a
  measured POLE result. The [toripalimab basket trial](https://pmc.ncbi.nlm.nih.gov/articles/PMC11366758/)
  had only three assessable EDM cases; its two EDM responders had colon cancer.
* The original [2022 rectal dostarlimab report](https://doi.org/10.1056/NEJMoa2201445)
  reported 12 patients, not 42. The later [2025 expansion](https://doi.org/10.1056/NEJMoa2404512)
  reported 49/49 rectal and 35/54 nonrectal clinical complete responses. Neoadjuvant
  clinical CR and advanced-disease RECIST ORR are different endpoints and settings.
  These results cannot establish a universal numerical response ceiling.
* The [POLE pathogenicity study](https://pubmed.ncbi.nlm.nih.gov/31829442/)
  supports variant-level interpretation. The quoted hotspot list is not a complete
  or accurate whitelist: the recognized endometrial set includes L424I, M444K and
  D368Y. Exonuclease-domain location alone does not establish pathogenicity, and a
  non-EDM variant is not automatically proven biologically inert. Multiple-classifier
  assignment and treatment-response evidence are separate questions.

The cHL response anchor remains 71.2% (173/243), now citing the corresponding
[CheckMate 205 five-year report](https://pubmed.ncbi.nlm.nih.gov/37530622/), rather
than the older 69% report. We do not adopt the accompanying assertion that cHL is
uniformly low-TMB: the cited [Hodgkin genomic cohort](https://pmc.ncbi.nlm.nih.gov/articles/PMC6369943/)
uses clinical panels and does not support the former approximate WES median of 2.
No substitution-spectrum or netMHCpan binding claim was used to assign clinical
response rates.

## Confirmed numerical and source corrections

| Area | Previous claim | Corrected treatment |
| --- | --- | --- |
| POLE ICI/aPD1 | 100% ORR from a selected case | explicit evidence gap; case response retained as context |
| COAD, READ, UCEC | prevalence-weighted modeled ORRs | models retained as context; canonical anchors blank |
| UCEC_CNH/CNL | pMMR/MSS response assigned to molecular subtypes | gap: source does not isolate those subtypes |
| LUAD_STK11 | KRAS/STK11 evidence assigned to STK11/KEAP1 union; genomic n=637 used as response n | gap; invalid denominator removed |
| UVM ICI | mixed anti-PD-1/PD-L1 cohort labeled PD-1 | mixed-agent context retained; first-line PD-1 anchor 11.7% (2/17) from a separate prospective cohort |
| Ependymoma | 1/22 across mono and combo arms | nivolumab 1/12 = 8.3%; combination n=10 kept separate |
| DIPG, medulloblastoma | inferred zero ORRs with ordinary anchor confidence | formal-ORR gaps; outcome inferences remain context |
| GBM | enrolled n=184 used for ORR | response-evaluable n=153; bevacizumab comparator n=156 |
| MDS KEYNOTE-013 | enrolled n=28 used for response categories and calculated CIs | response-evaluable n=27; enrollment preserved separately |
| ESCA CheckMate 648 | 89/325 paired with 28% | 90/325, reported rounded 28%; correct source CI |
| ASPS disease control | 91% paired with 47/52 | descriptive count-derived 90.4%, explicitly distinguished from a reported DCR endpoint |
| FL TMB | 1.35, described as WES/mean | panel median 5.05 mut/Mb, n=119 |
| Pancreatic / midgut NET TMB | 1.9 / gap | advanced-site genome-wide WGS medians 1.35 / 1.05 |
| BCC / cSCC TMB | 65 / 45 with unrelated citations | Chalmers panel medians 47.3 (n=92) / 45.2 (n=266) |
| LCNEC TMB | George mean 8.6 entered as median | Chalmers panel median 9.9 (n=288), explicitly a different assay/cohort |
| MDS TMB | inferred conversion to 0.3/Mb | explicitly reported Chalmers median 0.8/Mb |
| Penile SCC TMB | 4.5 attributed to an erdafitinib trial | same value supported by Chalmers Table 1, n=60 |

Primary sources for these corrections:
[CheckMate 908](https://pmc.ncbi.nlm.nih.gov/articles/PMC10398811/),
[CheckMate 143](https://pubmed.ncbi.nlm.nih.gov/32437507/),
[KEYNOTE-013 Table 3](https://doi.org/10.1080/10428194.2022.2034155),
[CheckMate 648 regulatory report, Figure 2.3.2.2-6](https://www.fda.gov/media/182144/download),
[ASPS trial](https://pmc.ncbi.nlm.nih.gov/articles/PMC10729808/),
[FL Results 3.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12985221/),
[advanced NEN WGS](https://pmc.ncbi.nlm.nih.gov/articles/PMC8322054/), and
[Chalmers Table 1 and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC5395719/).

The rejected ADCC and RB values were means, not medians. ADCC now has a replacement
panel median and its original mean is retained separately; RB is restored as a mean.
The old FL value 1.35 cannot be rescued by relabeling it a mean: the cited paper
reports a 409-gene panel median of 5.05, with the observed range starting at 1.69.
Other directly checked medians include rectal NET, GIST, DSRCT,
BTC, NSCLC and thoracic SMARCA4-deficient tumors; their source populations, assay
methods and specimen-versus-patient distinctions remain explicit.

## PR review: original sources and recovered medians

An unsupported citation is not evidence that no median exists. The
[20-row recovery ledger](audits/tmb-source-recovery.csv) preserves the original
value/citation, what the claimed source actually reports, replacement evidence,
and the reason for retaining any gap. Review findings were filed in #530 before
the follow-up correction.

**P1: retained Chalmers claims disagreed with its actual supplementary table.**
Additional file 3, Table S1 supports ACC 2.7 (n=204), CHOL 2.5 (liver cohort,
n=1456), KIRP 2.7 (n=152), LIHC 3.6 (n=602), PAAD 1.8 (n=2483), THCA 1.8
(n=350), THYM 1.3 (n=108), THYMCA 2.5 (n=168), and UCS 3.6 (n=245).
The old numbers did not match. Those rows are corrected, and sample counts are
filled for 25 checked Chalmers rows, including an MPN median of 0.8 (n=138).
The [extracted source rows](audits/tmb-chalmers-source-rows.csv) record exact workbook
cell ranges, the download URL and SHA-256. No published medians were averaged.

**P2: withdrawal was unnecessarily final for recoverable claims.**

| Code | Recovered median, mut/Mb | n | Source and limit |
| --- | ---: | ---: | --- |
| UVM | 0.34 | 80 | [Wu 2019 Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6944566/); old number was correct, DOI was wrong |
| NUTM | 1.0 | 71 | [Kim 2025](https://pubmed.ncbi.nlm.nih.gov/40704901/); known-TMB subset of 116 registry patients; heterogeneous panels |
| UCEC_POLE | 150.8 | 61 | Nero 2025; pathogenic hotspot cohort including multiple classifiers |
| MCL | 3.3 | 75 | Chalmers Table S1, lymph-node mantle-cell cohort |
| MTC | 1.8 | 96 | Chalmers Table S1, medullary thyroid |
| ACINIC | 1.8 | 81 | Chalmers Table S1, salivary acinic-cell cohort |
| ADCC | 1.8 | 184 | Chalmers Table S1, salivary adenoid cystic cohort |
| VSCC | 5.2 | 72 | Chalmers Table S1, vulvar SCC |
| ANSC | 5.4 | 232 | Chalmers Table S1, anal SCC |
| SARC_CHON | 1.7 | 93 | Chalmers Table S1, bone cohort; not pooled with soft-tissue chondrosarcoma |

All Chalmers replacements above come from the actual
[published supplement](https://static-content.springer.com/esm/art%3A10.1186%2Fs13073-017-0424-2/MediaObjects/13073_2017_424_MOESM3_ESM.xlsx).
Its coding-panel definition includes synonymous substitutions and indels, then
filters drivers and germline variants. Wu uses nonsynonymous coding mutations
divided by 38 Mb. These medians cannot be interpreted as assay-harmonized estimates.

For UCEC_MSI, [Leon-Castillo 2020 Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7065171/)
provides a median of 21.5 in 127 MSI-H, POLE-wild-type tumors. This replaces 18,
which the old TCGA citation did not establish as a median. The reanalysis includes
synonymous coding variants and uses a 38 Mb denominator.

At that stage, seven original population-median claims remained unresolved:
HL, CTCL, HCL, BRCA_Normal, LUAD_EGFR, UCEC_CNL and UCEC_CNH. The best-effort
round below now supplies explicit estimates for each without reinstating the
unsupported claims. The initial review established, for example:

* The originally cited salivary paper reports alterations per tumor and fractions
  above a TMB threshold, not the claimed ACINIC median of 2.6.
* The [neuroblastoma paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6624164/) does
  mention an overall approximately 0.6 exonic mut/Mb median in its introduction,
  citing earlier work. It does not establish separate MYCN subgroup medians.
* EGFR evidence is available: [Hastings 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6683857/)
  reports 3.8 in 383 EGFR-mutant lung cancers, and
  [Offin 2019](https://pubmed.ncbi.nlm.nih.gov/30045933/) reports 3.77 in 153
  metastatic exon19del/L858R cases. Hastings is now selected as an explicitly labeled broader-cohort proxy; its
  population fit is not presented as exact.
* The primary Lawrence 2013 text establishes the median statistic and reports AML
  0.37/Mb, while per-type medians require its sample supplement (`MOESM256_ESM.xls`,
  resolved in Round 6 below).

Runtime review found no additional failures in the current regimen-fallback,
overlap-exclusion and gap-resolution cases. Passing software tests does not close
the remaining scientific verification work in #524.

Canonical response anchors now agree numerically with their selected endpoint
rows. This includes 5.3% for pretreated TNBC, 14.6% for PD-L1-positive cervical
cancer, 19.3% for response-evaluable ESCC, 7.8% for GBM, 41.6% for intermediate/poor
risk RCC on nivolumab/ipilimumab, 8.5% for mesothelioma, 25.9% for PD-L1-positive
NPC, 5% for the selected PD-L1-positive prostate cohort, 44.0% for melanoma
(CheckMate 067 3-year update, 140/316), 50.0% for MSI-H/dMMR endometrial cancer
(KEYNOTE-158 long-term follow-up, 47/94), and 11.6% for gastric/GEJ cancer. These are
**selected source settings**, not universal unselected rates for each ontology label. Prior anchors that rounded or blended
these values are preserved in git history and described in row notes.

## Interpretation and safeguards

* `source_verified` concerns the citation. Use `verified_ici_endpoints(rows)`
  to require both citation verification and a verified, nonempty endpoint
  locator. Default pooling applies that filter. Setting `verified_only=False`
  shows unresolved evidence and blocks a numerical pool if any selected
  endpoint is unverified.
* Default pooling selects one regimen and primary evidence only. Opting into
  alternates retains source rows, but shared citation/NCT/trial identities block
  a numerical pool because overlap has not been excluded. Invalid count/rate
  pairs also block pooling. Independent trials can still differ clinically;
  this guard is not a meta-analysis or a proof of cohort independence.
* Drug labels now separate monotherapy, PD-1/CTLA-4, PD-L1 combinations,
  chemotherapy-containing arms, CTLA-4 alone, non-ICI controls, and mixed-agent
  cohorts. Controls, inferred outcomes, modeled blends and out-of-population
  context do not contribute to pools. The forest plot explicitly requests
  alternate trial points while retaining a primary-only numerical summary.
* DART high-grade pan-NEN evidence is not LCNEC-specific; differentiated thyroid
  context is not ATC evidence; overall soft-tissue sarcoma is not synovial sarcoma.
  These rows remain inspectable, but cannot supply those subtype pools.
* The legacy `apd1` table includes explicitly tagged fallback regimens. Filter
  `drug_target == 'PD-1'` for monotherapy analyses. Inspect endpoint population,
  denominator, biomarker selection and evidence inheritance alongside every value.
* TMB `published_median` provenance requires a checked source. Other reviewed
  types distinguish means, recalculated statistics, unspecified summaries,
  population proxies and approximations; all 116 numeric TMB rows now carry
  reviewed dispositions (`tmb_source_not_revalidated = 0`), alongside 15 explicit
  `audited_gap` rows. For the directly source-checked subset (excluding proxies and
  capture approximations):

```python
from oncoref import tmb

reviewed = tmb.cancer_tmb_df().query("source_review_status == 'source_checked'")
# Keep tmb_assay, source_scope, source_review_notes and n_samples in comparisons.
```

The [current review queue](#round-13-which-results-can-support-a-clinical-lookup)
lists the remaining primary reports and endpoints for #524.

## Typed means and continued verification (#532)

A supported mean is valid evidence when it is labeled as a mean. The TMB API now
provides `tmb_mut_mb` and `tmb_statistic`; the scalar lookup prefers a median and
falls back to a mean, then an explicitly typed estimate. `median_tmb_mut_mb` stays blank for mean-only evidence, and
`mean_tmb_mut_mb` stays blank when a mean from that source has not been curated.
Assays and populations still require inspection before comparing numbers.

[Retinoblastoma WGS Results 2.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7918943/)
supports **mean 0.085 genome-wide substitutions/Mb, n=21**. This restores the
original value with `published_mean` provenance; it is not coding TMB or an
SNV-plus-indel rate. [Ho 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3708595/)
supports **mean approximately 0.31 nonsilent mutations/Mb, n=60** for ADCC.
That independent estimate is retained in the [alternative-source ledger](audits/tmb-alternative-source-estimates.csv),
without attributing it to the cohort supplying the selected panel median.

## Second verification round: every withdrawn response anchor

The [10-code response recovery ledger](audits/ici-withdrawn-anchor-verification.csv)
accounts for every original canonical response withdrawal in both ICI and aPD1.
It distinguishes observed outcomes, modeled prevalence blends, inferred zeros,
regimen mismatches, and population mismatches. Means cannot remedy those issues.

[Rossi 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6584707/) restores a UVM
PD-1 anchor: **11.7%, 2/17**, with first-line setting, prospective observational
design, RECIST 1.1 endpoint, and low confidence explicit. The old mixed-agent
3.6% estimate remains separately available as context.

Further review of [Skoulidis 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6030433/)
found subgroup denominator errors (#533). SU2C KL is **4/54**, with PD-1 alone
or combined with CTLA-4, rather than 7.4% over all 174 patients. CheckMate-057 KL
is **0/6**, not 0/24; its spurious computed CI is removed. Both remain contextual
for the broader STK11/KEAP1 ontology code.

The alternative TMB ledger now preserves verified EGFR-mutant lung mean/median,
MF and Sezary estimates, and a newer Hodgkin panel mean/median with their actual
cohort limits. The original Hodgkin table contains 37 numeric entries while its
text reports 34; the [transcribed table column](audits/tmb-hodgkin-table-discrepancy.csv)
preserves patient row numbers and the source-image hash. Its tabular median is
8.8, but the mismatch prevents labeling that as the paper's n=34 cohort median.
TCGA endometrial supplements were downloaded and inspected: their selected-gene
SMG tables cannot be summed into whole-exome per-patient TMB. These source limits,
and checks of classic HCL, normal-like breast, and the original high-risk
neuroblastoma report, are recorded for all remaining TMB gaps.

## Third round: recover MYCN subgroup data and recheck retained NBL

[Lee 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7653769/) reports a **0.66 mut/Mb
median in 58 MYCN-nonamplified tumors**, after excluding synonymous variants.
It spans 26 high-risk and 32 non-high-risk East Asian patients. This restores
`NBL_MYCNnonamp` using a directly relevant cohort.

[Pugh 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3682833/) supplies actual
per-sample total-exonic and nonsilent rates in Supplementary Table 1. Reanalysis
of its **77 MYCN-amplified high-risk cases** yields a nonsilent median of
**0.4330966 mut/Mb**, curated as 0.43 and labeled `sample_recomputed_median`.
The separate nonamplified high-risk group has n=158; five unknown-status cases
are excluded only from subgroup calculations. The complete 240-case extraction
reproduces the paper's rounded overall medians, 0.60 total exonic and 0.48 nonsilent.
The retained parent NBL value 0.60 now cites this direct primary source with
high-risk scope and synonymous inclusion explicit.

[Extracted sample rates](audits/tmb-pugh2013-sample-rates.csv) and
[recomputed means/medians with source hash](audits/tmb-pugh2013-recomputed.json)
make the calculation reviewable. Reproduce the extraction from the original workbook:

```bash
python scripts/recompute_neuroblastoma_tmb.py --workbook Pugh-TableS1.xlsx --output-dir docs/audits
```

The alternative ledger preserves both statistics for both mutation definitions.
The default amplified and nonamplified values come from different risk/ancestry
cohorts and cannot establish an effect of MYCN amplification on TMB. Use the
within-Pugh subgroup summaries for a like-assay comparison, with high-risk scope.


## Fourth round: retained statistics and cohort denominators

[Fernandez-Cuesta 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4132974/) explicitly
reports lung carcinoid **mean 0.4 nonsynonymous mutations/Mb**, from 44 independent
pairs (29 WGS and 15 WES). `NET_LUNG` now uses the mean field, with no invented median.

[de Bitter 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9637208/) supports GBC
**median 5.5 in 96 TMB-evaluable samples**. TSO500 TMB includes synonymous variants;
the separate 54-gene actionable panel is not the TMB assay. The cohort was selected
for at least pT2a disease and 30% tumor content. Results define TMB-high as >=10,
although the abstract uses >10; the detailed Results support the curated threshold.

The [craniopharyngioma source](https://pmc.ncbi.nlm.nih.gov/articles/PMC3982316/)
places 0.9/Mb in its mixed **15-case discovery cohort**, not three papillary cases.
Its exact statistic is not named in the prose. [George 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4861069/)
reports SCLC 8.62 nonsynonymous mutations/Mb in 110 WGS specimens without naming the
summary statistic in the prose. Both original workbooks were inspected; sample
metadata and variant calls alone do not establish callable denominators for a
recalculated per-Mb median. At the close of Round 4, those two values remained
`needs_source_review` (resolved in Round 7 below), with corrected cohort notes and
[supplement URLs/hashes](audits/tmb-retained-source-supplements.json).


## Fifth round: best-effort estimates for all seven remaining withdrawals (#536)

Means are usable when identified correctly. A median describes the middle sample;
a mean is sensitive to a high-TMB tail. Mixing them without labels can change a
cross-cancer ranking. Neither summary determines an individual patient's TMB or
ICI response. Both are retained when available from the same cohort.

The [seven-row estimate ledger](audits/tmb-best-effort-estimates.csv) records the
selected values and limitations; the original rejected claims remain in the
[recovery ledger](audits/tmb-source-recovery.csv).

| Code | Selected mut/Mb | Statistic and source population |
| --- | ---: | --- |
| HL | 7.66 | [Wienand 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6963251/), reported summary, n=23 newly diagnosed classical HL, flow-sorted HRS-cell WES; exact summary statistic not assigned |
| CTCL | 3.5 | [Mycosis fungoides 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11222946/), median in 67 specimens from 48 patients; MF proxy for broader CTCL |
| BRCA_Normal | 1.28 | Recomputed median of 36 normal-like TCGA PanCancer Atlas cases; same-cohort mean 1.93 |
| LUAD_EGFR | 3.8 | [Hastings 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6683857/), median in 383 EGFR-mutant lung cancers; same-cohort mean 5.6; broader lung-cohort proxy |
| HCL | ~0.2 | Approximation from five classic HCL exomes in [Bibi 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4752330/), Table 2 and capture methods |
| UCEC_CNL | 2.9 | [TCGA 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3704730/), reported subgroup rate, n=90; summary statistic unspecified |
| UCEC_CNH | 2.3 | Same source, n=60; summary statistic unspecified |

For the two endometrial groups, Figure 2 confirms subgroup counts and the
mutations-per-Mb scale. The prose inconsistently combines a per-base exponent
with per-Mb wording; the curated values use the figure scale. These remain the
original genomic classes, not automatic substitutions for IHC surrogate groups.
A numeric TMB estimate does not fill either subtype's response-evidence gap.

**Normal-like breast cancer is not TNBC.** Normal-like is a gene-expression
classification, potentially influenced by nonneoplastic tissue. TNBC is defined
by ER, PR and HER2 status. Most TNBC is basal-like, but the classifications overlap
imperfectly ([Prat 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3579595/)). The new
normal-like estimate joins patient subtype labels to sample nonsynonymous TMB in
[cBioPortal's pinned TCGA release](https://github.com/cBioPortal/datahub/tree/0cc9138746c08b304f8dac92c31983e0ef44af1d/public/brca_tcga_pan_can_atlas_2018).
All 36 eligible samples represent unique patients. The [extracted rates](audits/tmb-normal-like-sample-rates.csv)
and [source hashes and full-precision calculation](audits/tmb-normal-like-recomputed.json)
make it reproducible. These are portal-provided rates; callable bases were not
independently reconstructed. The cited PanCancer publication identifies the study,
not a published normal-like median. This release differs from the eight normal-like
cases excluded in the 2012 breast paper. Confidence remains low because of subtype
interpretation, cohort size and purity effects.

```bash
python scripts/recompute_normal_like_breast_tmb.py --sample data_clinical_sample.txt --patient data_clinical_patient.txt --sequenced cases_sequenced.txt --output-dir docs/audits
```

For HCL, unflagged nonsynonymous counts 10, 22, 7, 10 and 4 have median 10.
Dividing by the two nominal capture sizes (44.1 and 50 Mb) gives 0.20–0.23,
rounded to **~0.2**. The [count extraction](audits/tmb-hcl-source-counts.csv) and
[calculation](audits/tmb-hcl-approximation.json) retain the restrictive filtering:
using all candidate nonsynonymous counts gives 0.38–0.43 instead. These ranges
show method sensitivity, not confidence intervals. Neither the sample-specific
kit assignment nor the callable coding intersection is established. This is a
low-confidence approximation; matching the old rounded number does not validate
the old source or a population-median claim.

The API preserves blank mean/median fields for HL, HCL, the two endometrial
reported rates, and (from Round 7) CRANIO. Their values live in `estimate_tmb_mut_mb`, selected only after
median and mean, with `tmb_statistic` set to `unspecified` or `approximate`.
The audit retains explicit flags for unknown summary statistic, population proxy
and approximation. Source checking is separate from fit to the ontology population.


## Sixth round: Lawrence 2013, Gröbner 2018, PanCancer Atlas and remaining TMB cohorts

Round 6 downloaded and SHA-256-verified the primary supplements and clinical portal
tables behind 64 of the 67 remaining `needs_source_review` TMB rows, reducing
`tmb_source_not_revalidated` from **67 to 3**. Every row-level disposition, legacy
comparison, assay definition and locator is recorded in the
[64-row Round 6 verification ledger](audits/tmb-round6-source-verification.csv).

* **Lawrence et al. 2013 (`PMID:23770567`, 19 recomputed cohorts + 3 misattributed rows resolved):**
  Supplementary workbook `MOESM256_ESM.xls` (`Table S2!A2:E3084`) supplies published
  per-sample `coding_mutation_rate` values (`n_coding_mutations / 30,000,000`,
  counting synonymous and nonsynonymous coding base substitutions across 3,083 unique
  tumor-normal pairs: 2,957 WES and 126 WGS). Exact medians and sample counts are
  recomputed for 19 cohorts (`BLCA`, `BRCA`, `CESC`, `CLL`, `DLBC`, `ESCA` with
  explicit `esophageal_adenocarcinoma_subset` scope, `GBM`, `HNSC`, `KIRC`, `LAML`,
  `LGG`, `LUAD`, `LUSC`, `MBL`, `MM`, `OV`, `PRAD`, `RT`, and `SKCM`) in
  [sample rates](audits/tmb-lawrence2013-sample-rates.csv) and
  [provenance JSON](audits/tmb-lawrence2013-recomputed.json). Endometrial carcinoma
  (`UCEC`) was absent from Lawrence's 27 cohorts and is replaced by
  [Wu 2019 Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6944566/) (`2.63` mut/Mb,
  `n=522`); Lawrence's pooled `Colorectal` cohort (`3.2` mut/Mb, `n=231`) did not
  separate colon from rectum, so `COAD` (`4.5`, `n=7,758`) and `READ` (`3.6`,
  `n=1,318`) now use site-specific medians from Chalmers Table S1 (`31` checked rows
  in [tmb-chalmers-source-rows.csv](audits/tmb-chalmers-source-rows.csv)).
* **Gröbner et al. 2018 (`PMID:29489754`, 16 primary pediatric cohorts):**
  Joining `MOESM3_ESM.xlsx` `S_Table2` (`Type=Primary`) to `S_Table3` (`Total
  Mutations Per Mb`) across all 879 unique primary pediatric tumors reproduces the
  paper's published overall primary median (`0.13/Mb`), `HEPB` lower bound (`0.02/Mb`,
  `n=16`), and rhabdomyosarcoma subgroup medians (`SARC_RMS_ERMS` `0.27/Mb`, `n=13`;
  `SARC_RMS_ARMS` `0.12/Mb`, `n=4`), while establishing primary-tumor medians for
  `WILMS`, `ATRT`, `SARC_OS`, `SARC_EWS`, `B_ALL`, `T_ALL`, `EPN`, `BL` (replaces
  count-free Love 2012), `DIPG` (`HGG_K27M`, replaces count-only Mackay 2017), and
  all four medulloblastoma molecular subgroups (`MBL_WNT`, `MBL_SHH`, `MBL_G3`,
  `MBL_G4`, replacing raw genome-wide count tables in Northcott 2017). Gröbner
  normalizes coding SNVs and indels by sample-specific `>=6x` `MuSiC-bmr` covered
  ROI (`~95–135 Mb` WES, `~218 Mb` WGS), documented in `tmb_assay` (`*_MuSiC_bmr`)
  and [provenance JSON](audits/tmb-grobner2018-recomputed.json) alongside
  [extracted primary sample rates](audits/tmb-grobner2018-sample-rates.csv).
* **Pinned TCGA PanCancer Atlas (`PMID:29625048`, 15 additional subtype/histology cohorts):**
  Extending the pinned `cBioPortal/datahub` (`0cc9138746c08b304f8dac92c31983e0ef44af1d`)
  methodology from `BRCA_Normal` across `BRCA` (`BRCA_Basal`, `BRCA_HER2`, `BRCA_LumB`,
  `BRCA_LumA`, where TCGA 2012 Fig. 2 reported means rather than medians), `HNSC`
  (`HNSC_HPVneg`, `HNSC_HPVpos`), pathology-reviewed `SARC` (`SARC` soft-tissue
  subset `1.4` mut/Mb in `n=227` excluding two benign desmoid cases, plus `SARC_DDLPS`,
  `SARC_LMS`, `SARC_UPS`, `SARC_MYXFIB`, `SARC_SYN`), `KICH`, `PCPG`, and `TGCT`
  yields one primary sample per unique mutation-profile-eligible subtyped patient
  ([sample rates](audits/tmb-pancan-sample-rates.csv),
  [cohort summary](audits/tmb-pancan-cohort-summary.csv), and
  [provenance JSON](audits/tmb-pancan-recomputed.json)). Requiring non-empty PanCancer
  Atlas `SUBTYPE` alongside `cases_sequenced` eligibility excludes portal rows where
  absent MAF calls were zero-filled.
* **Direct primary-text checks, proxies, and three new `audited_gap` rows:**
  [Fabrizio 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6087857/) directly
  verifies `CRC` (`4.5`, `n=6,004`) and `CRC_MSI` (`46.8`, `n=302`, `5.0%` of CRC,
  replacing an unverified `46` attributed to Chalmers). `SARC_CHOR` (`0.53`, `n=80`)
  is promoted from secondary review `PMID:38892063` to primary skull-base WGS study
  [Bai 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7859411/). For `ATC`,
  [Zeng 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11077417/) `3.8 ± 1.2` SNVs/Mb
  is explicitly `mean ± 99% CI`, so `ATC` uses Chalmers Table S1 (`2.5`, `n=147`) and
  retains the Zeng mean in [tmb-alternative-source-estimates.csv](audits/tmb-alternative-source-estimates.csv);
  Chalmers Table S1 also supplies `NEC_MERKEL` (`4.3`, `n=206`), `MENINGIOMA` (`1.8`,
  `n=326`), `SARC_LPS_UNSPEC` (`1.7`, `n=451`), and the broader-cohort `NPC` proxy
  (`2.7`, `n=105`, nasopharynx and paranasal undifferentiated carcinoma). Adult/rare
  `SARC_RMS_PRMS` and `SARC_RMS_SSRMS` (absent from pediatric Gröbner 2018 and
  Chalmers Table S1) and `CHOROID_PLEXUS` ([Thomas 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8041331/)
  reported tumor-only variant counts `20 ± 8` without matched normals or per-Mb
  denominators) are withdrawn to explicit `audited_gap` rows. At the close of Round 6,
  only `SCLC` (`8.62`, statistic unspecified in `PMID:26168399`), `CRANIO` (`0.9`,
  statistic unspecified in `PMID:24413733`), and `SARC_CIC` (`0.5`, closed-access
  `PMID:29901569`) remained `needs_source_review` (resolved in Round 7 below).

Reproduce the Round 6 extractions from downloaded primary supplements/tables:

```bash
python scripts/recompute_lawrence2013_tmb.py --workbook 41586_2013_BFnature12213_MOESM256_ESM.xls --output-dir docs/audits
python scripts/recompute_grobner2018_tmb.py --workbook 41586_2018_BFnature25480_MOESM3_ESM.xlsx --output-dir docs/audits
python scripts/recompute_tcga_pancan_tmb.py --source-dir /path/to/pancan-tables --output-dir docs/audits
```


## Seventh round: final TMB resolution (`SCLC`, `CRANIO`, `SARC_CIC`) and source-by-source ICI endpoint verification

Round 7 completes primary-source TMB verification across all 131 cancer types
(`tmb_source_not_revalidated: 3 -> 0` in [tmb-round7-source-verification.csv](audits/tmb-round7-source-verification.csv))
and steps through all 83 previously flagged response references (`282` target
endpoint rows in [ici-round7-source-verification.csv](audits/ici-round7-source-verification.csv)):

* **`SCLC` (`9.9` mut/Mb, `n=913`, `published_median`):** [George 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4861069/)
  reports `8.62` nonsynonymous mutations/Mb across `110` WGS specimens without naming
  mean versus median (and cBioPortal `sclc_ucologne_2015` has mean `268.34` vs median
  `234.0` nonsynonymous mutations). Following the `NEC_LUNG_LARGECELL` precedent,
  `SCLC` uses the published Chalmers 2017 Additional file 3 Table S1 median of
  **`9.9` mut/Mb (`n=913`, `Sheet1!A8:C8`)** in [tmb-chalmers-source-rows.csv](audits/tmb-chalmers-source-rows.csv)
  (`32` checked Chalmers cohorts), while retaining George 2015 (`8.62`, `unspecified`,
  `n=110`) in [tmb-alternative-source-estimates.csv](audits/tmb-alternative-source-estimates.csv).
* **`CRANIO` (`0.9` mut/Mb, `n=15`, `reported_summary` / `unspecified`):** Chalmers 2017
  has no craniopharyngioma cohort, and [Brastianos 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC3982316/)
  confirms `0.9` nonsynonymous mutations/Mb across `15` WES discovery cases (`12`
  adamantinomatous, `3` papillary) without naming the summary statistic in prose or
  exporting callable bases in Supplementary Tables 1–2. Moving `0.9` from
  `median_tmb_mut_mb` to `estimate_tmb_mut_mb` (`estimate_statistic="unspecified"`,
  `source_review_status="source_checked"`) preserves `cancer_tmb("CRANIO") == 0.9`
  without asserting an unverified median, matching `HL`, `UCEC_CNL`, and `UCEC_CNH`.
* **`SARC_CIC` (`0.9` mut/Mb median, `0.62` mean, `n=6`, `sample_recomputed_median`):**
  Closed-access Mangray 2018 (`1.2` mut/Mb, `PMID:29901569`) is replaced by SHA-256-verified
  [Nacev et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9200818/) Supplementary Data 2
  (`41467_2022_30453_MOESM3_ESM.xlsx`, joining `4_Fusion source` `CIC` fusions in
  pathology-reviewed `RCS_Other` to `1_Master_Patient_Table` `Sample type=Primary`):
  `6` TMB-evaluable primary patients (of `10` primary `CIC`-rearranged round-cell
  sarcoma patients; rates `0, 0, 0.9, 0.9, 0.9, 1.0`) yield exact median **`0.9` mut/Mb**
  and mean **`0.62` mut/Mb** ([sample rates](audits/tmb-nacev2022-cic-sample-rates.csv)
  and [provenance JSON](audits/tmb-nacev2022-cic-recomputed.json)), concordant with
  Nacev 2022's overall `RCS_Other` median of `0.9` mut/Mb (`n=21`).
* **ICI/aPD1 verbatim locator verification, denominator recovery, and primary-source corrections:**
  Across all 282 reviewed target estimates, **159** open-text PMC, PubMed abstract,
  and ClinicalTrials.gov endpoints are upgraded to `verified` with verbatim substring
  quotes; **12** missing response denominators are recovered (`5` from PMC full
  text/abstracts in CONDOR `PMID:30383184`, IMmotion150 `PMID:29867230`, and DART
  high-grade NEN `PMID:33882143`; `7` from ClinicalTrials.gov v2 outcome modules in
  KEYNOTE-052 `NCT02335424`, HAWK `NCT02207530`, KEYNOTE-048 `NCT02358031`, and
  KEYNOTE-086 `NCT02447003`); and primary-source discrepancies are corrected in
  KEYNOTE-158 `UCEC_MSI` (`PMID:39847999`: `47/94 = 50%`, `95% CI 40–61`, replacing
  `48%` from earlier `n=79`), CheckMate 067 3-year `SKCM` (`PMID:28889792` Table 1:
  nivolumab `140/316 = 44%` and nivo+ipi `183/314 = 58%`), CheckMate 040 Cohort 4 Arm A
  `LIHC` BICR DCR (`27/50 = 54%`, `PMID:33001135` & `NCT01658878`), HIMALAYA durvalumab
  OS (`16.56` mo, `95% CI 14.06–19.12`), CheckMate 205 Cohort B `HL` IRC ORR (`54/80 =
  68%`, replacing misattributed `IRORR 71%`), `NEC_LUNG_LARGECELL` nivolumab `source_n`
  (`17`, `PMID:34590004` Table 2), `SARC_ASPS` responder tumor-shrinkage denominator
  (`n=19`, `PMID:37672694`), `SARC028` synovial-sarcoma label (`PMID:28988646` Table 3),
  JAVELIN urothelial CI (`27/161 = 17%`, `95% CI 11–24`), and right-censored single-responder
  `NEN_EXTRAPULMONARY_HG` DOR (`13+` mo -> `not_reported`). Paywalled endpoints remain
  explicitly unverified (`citation_only` / `source_section`) rather than inferred.

```bash
python scripts/recompute_nacev2022_cic_tmb.py --workbook 41467_2022_30453_MOESM3_ESM.xlsx --output-dir docs/audits
```

## Eighth through tenth rounds: ClinicalTrials.gov v2, FDA/EMA regulatory assessments, and open-access primary texts

Rounds 8 through 10 extend primary-source verification across open regulatory labels
and assessment reports (FDA Multi-Discipline Reviews, 2026 FDA USPIs, EMA EPAR CHMP
Assessment Reports), ClinicalTrials.gov v2 posted results, and open-access PMC/journal
records without relying on any secondary summary site (`numeric_source_location_not_verified:
153 -> 113 -> 84 -> 70`, `response_denominator_missing: 19 -> 18 -> 15 -> 11`,
`flagged_records: 199 -> 160 -> 131 -> 115`, and `723/787` [91.9%] endpoint locators
`verified`):

* **Round 8 (34 endpoints, `v1.67.2`):** Verified 29 posted ClinicalTrials.gov v2
  endpoints across `NCT02564263` (KEYNOTE-181 `ESCA` `33/198 = 16.7%`, `95% CI
  11.8–22.6`), `NCT03132636` (cemiplimab `BCC` DOR corrected to `n = 27` responders
  with lower CI `15.5` mo), `NCT03298451` (HIMALAYA `LIHC` ORR responder counts
  `66/389`, `79/393`, `20/389`), `NCT02358031` (KEYNOTE-048 `HNSC` `51/301`),
  `NCT03246958`, `NCT02335411`, IMvigor210 (`BLCA` DOR `n = 27`), and CheckMate 139
  (`DLBC` DOR `n = 1`), plus all 5 `SARC_MPNST` endpoints from
  [PMC13065800](https://pmc.ncbi.nlm.nih.gov/articles/PMC13065800/).
* **Round 9 (26 endpoints: 24 newly verified + 2 denominator-enriched, `v1.67.17`):**
  * **ClinicalTrials.gov v2 posted outcomes:** `NCT01866319` (KEYNOTE-006 `SKCM` Q2W
    `94/279 = 33.7% [28.2–39.6]` and Q3W `91/277 = 32.9% [27.4–38.7]`), `NCT01673867`
    (CheckMate 057 `LUAD` PD-L1 `>=5%` `34/94 = 36.2% [26.5–46.7]`), `NCT03143153`
    (CheckMate 648 `ESCA` fixing two off-by-one responder counts in PD-L1 `>=1%`
    nivo+ipi `55 -> 56/158 = 35.4% [28.0–43.4]` and nivo+chemo `83 -> 84/158 = 53.2%
    [45.1–61.1]`, plus all-randomized nivo+chemo `152/321 = 47.4% [41.8–53.0]`),
    `NCT02008227` (OAK `LUAD` PP-ITT atezolizumab `58/425 = 13.6% [10.53–17.28]`), and
    `NCT02054806` (KEYNOTE-028 `BTC` Cohort A5 DOR `not_reached` in `n = 4`
    responders).
  * **2026 FDA USPI regulatory labels (`regulatory_trial_report`):**
    [OPDIVO USPI (2026-08-12)](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=f570b9c4-6846-4de2-abfa-4d0a4ae4e394)
    (CheckMate 743 `MESO` Table 67 ORR/DOR 95% CIs for both arms, ATTRACTION-3 `ESCA`
    Table 85 `33/171` and `34/158`, CheckMate 227 `LUAD` Section 14.2),
    [KEYTRUDA USPI (2026-10-16)](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=097d166f-b73b-41d3-9b37-7653cd2a0c41)
    (KEYNOTE-158 pancreatic MSI-H Table 85 `4/22`, `95% CI 5–40`), and
    [IMFINZI USPI (2026-11-13)](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=8baba4ea-2855-42fa-9bd9-5a7548d4cec3)
    (HIMALAYA `LIHC` Table 36 CRR `12/393` STRIDE and `0/389` sorafenib).
  * **Open PMC full text & PubMed abstracts:** [PMC10398811](https://pmc.ncbi.nlm.nih.gov/articles/PMC10398811/)
    plus `NCT03130959` arm denominators (CheckMate 908 `DIPG`, `EPN`, and `MBL`
    inferred-zero ORR rows), [PMC6439773](https://pmc.ncbi.nlm.nih.gov/articles/PMC6439773/)
    (PCD4989g `BRCA_TNBC` `11/115 = 10%`), `PMID:31046082` (KEYNOTE-100 `OV`
    `21/285 + 9/91 = 30/376 = 8.0%`), and `PMID:37429302` (AcSe `SARC_CHOR` `0/34`
    and `SARC_DSRCT` `0/8` CRR).
* **Round 10 (20 endpoints: 18 newly verified + 2 denominator-enriched, `v1.67.19`):**
  * **FDA Multi-Discipline Review (`regulatory_trial_report`):**
    [FDA BLA 761289 Multi-Discipline Review (HIMALAYA)](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/761289Orig1s000MultidisciplineR.pdf)
    Table 19 (p. 102) verifies `LIHC` durvalumab monotherapy CRR `6/389 = 1.5%`.
  * **EMA EPAR CHMP Variation Assessment Reports (`regulatory_trial_report`):**
    [EMA/155438/2022 (CheckMate 648, WS/2113)](https://www.ema.europa.eu/en/documents/variation-report/opdivo-h-c-ws-2113-epar-assessment-report-variation_en.pdf)
    verifies `ESCA` all-randomized nivo+ipi median DOR `11.1` mo (`n = 90` BICR
    responders of `N = 325`) and corrects a copied PD-L1 `>=1%` subgroup lower CI typo
    (`7.1 -> 8.3` mo, `95% CI 8.3–14.3`);
    [EMA/319415/2021 (Libtayo Study 1620, II/0012)](https://www.ema.europa.eu/en/documents/variation-report/libtayo-h-c-004844-ii-0012-epar-assessment-report-variation_en.pdf)
    Table 1 & Section 3.2 verify `BCC` laBCC (`N = 84`) IRC DCR `67/84 = 79.8%
    [69.6–87.7]`, durable DCR `50/84 = 59.5% [48.3–70.1]`, and primary median PFS
    `19.3` mo `[8.6–NE]`;
    [EMA/CHMP/591139/2019/corr. (KEYNOTE-048, II/0065)](https://www.ema.europa.eu/en/documents/variation-report/keytruda-h-c-3820-ii-0065-epar-assessment-report-variation_en.pdf)
    Table 36 verifies pembrolizumab monotherapy Final Analysis median DOR across
    `CPS>=1` (`23.4` mo, `n = 49` responders of `N = 257`), ITT (`22.6` mo, `n = 51` of
    `N = 301`), and `CPS>=20` (`22.6` mo, `n = 31` of `N = 133`);
    [EMA/CHMP/424195/2019 (KEYNOTE-051, II/0071)](https://www.ema.europa.eu/en/documents/variation-report/keytruda-h-c-3820-ii-0071-epar-assessment-report-variation_en.pdf)
    p. 17 verifies the single pediatric epithelioid sarcoma partial response with no
    histology-specific denominator (`not_estimable`);
    [EMA/246304/2016 (CheckMate 057, II/0002)](https://www.ema.europa.eu/en/documents/variation-report/opdivo-h-c-003985-ii-0002-epar-scientific-discussion-variation_en.pdf)
    Table 16 & Table 22 verify `LUAD` PD-L1 `>=1%` (`38/123 = 30.9% [22.9–39.9]`) and
    PD-L1 `<1%` (`10/108 = 9.3% [4.5–16.4]`), clearing two `response_denominator_missing`
    flags; and
    [EMA/224161/2022 (KEYNOTE-158 MSI-H, II/0109)](https://www.ema.europa.eu/en/documents/variation-report/keytruda-h-c-003820-ii-0109-epar-assessment-report-variation_en.pdf)
    Table 44 verifies `PAAD` MSI-H (`N = 22`) median PFS `2.1` mo (`95% CI 1.9–3.4`,
    restored from `2.0`).
  * **Open-access primary papers & PubMed abstracts:**
    [Peters et al., *Ann Oncol* 2022 (`PMID:35124183`)](https://doi.org/10.1016/j.annonc.2022.01.074)
    verifies CheckMate 743 `MESO` 3-year OS rate `23.2% [18.4–28.2]` and median DOR
    `11.6` mo `[8.2–16.8]` (`n = 120` BICR responders), correcting the citation from the
    2021 primary paper (`PMID:33485464`);
    [PMC8330584 (`PMID:34380663`)](https://pmc.ncbi.nlm.nih.gov/articles/PMC8330584/)
    verifies DART/SWOG S1609 `SARC_ANGIO` median OS (`not_reached`) and DOR
    (`not_reported`; individual durations `5, 7, 12+, 13+` mo);
    [PMC12211841 (`PMID:40588371`)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12211841/)
    verifies DART/SWOG S1609 `NET_PANCREAS` DOR (`not_reported`);
    [Sehgal et al., *JAMA Oncol* 2024 (`PMID:39446365`)](https://pubmed.ncbi.nlm.nih.gov/39446365/)
    verifies `ATC` (`NCT03246958`) CBR `5/10 = 50.0%`, superseding the ASCO 2020
    conference abstract; and exact binomial/Clopper-Pearson counts from the verbatim
    [PMID:35777186](https://pubmed.ncbi.nlm.nih.gov/35777186/) abstract (`25.7%` of
    `N = 109` = `28` PD-L1+; `3/28 = 10.7% [2.3–28.2]` and `2/77 = 2.6% [0.3–9.1]`)
    clear the two `SGC` `response_denominator_missing` flags.
  * At the end of round 10, 60 numeric endpoint rows and 10 linked clinical
    lookups still lacked verified locations.

## Rounds 11 and 12. Corrections and publication cutoffs

Round 11 verified 34 further endpoint locators and recovered three denominators.
Round 12 verified seven more and returned three incorrect abstract matches to
review. This brought the total to 761 verified locators.

* The [AcSé correction](https://pubmed.ncbi.nlm.nih.gov/37797643/) changes the
  chordoma median progression-free survival from 6.6 to 6.1 months. The
  12-month progression-free and overall survival figures of 31.2% and 76.6%
  belong to [ASCO abstract 11520](https://doi.org/10.1200/JCO.2021.39.15_suppl.11520).
  Those landmarks retain the earlier source.
* The [KEYNOTE-158 cervical cancer report](https://doi.org/10.1200/JCO.18.01265)
  gives the disease control rate confidence interval of 21.7–40.7% in Table 2.
  The mesothelioma analysis has a separate cohort and report.
* Recorded best responses, response types and disease control in the rare
  sarcoma subgroups remain provisional. In particular, 28 of 34 rounds to
  82.4% for chordoma disease control. The calculation checks the arithmetic
  only. The 2017 KEYNOTE-028 candidates also remain separate from the earlier
  7.8-month analysis and the later registry follow-up.

See [round 13](#round-13-which-results-can-support-a-clinical-lookup) for the
current evidence and the effects on clinical lookups.
