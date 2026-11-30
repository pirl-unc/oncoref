# Individual Primary-Paper Adjudication of Remaining 459 Non-Unsafe CTA Nominations (#638)

Reviewed **2026-11-29** across all **459** previously pending non-`Unsafe` human CTA
nominations in the 2,540-gene mapped nomination universe (`unassessed_pending_primary_adjudication: 459 -> 0`).

## Scope and Primary-Source Coverage

Every non-`Unsafe` nomination lacking a prior individual primary-paper, antibody-specificity,
or `CA only` functional adjudication was stepped through source by source against cached
PubMed records (`3,186` unique PMIDs) and EuropePMC / PubMed Central JATS full-text XML
(`515` open-access full-text articles):

- **By current versioned category (`459` total):**
  - `CTA`: `217`
  - `Cancer Antigen only`: `5` (`PRR20A`–`PRR20E` multi-copy PEG)
  - `Reproductive Antigen only`: `102`
  - `Other`: `135`
- **By adjudication status:**
  - `adjudicated_primary_literature`: `379`
  - `adjudicated_functional_review`: `5` (`PRR20A`–`PRR20E` identical-protein 13q21.1 tandem array linked to `oncoref.ca_only_review`, `PMID:27062923`)
  - `adjudicated_nomination_and_atlas_only`: `75` (explicitly distinguishing zero-hit, somatic-cancer-only, or paralog/alias-collided search results from positive normal-tissue safety evidence; `zero_hits_not_safety_evidence = True`)
- **By review depth:**
  - `full_text_or_structured_section`: `327`
  - `abstract_plus_pinned_annotation`: `52`
  - `functional_literature_review`: `5`
  - `nomination_and_atlas_only`: `75`

Combined with the **295** previously adjudicated nominations, all **754** non-quantitative-only
nominations now carry individual review dispositions alongside the **1,786** `Unsafe` nominations
excluded by quantitative Vital/Important normal-organ expression (`excluded_by_quantitative_normal_screen`),
preserving both provenance classes independently across all **2,540** mapped nominations.

## Primary-Literature Category-Change Proposals (8 Genes)

To preserve frozen release receipt hashes on `target-selection.csv.gz` while surfacing
every primary-paper safety finding, `cta_nomination_ledger.nomination_ledger()` records
`adjudicated_proposed_category` and `adjudicated_change_proposed` side by side with
`oct25_category`, `oct25_proposed_category`, and `current_category`:

| Gene | Ensembl ID | Current category | Proposed category | Review depth | Key primary finding |
| --- | --- | --- | --- | --- | --- |
| `CST8` | `ENSG00000125815` | `Reproductive Antigen only` | `Other` | `abstract_plus_pinned_annotation` | Direct conflict between primary 2026 adult human Vital-tissue hippocampal neuron/astrocyte protein report (PMID:41557487, read at abstract level because has_pmc_fulltext is False) and 0.00 TPM / 0.1 nTPM adult human brai... |
| `CCDC116` | `ENSG00000161180` | `CTA` | `Other` | `full_text_or_structured_section` | Published human pancreatic islet beta/delta/PP-cell IHC (PMID:23072936) is reviewed at abstract depth where antibody clone, peptide competition, and knockout specificity controls are unverified, and HPA pancreatic endocr... |
| `TRIM49` | `ENSG00000168930` | `CTA` | `Unsafe` | `full_text_or_structured_section` | Confirmed adult human Vital-tier RPE protein expression, essential ULK1-autophagy/photoreceptor-phagocytosis function, and human Mendelian Retinitis Pigmentosa loss-of-function genetics (PMC12631925) directly contraindic... |
| `OR2K2` | `ENSG00000171133` | `Other` | `Unsafe` | `full_text_or_structured_section` | Although genetic KO validation of the two anti-OR2K2 antibodies in human choroid plexus is absent and exact/1-mismatch Unsafe 9-mer overlaps are 10.39%/15.75%, concordant detection by two epitope-distinct (N- and C-termi... |
| `NLRP11` | `ENSG00000179873` | `CTA` | `Other` | `full_text_or_structured_section` | NLRP11 is primate-specific (absent in mice, precluding murine on-target toxicity models), functionally active in human macrophages and B lymphocytes, and transcriptionally/post-translationally induced by type I IFN and T... |
| `OR1G1` | `ENSG00000183024` | `Other` | `Unsafe` | `full_text_or_structured_section` | Commercial anti-OR1G1 antibody NBP1-68970 in PMC11561009 lacked genetic KO validation and single-exon OR RT-PCR requires strict DNase/-RT controls, but concordant -RT-controlled mRNA, ~35 kDa Western blot bands in primar... |
| `OTUD6A` | `ENSG00000189401` | `CTA` | `Other` | `full_text_or_structured_section` | Discordance between low steady-state healthy human bulk/scRNA outside cerebellum (<=2.8 TPM; 8.6% transcript k-mer sharing) and widespread primary reports of functional somatic OTUD6A protein across oral mucosa, airway, ... |
| `OR2J3` | `ENSG00000204701` | `Other` | `Unsafe` | `full_text_or_structured_section` | OR2J3 lacks MS-based neXtProt PE1 peptides due to hydrophobic transmembrane domains (PMID 31046287) and shares high sequence homology with MHC-cluster paralogs OR2J1 and OR2J2 (12.54% exact and 22.26% 1-mismatch Unsafe 9... |

## Artifacts

- [adjudications.csv](adjudications.csv) — full 459-row primary-paper adjudication table with source URLs, reagent/isoform/paralog limitations, and reconsideration criteria.
