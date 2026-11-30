# CTA nomination completeness and adjudication tracking (#638)

`oncoref.cta_nomination_ledger` (also exposed on `oncoref.human`) reconciles
the frozen 25 October 2026 CTA search baseline (**2,540 mapped nominations**, **6,013
queries**, **41,980 gene-paper leads**) and the 29 November 2026 individual
primary-paper adjudication pass across all **459** previously pending non-`Unsafe`
nominations ([audit summary](audits/cta-nomination-adjudications-20261129/index.md))
against current versioned evidence tables (`gene_knowledge`,
`cta_policy.adjudications()`, `ca_only_review`, `tcr_trials`, and `target_selection`)
while enforcing the `#638` completeness rules:

1. **Search completeness, full-text access, individual primary-paper adjudication, and quantitative exclusions remain separate:**
   `nomination_completeness_summary()` reports `search_completeness` (`6,013` queries,
   `0` failed, `1,688` truncated, `160` zero-hit genes with
   `zero_hits_not_safety_evidence=True`), `full_text_access` partitioning all `2,540`
   mapped nominations (`369` genes at `full_text` / `full_text_or_structured_section`,
   `270` at `abstract_only` / `abstract_plus_pinned_annotation`, `28` at
   `functional_literature_review`, `12` at `carried_forward_source_review`, `75` at
   `nomination_and_atlas_only`, and `1,786` at `source_flags_only`), and
   `adjudication_completion` (`754` individually adjudicated genes across `639`
   `adjudicated_primary_literature`, `28` `adjudicated_functional_review`, `75`
   `adjudicated_nomination_and_atlas_only`, and `12` `carried_forward_source_review`,
   plus `1,786` `excluded_by_quantitative_normal_screen` `Unsafe` nominations, `0`
   `unassessed_pending_primary_adjudication`, `non_unsafe_adjudication_complete=True`,
   `issue_638_complete=True`). Clinical TCR-T / ImmTAC benchmark and product regimens
   (`clinical_trial_regimen_ids`, `13` mapped CTA loci) are linked strictly by Ensembl
   `gene_id` rather than gene symbol.
2. **Original, Oct-25 proposed, current versioned, and primary-literature adjudicated memberships stay distinct:**
   `nomination_ledger()` preserves `oct25_category` (`399 CTA / 561 Neither / 1,580
   Unsafe`), `oct25_proposed_category` (`391 CTA / 564 Neither / 1,585 Unsafe`),
   `current_category` (`313 CTA / 30 Cancer Antigen only / 128 Reproductive Antigen only
   / 188 Other / 1,881 Unsafe`), and `adjudicated_proposed_category` (`309 CTA / 30
   Cancer Antigen only / 127 Reproductive Antigen only / 189 Other / 1,885 Unsafe`,
   surfacing `8` primary-paper safety/boundary proposals such as `TRIM49` RPE
   Retinitis Pigmentosa, `NLRP11` macrophage/B-cell inflammasome activity, `OTUD6A`,
   `CCDC116`, `CST8`, and `OR1G1`/`OR2J3`/`OR2K2` without altering frozen release
   receipts on `target-selection.csv.gz`).
3. **Unmapped historical nominations stay outside the 2,540 denominator:**
   `unmapped_nominations()` exposes all `140` unmapped nomination rows (`BAGE`,
   `GAGE2B`–`GAGE8`, `GAGE12I`, `PRY2`, pseudogenes, retired Ensembl IDs, and
   unannotated microarray probesets) with `included_in_mapped_2540=False` and
   `surrogate_paralog_mapping=False`.
4. **Explicit symbol/paralog collision guards:**
   `alias_collisions()` documents concrete collision hazards (`MRP8`: `ABCC11` vs
   `S100A8`, `BAGE` vs `BAGE2`, `GAGE2B` vs `GAGE1`/`GAGE2A`, `CTAG1A`/`CTAG1B` vs
   `CTAG2`, `XAGE1A`/`XAGE1B` vs `XAGE5`, `MAGEA3` vs `MAGEA12`/`TTN`, `ACTL7A` vs
   `ACTL7B`, `HORMAD1` vs `HORMAD2`, `CRES`/`CST8` vs `"CREs"`/`CST3`, and `TRIM49` vs
   `TRIM49B`/`TRIM49C`/`TRIM49D1`–`D2`).

```python
from oncoref import cta_nomination_ledger

summary = cta_nomination_ledger.nomination_completeness_summary()
ledger = cta_nomination_ledger.nomination_ledger(current_category="CTA")
changes = ledger[ledger["adjudicated_change_proposed"]]
unmapped = cta_nomination_ledger.unmapped_nominations()
mrp8_guard = cta_nomination_ledger.alias_collisions("MRP8")
```

Rebuild or verify offline reproducibility with:

```bash
python scripts/build_cta_nomination_ledger.py
python scripts/build_cta_nomination_ledger.py --check
```
