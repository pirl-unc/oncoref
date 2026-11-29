# CTA nomination completeness and adjudication tracking (#638)

`oncoref.cta_nomination_ledger` (also exposed on `oncoref.human`) reconciles
the frozen 25 October 2026 CTA search baseline (**2,540 mapped nominations**, **6,013
queries**, **41,980 gene-paper leads**) against current versioned evidence tables
(`gene_knowledge`, `cta_policy.adjudications()`, `ca_only_review`, `tcr_trials`, and
`target_selection`) while enforcing the five `#638` completeness rules:

1. **Search completeness, full-text access, and primary adjudication remain separate:**
   `nomination_completeness_summary()` reports `search_completeness` (`6,013` queries,
   `0` failed, `1,688` truncated, `160` zero-hit genes with
   `zero_hits_not_safety_evidence=True`), `full_text_access` (`full_text` /
   `full_text_or_structured_section` vs `abstract_only` vs `source_flags_only`), and
   `adjudication_completion` (`295` individually adjudicated vs `1,786` quantitative
   `Unsafe` exclusions and `459` non-`Unsafe` nominations still awaiting individual
   primary-paper adjudication, keeping `issue_638_complete=False`).
2. **Original, proposed, and current versioned memberships stay distinct:**
   `nomination_ledger()` preserves `oct25_category` (`399 CTA / 561 Neither / 1,580
   Unsafe`), `oct25_proposed_category` (`391 CTA / 564 Neither / 1,585 Unsafe`), and
   `current_category` (`313 CTA / 30 Cancer Antigen only / 128 Reproductive Antigen only
   / 188 Other / 1,881 Unsafe`) side by side on all `2,540` rows.
3. **Unmapped historical nominations stay outside the 2,540 denominator:**
   `unmapped_nominations()` exposes all `140` unmapped nomination rows (`BAGE`,
   `GAGE2B`–`GAGE8`, `GAGE12I`, `PRY2`, pseudogenes, retired Ensembl IDs, and
   unannotated microarray probesets) with `included_in_mapped_2540=False` and
   `surrogate_paralog_mapping=False`.
4. **Explicit symbol/paralog collision guards:**
   `alias_collisions()` documents concrete collision hazards (`MRP8`: `ABCC11` vs
   `S100A8`, `BAGE` vs `BAGE2`, `GAGE2B` vs `GAGE1`/`GAGE2A`, `CTAG1A`/`CTAG1B` vs
   `CTAG2`, `XAGE1A`/`XAGE1B` vs `XAGE5`, `MAGEA3` vs `MAGEA12`/`TTN`, `ACTL7A` vs
   `ACTL7B`, and `HORMAD1` vs `HORMAD2`).

```python
from oncoref import cta_nomination_ledger

summary = cta_nomination_ledger.nomination_completeness_summary()
ledger = cta_nomination_ledger.nomination_ledger(
    adjudication_status="unassessed_pending_primary_adjudication",
    current_category="CTA",
)
unmapped = cta_nomination_ledger.unmapped_nominations()
mrp8_guard = cta_nomination_ledger.alias_collisions("MRP8")
```

Rebuild or verify offline reproducibility with:

```bash
python scripts/build_cta_nomination_ledger.py
python scripts/build_cta_nomination_ledger.py --check
```
