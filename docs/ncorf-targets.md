# Translated Non-Canonical ORFs (`uORF` / `ncORF`) via `orfdata`

`oncoref.ncorf` connects OncoRef's multi-species antigen screening catalogs to empirically
translated non-canonical open reading frames (`uORF`, `uoORF`, `dORF`, `doORF`, `intORF`,
`lncORF`) managed by [`orfdata`](https://github.com/openvax/orfdata) under OncoRef's
non-canonical ORF screening contract (`oncoref.sequence_bundle.NCORF_TE_CONTRACT_ID`).

## Core Separation & Safety Guarantees

1. **Strict canonical separation:** Non-canonical ORFs never enter canonical Ensembl protein
   equivalence group (`entity_id`) counts in `target_selection`.
2. **Empirical translation proof only:** Every ORF returned by `oncoref.ncorf` comes from a
   Ribo-seq triplet-periodicity and/or FDR-controlled MS/MS catalog in `orfdata` (bundled
   GENCODE Phase 1 7,264-ORF human catalog offline by default, plus optional installed
   catalogs such as `ncorf-mammals-human`, `riborf-human`, `ncorf-mammals-mouse`, and
   `riborf-mouse`).
3. **Explicit species coverage gaps:** `ncorf_catalog_status(species="all")` explicitly marks
   species lacking an `orfdata` catalog (such as domestic dog `9615`) as
   `unavailable_for_species` — absence from a catalog is never evidence of absence.
4. **Somatic ncORF self-proteome peptide screening:** Beyond discovering translated uORFs
   hosted on clean `CTA` transcripts (e.g., `MAGEA2/B`, `VRTN`, `CER1` in bundled GENCODE;
   `PRAME`, `MAGEC2`, `TEX19`, `LYPD4`, `HMGB4`, `MROH2B`, `TFDP3` in `ncorf-mammals-human`),
   `screen_peptides_against_somatic_ncorfs()` indexes exact `k`-mers from empirically
   translated uORFs/dORFs hosted on somatic `Unsafe` or `Other` normal genes to catch
   non-canonical cross-reactivity invisible to canonical CDS peptide subtraction (e.g.,
   `BTN1A1` vs `BTN3A2` dORF `c6norep53`, and `ZNF479`/`ZNF560`/`ZNF679` vs
   `ZNF117`/`ZNF678`/`ZNF83` uORFs).

## Usage

```python
from oncoref import ncorf

# 1. Inspect installed and available orfdata translated ORF catalogs across species
status = ncorf.ncorf_catalog_status(species="all")

# 2. Query translated upstream ORFs (uORF + uoORF) annotated with OncoRef host-gene safety
cta_uorfs = ncorf.uorfs(host_category="CTA", species="human")
magea2_uorfs = ncorf.uorfs("MAGEA2/B", species="human")

# 3. Surface all empirically translated ncORFs hosted on OncoRef CTA transcripts
cta_ncorfs = ncorf.cta_host_ncorfs(species="human", include_ca_and_ra=True)

# 4. Screen canonical CTA/CA-only proteins (or arbitrary peptide lists) against somatic
#    Unsafe/Other translated uORFs/dORFs for exact 9-mer cross-reactivity
hits = ncorf.screen_peptides_against_somatic_ncorfs(species="human", k=9)
```
