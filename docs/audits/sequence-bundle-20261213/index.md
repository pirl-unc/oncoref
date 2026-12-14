# AA21 Sequence Bundle (2026-12-13)

Rebuilt human Ensembl 115 sequence bundle (`oncoref-sequences-1.67.0.zip`, release `reference-aa21-20261213`) upgrading protein sequence identity and translation qualification from strict AA20 to **AA21 (`ACDEFGHIKLMNPQRSTVWYU`)** plus validated MANE non-AUG initiation transcripts (#837).

## Summary

- **Reference:** Human GRCh38 / Ensembl 115 (`openvax:reference:v1:sha256:ba6f6186a301a3ef9217ea0199ec3b851f9da2eb43558b7ba7e0d6fcd9cd85e9`)
- **Alphabet:** `AA21` (retaining selenocysteine `U` while continuing to reject `X`, `B`, `Z`, `J`, `O`, and internal `*`)
- **Translation qualification policy:** `oncoref.translation-qualification.2026-12-13.1` (`186,073` qualified records across `245,535` Ensembl 115 protein records; `+80` newly qualified records covering `89` selenocysteine `U` isoforms and `9` MANE-validated non-AUG start genes without `cds_start_NF`)
- **Transcript selection:** `19,573` selected genes (`+34`: 25 selenoproteins including `DIO1/2/3`, `GPX1/2/3/4/6`, `SELENO*`, `TXNRD1/2/3`, `MSRB1`, `SEPHS2`, plus 9 MANE non-AUG start genes `EIF4G2`, `FNDC5`, `KCTD11`, `MRTFA`, `PRPS1L1`, `TEAD1`, `TEAD3`, `TRPV6`, `WDR26`)
- **Catalog impact:** Zero category or classification changes across all `19,893` human protein groups; all 34 newly qualified loci now carry exact representative sequence SHA-256s and full AA21 9-mer coverage in the `Unsafe` blacklist.
- **Manifest:** [manifest.json](manifest.json)
