# Additional dog and mouse tumor specimens

We downloaded two public RNA-sequencing studies and matched the expression measurements to their GEO specimen records. Neither series appears in the corresponding released tumor cohort registry. The canine study adds another lymphoma cohort. The mouse study adds primary mammary tumors from four genetically engineered models.

| Study | Material downloaded | Specimens selected for comparison | Data |
| --- | --- | --- | --- |
| Dog lymphoma (GSE112474) | 37 count files, plus sample descriptions and the Ensembl 85 annotation | 7 primary B-cell lymphoma specimens with concordant source and flow-cytometry labels | [Specimens and decisions](dog-specimens.csv) · [CanFam3.1 gene TPM](dog-tpm.csv.gz) |
| Mouse mammary tumors (GSE150928) | RNA measurements for 335 libraries, plus sample descriptions and the authors’ library key | 49 primary tumors from 49 distinct study mouse IDs | [Specimens and decisions](mouse-specimens.csv) · [Author-reported mm9 gene RPKM](mouse-rpkm.csv.gz) |

## Dog lymphoma

The authors report 16 primary lymphoma samples. We selected seven whose tissue description and flow-cytometry field both identify a primary B-cell lymphoma. Nine other primary records have unresolved specimen or subtype information. For example, GSM3070895 is titled B-cell lymphoma and its flow-cytometry field says non-neoplastic reference tissue. The remaining records are controls or cultured cells. The seven retained records have distinct specimen codes. The public metadata do not establish seven independent dogs or rule out animal reuse across studies. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112474) · [Primary study](https://doi.org/10.1038/s41598-018-23207-7).

We converted HTSeq counts to TPM using merged exon lengths from the CanFam3.1 Ensembl 85 annotation named in the count files. All genes with positive counts had a matching length. We compared the resulting measurements with the frozen abundance cutoffs for the 313 released RA-only groups using shared Ensembl IDs and requiring all member genes of each group. One group, ENSCAFG00000005292, exceeded its 25.55 TPM cutoff in all seven specimens, with a peak of 308.44 TPM. Its released category is RA only. Locus reconciliation with release 98, tumor library quality checks and the full policy replay are pending. [All 313 comparisons](dog-ra-expression.csv) · [Canine cohort issue](https://github.com/pirl-unc/oncoref/issues/822).

## Mouse mammary tumors

We selected primary mammary tumors from the study’s genetically engineered models. Of 56 records identified by tissue and model, two had titles describing lung metastases, one had conflicting animal IDs, and four were additional primary specimens from a mouse already represented. We selected one specimen per animal in accession order before examining RNA abundance. The 49 retained tumors comprise 38 PyMT, six Myc, three SV40 T-antigen and two Neu specimens. Grafts, metastases, cell lines and healthy tissues fall outside this subset. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150928).

The published matrix uses mm9 gene symbols and RPKM. The released mouse policy uses GRCm39 protein groups and TPM. Comparison with its 10-fold cutoff requires reference-compatible quantification and sample quality checks. No revised mouse calls have been calculated from this matrix. [Mouse cohort issue](https://github.com/pirl-unc/oncoref/issues/823).

## Reproduce the intake

Run the following from the repository root. The six source files have pinned URLs and SHA-256 digests. The script verifies the inputs, matches source libraries to GEO records, selects specimens and writes both matrices. [Input manifest](inputs.csv).

```sh
python scripts/stage_animal_tumor_cohorts.py --fetch
```
