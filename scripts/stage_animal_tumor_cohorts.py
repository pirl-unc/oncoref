"""Reproduce the specimen-level intake for GSE112474 and GSE150928."""

import argparse
import csv
import gzip
import hashlib
import re
import tarfile
from collections import defaultdict
from pathlib import Path
from urllib.request import urlretrieve

import numpy as np
import pandas as pd
from build_dog_target_catalog import _counts_to_tpm, _merge_intervals, _project_peg_matrix

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "docs/audits/animal-tumor-intake-20261130"


def sources(cache, fetch):
    for row in pd.read_csv(AUDIT / "inputs.csv").itertuples():
        path = cache / row.accession / row.file
        if not path.is_file() and fetch:
            path.parent.mkdir(parents=True, exist_ok=True)
            partial = path.with_suffix(path.suffix + ".part")
            urlretrieve(row.url, partial)
            if hashlib.sha256(partial.read_bytes()).hexdigest() != row.sha256:
                raise ValueError(f"Download checksum mismatch for {row.file}")
            partial.replace(path)
        if hashlib.sha256(path.read_bytes()).hexdigest() != row.sha256:
            raise ValueError(f"Checksum mismatch for {path}")


def specimens(folder):
    rows = {}
    traits = []
    with gzip.open(folder / f"{folder.name}_series_matrix.txt.gz", "rt") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            if row[0] == "!Sample_characteristics_ch1":
                traits.append(row[1:])
            elif row[0] in {"!Sample_title", "!Sample_geo_accession", "!Sample_source_name_ch1"}:
                rows[row[0][8:]] = row[1:]
    frame = pd.DataFrame(rows).set_index("geo_accession")
    if not frame.index.is_unique:
        raise ValueError("Repeated GEO sample accession")
    for field in traits:
        key = field[0].split(": ", 1)[0]
        frame[key] = [v.removeprefix(key + ": ") for v in field]
    return frame


def dog(folder):
    metadata = specimens(folder)
    metadata["status"] = "cell line or control"
    primary = metadata.source_name_ch1.str.startswith("Primary")
    metadata.loc[primary, "status"] = "unresolved specimen or immunophenotype"
    concordant = (
        primary
        & metadata.source_name_ch1.eq("Primary B-cell lymphoma sample")
        & metadata.classification.eq("Classified by flow cytometry as B cell lymphoma")
    )
    metadata.loc[concordant, "status"] = "staged"
    # GEO does not link specimen codes to unique dogs.
    counts = {}
    with tarfile.open(folder / "GSE112474_RAW.tar") as archive:
        for member in archive.getmembers():
            gsm, _, sample = member.name.partition("_Sample_")
            if gsm not in metadata.index:
                raise ValueError(member.name)
            metadata.loc[gsm, "source_id"] = sample.split(".Canis_")[0]
            if metadata.loc[gsm, "status"] == "staged":
                with gzip.open(archive.extractfile(member), "rt") as f:
                    values = pd.read_csv(f, sep="\t", index_col=0, header=None)[1]
                counts[gsm] = values[~values.index.str.startswith("__")]
    counts = pd.DataFrame(counts)
    if not counts.index.is_unique or counts.isna().any().any() or (counts < 0).any().any():
        raise ValueError("Unexpected HTSeq count matrix")
    exons = defaultdict(list)
    with gzip.open(folder / "Canis_familiaris.CanFam3.1.85.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            _, _, feature, start, end, _, _, _, attrs = line.rstrip().split("\t")
            if feature == "exon":
                gene = re.search(r'gene_id "([^"]+)"', attrs)[1]
                exons[gene].append((int(start), int(end)))
    lengths = pd.Series(
        {g: sum(b - a + 1 for a, b in _merge_intervals(x)) for g, x in exons.items()}
    )
    if (counts.loc[~counts.index.isin(lengths.index)].sum() > 0).any():
        raise ValueError("Expressed genes lack exon lengths")
    tpm = _counts_to_tpm(counts, lengths)
    if not np.allclose(tpm.sum(), 1e6):
        raise ValueError("Invalid library totals")
    tpm.index.name = "canfam31_ensembl85_gene_id"
    return metadata, tpm


def mouse(folder):
    metadata = specimens(folder)
    mapping = pd.read_csv(folder / "GSE150928_metomic.RNASeq335sample_ids.txt.gz", sep="\t")
    mapping["library"] = mapping.bam_file_name.str.replace(
        r"(?:_accepted_hits\.RG)?\.bam$", "", regex=True
    )
    lookup = mapping.set_index("library")["sample.id"]
    if not lookup.index.is_unique or not lookup.is_unique:
        raise ValueError("Ambiguous mouse library identifier")
    metadata["source_id"] = metadata.title.str.extract(r"\(([^()]*)\)$", expand=False).map(lookup)
    metadata["status"] = "outside primary GEMM tumor subset"
    primary = metadata.model.eq("GEMM") & metadata.source_name_ch1.str.lower().isin(
        ["primary mammary tumor", "primay mammary tumor"]
    )
    metadata.loc[primary, "status"] = "staged"
    metadata.loc[primary & metadata.title.str.contains("lung met", case=False), "status"] = (
        "conflicting tumor site"
    )
    mouse_id = metadata.source_id.str.extract(r"(?:_ms|_)([0-9]+(?:CH)?)$", expand=False)
    metadata.loc[primary, "animal_id"] = mouse_id[primary]
    # One BAM label transposes digits relative to the matrix sample ID.
    conflict = primary & metadata.source_id.eq("BL6N_PyMT_GEMM_PT_ms9783")
    metadata.loc[conflict, "status"] = "animal ID differs between BAM and matrix"
    selected = metadata[metadata.status.eq("staged")]
    if selected.source_id.isna().any() or selected.animal_id.isna().any():
        raise ValueError("Unmapped primary tumor")
    # Select one specimen per study animal in accession order, before examining expression.
    repeat = selected.sort_index().duplicated(["mouse strain", "oncogenic driver", "animal_id"])
    metadata.loc[repeat[repeat].index, "status"] = "second specimen from same mouse"
    selected = metadata[metadata.status.eq("staged")]
    mat = pd.read_csv(
        folder / "GSE150928_metomic.RNASeq335Final.anno_rpkm.txt.gz",
        sep="\t",
        index_col=0,
        usecols=["SYMBOL", *selected.source_id],
    )
    if not mat.index.is_unique or mat.isna().any().any() or (mat < 0).any().any():
        raise ValueError("Unexpected RPKM matrix")
    mat = mat.loc[:, selected.source_id]
    mat.columns = selected.index
    mat.index.name = "mm9_source_symbol"
    return metadata, mat


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=ROOT / "tmp/cohort-intake")
    parser.add_argument("--output", type=Path, default=AUDIT)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    sources(args.cache, args.fetch)
    args.output.mkdir(parents=True, exist_ok=True)
    for species, accession, load, unit in [
        ("dog", "GSE112474", dog, "tpm"),
        ("mouse", "GSE150928", mouse, "rpkm"),
    ]:
        active = pd.read_csv(ROOT / f"oncoref/data/species/{species}/tumor-cohorts.csv")
        if active.source_accession.str.contains(accession, regex=False).any():
            raise ValueError(f"{accession} already exists in released cohorts")
        metadata, matrix = load(args.cache / accession)
        selected = metadata.index[metadata.status.eq("staged")]
        if set(matrix.columns) != set(selected) or not matrix.columns.is_unique:
            raise ValueError("Specimens and measurements disagree")
        if species == "dog":
            catalog = pd.read_csv(ROOT / "oncoref/data/dog-target-selection.csv.gz")
            ra = catalog.loc[catalog.category.eq("Reproductive Antigen only")]
            peaks = _project_peg_matrix(matrix, ra)
            audit = ra.set_index("entity_id")[
                ["protein_group_label", "single_tumor_threshold_tpm"]
            ].copy()
            audit["measured_specimens"] = peaks.notna().sum(axis=1)
            audit["peak_tpm"] = peaks.max(axis=1)
            audit["specimens_at_cutoff"] = (
                peaks.ge(audit.single_tumor_threshold_tpm, axis=0)
                .sum(axis=1)
                .where(audit.measured_specimens.gt(0))
                .astype("Int64")
            )
            audit.to_csv(args.output / "dog-ra-expression.csv")
        metadata.to_csv(args.output / f"{species}-specimens.csv")
        matrix.to_csv(
            args.output / f"{species}-{unit}.csv.gz", compression={"method": "gzip", "mtime": 0}
        )
        print(species, matrix.shape, metadata.status.value_counts().to_dict())


if __name__ == "__main__":
    main()
