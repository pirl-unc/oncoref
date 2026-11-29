#!/usr/bin/env python3
"""Extract and summarize published per-sample coding mutation rates from Lawrence et al. 2013 Table S2.

Download SOURCE_URL separately, then pass --workbook PATH. Uses a pure-stdlib OLE2/BIFF8
reader so neither xlrd nor python-calamine is required. No network I/O.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import struct
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median

SOURCE_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fnature12213/"
    "MediaObjects/41586_2013_BFnature12213_MOESM256_ESM.xls"
)
SOURCE_SHA256 = "b9ee85b01a6ce3e8ba04c549ddf677493af4bc2fb41c0a12c02864a4e0607c9d"
FIELDS = (
    "sample_name",
    "tumor_type",
    "datatype",
    "n_coding_mutations",
    "coding_mutation_rate_per_bp",
    "coding_mut_mb",
    "source_row",
)
CURATED_CODE_MAP = {
    "BLCA": "Bladder",
    "BRCA": "Breast",
    "CESC": "Cervical",
    "CLL": "Chronic lymphocytic leukemia",
    "DLBC": "Diffuse large B-cell lymphoma",
    "ESCA": "Esophageal adenocarcinoma",
    "GBM": "Glioblastoma multiforme",
    "HNSC": "Head and neck",
    "KIRC": "Kidney clear cell",
    "LAML": "Acute myeloid leukemia",
    "LGG": "Low-grade glioma",
    "LUAD": "Lung adenocarcinoma",
    "LUSC": "Lung squamous cell carcinoma",
    "MBL": "Medulloblastoma",
    "MM": "Multiple myeloma",
    "OV": "Ovarian",
    "PRAD": "Prostate",
    "RT": "Rhabdoid tumor",
    "SKCM": "Melanoma",
}


def _read_ole2_workbook_stream(data: bytes) -> bytes:
    if data[:8] != b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1":
        raise ValueError("Not an OLE2 .xls workbook")
    sec_size = 1 << struct.unpack_from("<H", data, 30)[0]
    num_fat_secs = struct.unpack_from("<I", data, 44)[0]
    dir_first_sec = struct.unpack_from("<I", data, 48)[0]
    mini_cutoff = struct.unpack_from("<I", data, 56)[0]
    difat_first_sec = struct.unpack_from("<I", data, 68)[0]
    num_difat_secs = struct.unpack_from("<I", data, 72)[0]

    difat = list(struct.unpack_from("<109I", data, 76))
    cur = difat_first_sec
    for _ in range(num_difat_secs):
        if cur >= 0xFFFFFFFE:
            break
        entries = struct.unpack_from(f"<{sec_size // 4}I", data, 512 + cur * sec_size)
        difat.extend(entries[:-1])
        cur = entries[-1]
    difat = [s for s in difat if s < 0xFFFFFFFE][:num_fat_secs]

    fat: list[int] = []
    for s in difat:
        fat.extend(struct.unpack_from(f"<{sec_size // 4}I", data, 512 + s * sec_size))

    def read_chain(start_sec: int, size: int | None = None) -> bytes:
        chunks = []
        s = start_sec
        seen = set()
        while s < 0xFFFFFFFE and s not in seen:
            seen.add(s)
            chunks.append(data[512 + s * sec_size : 512 + (s + 1) * sec_size])
            s = fat[s]
        blob = b"".join(chunks)
        return blob[:size] if size is not None else blob

    dir_bytes = read_chain(dir_first_sec)
    for i in range(0, len(dir_bytes), 128):
        entry = dir_bytes[i : i + 128]
        name_len = struct.unpack_from("<H", entry, 64)[0]
        if name_len <= 2:
            continue
        name = entry[: name_len - 2].decode("utf-16le", errors="ignore")
        if entry[66] == 2 and name.lower() in {"workbook", "book"}:
            start_sec, stream_size = struct.unpack_from("<II", entry, 116)
            if stream_size < mini_cutoff:
                raise ValueError("Unexpected mini-stream workbook")
            return read_chain(start_sec, stream_size)
    raise ValueError("Workbook stream not found")


def _parse_biff8_sheet(wb_bytes: bytes, target_sheet: str) -> dict[tuple[int, int], object]:
    pos = 0
    raw_records: list[tuple[int, int, list[bytes]]] = []
    while pos + 4 <= len(wb_bytes):
        rec_id, rec_len = struct.unpack_from("<HH", wb_bytes, pos)
        rec_pos = pos
        pos += 4
        chunk = wb_bytes[pos : pos + rec_len]
        pos += rec_len
        if rec_id == 0x003C and raw_records:
            raw_records[-1][2].append(chunk)
        else:
            raw_records.append((rec_id, rec_pos, [chunk]))

    sst: list[str] = []
    sheet_defs: dict[int, str] = {}

    def read_unicode(chunks: list[bytes], c_idx: int, c_off: int, char_count: int):
        flags = chunks[c_idx][c_off]
        c_off += 1
        is_utf16 = bool(flags & 0x01)
        has_rich = bool(flags & 0x08)
        has_ext = bool(flags & 0x04)

        def read_across(count: int) -> bytes:
            nonlocal c_idx, c_off
            out = bytearray()
            while len(out) < count:
                avail = len(chunks[c_idx]) - c_off
                if avail <= 0:
                    c_idx += 1
                    c_off = 0
                    continue
                take = min(count - len(out), avail)
                out.extend(chunks[c_idx][c_off : c_off + take])
                c_off += take
            return bytes(out)

        rich_runs = struct.unpack("<H", read_across(2))[0] if has_rich else 0
        ext_len = struct.unpack("<I", read_across(4))[0] if has_ext else 0
        chars: list[str] = []
        rem = char_count
        while rem > 0:
            if c_off >= len(chunks[c_idx]):
                c_idx += 1
                is_utf16 = bool(chunks[c_idx][0] & 0x01)
                c_off = 1
            avail = len(chunks[c_idx]) - c_off
            if is_utf16:
                take = min(rem, avail // 2)
                chars.append(chunks[c_idx][c_off : c_off + take * 2].decode("utf-16le", "replace"))
                c_off += take * 2
            else:
                take = min(rem, avail)
                chars.append(chunks[c_idx][c_off : c_off + take].decode("latin1", "replace"))
                c_off += take
            rem -= take
        if rich_runs:
            read_across(4 * rich_runs)
        if ext_len:
            read_across(ext_len)
        return "".join(chars), c_idx, c_off

    for rec_id, _, chunks in raw_records:
        if rec_id == 0x0085:
            b = chunks[0]
            bof_pos = struct.unpack_from("<I", b, 0)[0]
            nlen, flags = b[6], b[7]
            sname = (
                b[8 : 8 + nlen * 2].decode("utf-16le", "replace")
                if flags & 1
                else b[8 : 8 + nlen].decode("latin1", "replace")
            )
            sheet_defs[bof_pos] = sname
        elif rec_id == 0x00FC:
            unique_strings = struct.unpack_from("<I", chunks[0], 4)[0]
            c_idx, c_off = 0, 8
            for _ in range(unique_strings):
                if c_off >= len(chunks[c_idx]):
                    c_idx += 1
                    c_off = 0
                char_count = struct.unpack_from("<H", chunks[c_idx], c_off)[0]
                c_off += 2
                if c_off >= len(chunks[c_idx]):
                    c_idx += 1
                    c_off = 0
                s_val, c_idx, c_off = read_unicode(chunks, c_idx, c_off, char_count)
                sst.append(s_val)

    def decode_rk(rk: int) -> float | int:
        if rk & 0x02:
            val: float | int = rk >> 2
            if rk & 0x80000000:
                val -= 1 << 30
        else:
            val = struct.unpack("<d", struct.pack("<Q", (rk & 0xFFFFFFFC) << 32))[0]
        return val / 100.0 if (rk & 0x01) else val

    cells: dict[tuple[int, int], object] = {}
    active = False
    for rec_id, rec_pos, chunks in raw_records:
        b = chunks[0]
        if rec_id == 0x0809:
            active = sheet_defs.get(rec_pos) == target_sheet
        elif rec_id == 0x000A:
            active = False
        elif active:
            if rec_id == 0x00FD:
                r, c, _, idx = struct.unpack_from("<HHHI", b, 0)
                cells[(r, c)] = sst[idx]
            elif rec_id == 0x0203:
                r, c, _, val = struct.unpack_from("<HHHd", b, 0)
                cells[(r, c)] = val
            elif rec_id == 0x027E:
                r, c, _, rk = struct.unpack_from("<HHHI", b, 0)
                cells[(r, c)] = decode_rk(rk)
            elif rec_id == 0x00BD:
                r, first_c = struct.unpack_from("<HH", b, 0)
                last_c = struct.unpack_from("<H", b, len(b) - 2)[0]
                off = 4
                for c in range(first_c, last_c + 1):
                    _, rk = struct.unpack_from("<HI", b, off)
                    cells[(r, c)] = decode_rk(rk)
                    off += 6
    if not cells:
        raise ValueError(f"Sheet {target_sheet!r} not found or empty")
    return cells


def extract(workbook: Path) -> list[dict[str, object]]:
    raw = Path(workbook).read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("Workbook hash differs from the reviewed Lawrence 2013 source")
    cells = _parse_biff8_sheet(_read_ole2_workbook_stream(raw), "Table S2")
    expected = [
        "tumor_type",
        "name",
        "datatype",
        "n_coding_mutations",
        "coding_mutation_rate",
    ]
    if [cells.get((0, c)) for c in range(5)] != expected:
        raise ValueError("Unexpected Table S2 column headers")
    max_r = max(r for r, _ in cells)
    rows = []
    for r in range(1, max_r + 1):
        ttype = str(cells.get((r, 0), "")).strip()
        name = str(cells.get((r, 1), "")).strip()
        dtype = str(cells.get((r, 2), "")).strip()
        n_mut = float(cells[(r, 3)])
        rate_bp = float(cells[(r, 4)])
        if not ttype or not name or dtype not in {"exome", "genome"}:
            raise ValueError(f"Invalid metadata at Table S2 row {r + 1}")
        if not math.isfinite(rate_bp) or rate_bp < 0:
            raise ValueError(f"Invalid coding_mutation_rate at Table S2 row {r + 1}")
        rows.append(
            dict(
                zip(
                    FIELDS,
                    (
                        name,
                        ttype,
                        dtype,
                        round(n_mut),
                        rate_bp,
                        round(rate_bp * 1e6, 9),
                        r + 1,
                    ),
                )
            )
        )
    if len(rows) != 3083 or len({r["sample_name"] for r in rows}) != 3083:
        raise ValueError("Expected 3,083 unique tumor-normal pairs in Table S2")
    return rows


def summarize(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    if len({str(r["sample_name"]) for r in rows}) != len(rows):
        raise ValueError("Duplicate sample_name entries")
    by_type: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        by_type[str(row["tumor_type"])].append(row)
    code_by_type = {v: k for k, v in CURATED_CODE_MAP.items()}
    summaries = []
    for ttype in sorted(by_type):
        items = by_type[ttype]
        rates = [float(r["coding_mut_mb"]) for r in items]
        if not rates or any(not math.isfinite(v) or v < 0 for v in rates):
            raise ValueError(f"Invalid rates for {ttype}")
        dtypes = Counter(str(r["datatype"]) for r in items)
        summaries.append(
            {
                "tumor_type": ttype,
                "cancer_code": code_by_type.get(ttype),
                "n": len(rates),
                "n_exome": dtypes.get("exome", 0),
                "n_genome": dtypes.get("genome", 0),
                "median_mut_mb": median(rates),
                "mean_mut_mb": mean(rates),
                "rounded_median_mut_mb": round(median(rates), 2),
                "rounded_mean_mut_mb": round(mean(rates), 2),
                "min_mut_mb": min(rates),
                "max_mut_mb": max(rates),
                "first_row": min(int(r["source_row"]) for r in items),
                "last_row": max(int(r["source_row"]) for r in items),
            }
        )
    return summaries


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    rows = extract(args.workbook)
    summaries = summarize(rows)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    with (args.output_dir / "tmb-lawrence2013-sample-rates.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    result = {
        "reference": "PMID:23770567",
        "source_url": SOURCE_URL,
        "sha256": SOURCE_SHA256,
        "source_locator": "Supplementary Tables (MOESM256_ESM.xls); Table S2!A2:E3084; coding_mutation_rate * 1e6",
        "method": (
            "Summarize published per-sample coding_mutation_rate * 1e6 (somatic coding base "
            "substitutions divided by 30 Mb nominal covered coding sequence) across all 3,083 "
            "unique tumor-normal pairs (2,957 WES, 126 WGS) in 27 tumor types."
        ),
        "limitations": (
            "Table S2 coding_mutation_rate counts coding base substitutions (synonymous and "
            "nonsynonymous, sum 485,390) divided by a uniform 30 Mb coding denominator; Figure 1's "
            "sample-specific MutSigCV covered-exome denominators (such as the prose 0.37/Mb AML "
            "figure) are not exported per sample. UCEC is absent from the 27 cohorts, Colorectal "
            "is not split into COAD/READ, and Esophageal adenocarcinoma excludes ESCC."
        ),
        "results": summaries,
    }
    (args.output_dir / "tmb-lawrence2013-recomputed.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
