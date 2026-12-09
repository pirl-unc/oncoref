# Licensed under the Apache License, Version 2.0.
"""Unit and packaged-catalog tests for the human malignant cancer cell-line purity panel."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from oncoref import antigens, human, human_cell_lines


def test_human_cell_lines_builder_filters_nonmalignant_qc_and_sums_pegs(tmp_path: Path) -> None:
    """Synthetic fixture verifies malignant filtering, OR gDNA QC, and canonical PEG summing."""
    model_csv = tmp_path / "Model.csv"
    pd.DataFrame(
        [
            {
                "ModelID": "ACH-000001",
                "CellLineName": "SK-MEL-37",
                "StrippedCellLineName": "SKMEL37",
                "OncotreeLineage": "Skin",
                "OncotreePrimaryDisease": "Melanoma",
                "OncotreeCode": "MEL",
                "Sex": "Male",
                "RRID": "CVCL_3878",
                "PrimaryOrMetastasis": "Metastatic",
            },
            {
                "ModelID": "ACH-000002",
                "CellLineName": "BAD-GDNA-LINE",
                "StrippedCellLineName": "BADGDNALINE",
                "OncotreeLineage": "Lung",
                "OncotreePrimaryDisease": "Non-Small Cell Lung Cancer",
                "OncotreeCode": "NSCLC",
                "Sex": "Female",
                "RRID": "CVCL_0002",
                "PrimaryOrMetastasis": "Primary",
            },
            {
                "ModelID": "ACH-000003",
                "CellLineName": "BJ",
                "StrippedCellLineName": "BJ",
                "OncotreeLineage": "Normal",
                "OncotreePrimaryDisease": "Non-Cancerous",
                "OncotreeCode": "NORMAL",
                "Sex": "Male",
                "RRID": "CVCL_3653",
                "PrimaryOrMetastasis": "",
            },
            {
                "ModelID": "ACH-000004",
                "CellLineName": "MCF-10A",
                "StrippedCellLineName": "MCF10A",
                "OncotreeLineage": "Breast",
                "OncotreePrimaryDisease": "Immortalized Breast Epithelial",
                "OncotreeCode": "BREAST",
                "Sex": "Female",
                "RRID": "CVCL_0598",
                "PrimaryOrMetastasis": "",
            },
        ]
    ).to_csv(model_csv, index=False)

    # 2-gene PEG (CTAG1A + CTAG1B -> NY-ESO-1) plus 10 OR genes to test <=2.5% gDNA QC
    rows: list[dict[str, object]] = []
    for cl_name, ctag1a, ctag1b, or_hi in [
        ("SK-MEL-37 [Human melanoma]", 40.0, 60.0, 0),
        ("BAD-GDNA-LINE", 200.0, 200.0, 2),  # 2/10 = 20% OR >=5 TPM -> fails gDNA QC
        ("BJ [Human fibroblast]", 500.0, 500.0, 0),  # Normal -> excluded
        ("MCF-10A", 500.0, 500.0, 0),  # Immortalized -> excluded
    ]:
        rows.append(
            {"Gene": "ENSG00000268651", "Gene name": "CTAG1A", "Cell line": cl_name, "TPM": ctag1a}
        )
        rows.append(
            {"Gene": "ENSG00000184033", "Gene name": "CTAG1B", "Cell line": cl_name, "TPM": ctag1b}
        )
        for i in range(10):
            rows.append(
                {
                    "Gene": f"ENSG0000999{i:04d}",
                    "Gene name": f"OR1A{i + 1}",
                    "Cell line": cl_name,
                    "TPM": 10.0 if i < or_hi else 0.0,
                }
            )
    hpa_tsv = tmp_path / "rna_celline.tsv"
    pd.DataFrame(rows).to_csv(hpa_tsv, sep="\t", index=False)

    ts = pd.DataFrame(
        [
            {
                "entity_id": "PEG:nyeso1",
                "member_gene_ids": json.dumps(["ENSG00000184033", "ENSG00000268651"]),
                "single_tumor_threshold_tpm": 10.0,
            }
        ]
    )

    reg, summ = human_cell_lines.build_human_cell_line_artifacts(
        ts, hpa_tsv_path=hpa_tsv, depmap_model_path=model_csv
    )
    assert reg["model_id"].tolist() == ["SK-MEL-37"]
    assert reg.iloc[0]["cancer_code"] == "MEL"
    assert reg.iloc[0]["or_share_ge5"] == pytest.approx(0.0)
    # Canonical PEG summing: 40 + 60 = 100 TPM (excludes BAD-GDNA-LINE, BJ, MCF-10A)
    assert summ.loc["PEG:nyeso1", "cell_line_max_tpm"] == pytest.approx(100.0)
    assert summ.loc["PEG:nyeso1", "cell_line_top_model"] == "SK-MEL-37"
    assert summ.loc["PEG:nyeso1", "qualifying_cell_lines"] == "SK-MEL-37"


def test_packaged_human_cell_lines_parity_and_purity() -> None:
    """Packaged human cell-line registry provides full 3-species parity and CTA purity signal."""
    cl = human.cell_lines()
    assert len(cl) >= 1000
    assert set(human_cell_lines.CELL_LINE_REGISTRY_COLUMNS) <= set(cl.columns)
    assert (
        pd.to_numeric(cl["or_share_ge5"], errors="coerce") <= human_cell_lines.MAX_OR_SHARE_GE5
    ).all()

    # Non-cancerous / normal immortalized lines must never enter the malignant panel
    forbidden = {"BJ", "HaCaT", "HEK293", "HUVEC/TERT2", "MCF-10A", "RPTEC/TERT1", "hTERT-RPE1"}
    assert not (forbidden & set(cl["model_id"].astype(str)))

    summary = antigens.summary().set_index("species")
    assert int(summary.loc["human", "cell_lines"]) == len(cl)

    ts = human.target_selection()
    by_lbl = ts.set_index("protein_group_label")
    for canonical_cta in ("MAGEA4", "PRAME", "NY-ESO-1", "CTAG2"):
        row = by_lbl.loc[canonical_cta]
        assert float(row["cell_line_max_tpm"]) >= 10.0
        assert str(row["cell_line_top_model"]).strip() != ""
        assert str(row["qualifying_cell_lines"]).strip() != ""
