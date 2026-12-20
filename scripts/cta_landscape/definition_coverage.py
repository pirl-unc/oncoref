"""Matched human RNA coverage and species-specific tumor support for the antigen paper."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from oncoref import canine, mouse


def definition_panels(catalog):
    """Return membership flags indexed by protein group, independent of tumor rank."""
    rows = catalog.set_index("entity_id")
    if not rows.index.is_unique:
        raise ValueError("Duplicate protein groups in the human catalog")
    nominated = rows.published_nomination.astype(bool)
    cta = rows.is_cta.astype(bool)
    compartments = rows.reproductive_qualifying_compartments.fillna("").str.split(
        " | ", regex=False
    )
    return pd.DataFrame(
        {
            "published": nominated,
            "published_after_exclusions": nominated & rows.category.ne("Unsafe"),
            "retained": nominated & cta,
            "additional": ~nominated & cta,
            "all_ctas": cta,
            "testis_supported": cta & compartments.map(lambda parts: "testis" in parts),
            "repeated": cta & rows.tumor_support.eq("replicated"),
            "two_patients": cta & rows.independent_patients_at_tenfold.ge(2),
        }
    )


def paired_coverage(catalog, matrix, cohorts, cutoffs):
    """Count each specimen once in the pooled comparison, even for nested cancer codes.

    Sum member loci before applying the within-specimen threshold. Unmeasured groups
    never contribute hits. Report their absence separately from low expression.
    """
    panels = definition_panels(catalog)
    panels = panels.loc[panels.any(axis=1)]
    selected = catalog.set_index("entity_id").loc[panels.index]
    loci = selected.member_gene_ids.map(json.loads).explode()
    samples = matrix.columns
    if (
        not loci.is_unique
        or not matrix.index.is_unique
        or not samples.is_unique
        or not cutoffs.index.is_unique
        or set(samples) != set(cutoffs.index)
        or not cohorts
        or "ALL" in cohorts
        or set(samples) != set().union(*cohorts.values())
        or any(not names or len(names) != len(set(names)) for names in cohorts.values())
    ):
        raise ValueError("Invalid protein group, cohort or sample identifiers")
    measured = matrix.loc[loci].copy()
    measured.index = loci.index
    summed = measured.groupby(level=0, sort=False).sum(min_count=1)
    counts, contributions = [], []
    for percentile in ("p90", "p95"):
        threshold = cutoffs.loc[samples, percentile]
        if not (np.isfinite(threshold) & threshold.gt(0)).all():
            raise ValueError(f"Missing or invalid {percentile} threshold")
        hits = summed.ge(threshold, axis="columns")
        covered = pd.DataFrame({key: hits.loc[keep].any() for key, keep in panels.items()})
        available = pd.DataFrame(
            {key: summed.loc[panels[key]].notna().sum() for key in ("published", "all_ctas")}
        )
        for code, columns in {"ALL": list(samples), **cohorts}.items():
            block = covered.loc[columns]
            gained = block.index[block.all_ctas & ~block.retained]
            counts.append(
                dict(
                    cancer_code=code,
                    cutoff=percentile,
                    specimens=len(block),
                    **block.sum().to_dict(),
                    gained=len(gained),
                    beyond_testis=int((block.all_ctas & ~block.testis_supported).sum()),
                    **{
                        f"{key}_measured_min": int(v)
                        for key, v in available.loc[columns].min().items()
                    },
                    **{
                        f"{key}_measured_max": int(v)
                        for key, v in available.loc[columns].max().items()
                    },
                )
            )
            for eid, n in hits.loc[panels.additional, gained].sum(axis=1).items():
                if n:
                    contributions.append(
                        {
                            "cancer_code": code,
                            "cutoff": percentile,
                            "entity_id": eid,
                            "protein": selected.at[eid, "protein_group_label"],
                            "specimens": int(n),
                        }
                    )
    return pd.DataFrame(counts), pd.DataFrame(contributions)


def model_support(observations, catalog, cohorts):
    """Tabulate threshold crossings in tumor specimens, without pooling cell lines."""
    ctas = catalog.loc[catalog.is_cta].set_index("entity_id")
    codes = cohorts.set_index("cancer_code")
    if not ctas.index.is_unique or not codes.index.is_unique:
        raise ValueError("Duplicate group or cohort identifier")
    obs = observations.loc[observations.entity_id.isin(ctas.index)]
    if (
        not obs.qc_pass.all()
        or not obs.unit.eq("TPM").all()
        or not obs.cancer_code.isin(codes.index).all()
        or obs.duplicated(["entity_id", "cancer_code", "sample_id"]).any()
    ):
        raise ValueError("Unexpected tumor unit, cohort, QC failure or duplicate specimen")
    passed = obs.loc[obs.value.ge(obs.entity_id.map(ctas.single_tumor_threshold_tpm))]
    counts = pd.crosstab(passed.entity_id, passed.cancer_code).reindex(
        index=ctas.index, columns=codes.index, fill_value=0
    )
    if not np.allclose(
        passed.groupby("entity_id").value.max().reindex(ctas.index), ctas.tumor_max_tpm
    ):
        raise ValueError("Tumor peaks disagree with the catalog")
    return (
        ctas[["protein_group_label", "tumor_activation_mode", "single_tumor_threshold_tpm"]]
        .join(counts)
        .sort_index()
        .reset_index()
    )


def check_support(matrix, catalog, cohorts):
    """Reconcile both marginal counts and each peak cohort with the published catalog."""
    ctas = catalog.loc[catalog.is_cta].set_index("entity_id")
    sizes = cohorts.set_index("cancer_code").n_samples
    data = matrix.set_index("entity_id")
    if not data.index.is_unique or set(data.index) != set(ctas.index):
        raise ValueError("Missing or extra candidate in the tumor support matrix")
    counts = data.loc[ctas.index, sizes.index]
    if (
        not counts.ge(0).all().all()
        or not counts.mod(1).eq(0).all().all()
        or counts.gt(sizes, axis=1).any().any()
        or not counts.sum(axis=1).eq(ctas.samples_at_tenfold).all()
        or not counts.gt(0).sum(axis=1).eq(ctas.cancer_types_at_tenfold).all()
        or not all(counts.at[eid, code] for eid, code in ctas.tumor_top_cancer_code.items())
        or not data.loc[ctas.index, "protein_group_label"].eq(ctas.protein_group_label).all()
        or not np.allclose(
            data.loc[ctas.index, "single_tumor_threshold_tpm"], ctas.single_tumor_threshold_tpm
        )
    ):
        raise ValueError("Cohort support disagrees with the antigen catalog")


def mouse_observations(targets):
    """Use the catalog builder's reference, identifier crosswalks and tumor QC."""
    import build_mouse_target_catalog as builder

    _, groups, _, lengths, symbols, risk, _ = builder.load_ensembl115_mouse_reference(
        builder.DEFAULT_ENS_DIR
    )
    _, entrez, synonyms = builder.build_mgi_crosswalks(
        builder.DEFAULT_INPUT_DIR, set(symbols), symbols
    )
    return builder.load_mouse_tumor_cohorts(
        builder.DEFAULT_INPUT_DIR,
        builder.DEFAULT_EXTRA_DIR,
        groups,
        lengths,
        symbols,
        entrez,
        synonyms,
        set(risk.loc[risk.mapping_risk.astype(bool), "gene_id"]),
        set(targets.loc[targets.unsafe, "entity_id"]),
        intake_dir=builder.DEFAULT_INTAKE_DIR,
    )[0]


def dog_observations(targets):
    """Preserve the canine builder's somatic antisense and mapping-risk masks."""
    import build_dog_target_catalog as builder

    dog_in = builder.DEFAULT_SCRATCH_DIR / "dog_inputs"
    _, groups, _, lengths, symbols, olfactory, single_exon, risk, _, _ = (
        builder.load_ensembl98_dog_reference(dog_in)
    )
    masked = set(risk.loc[risk.mapping_risk.astype(bool), "gene_id"])
    for row in targets.loc[
        targets.is_cta & targets.unsafe_sequence_overlap_pct.ge(50)
    ].itertuples():
        members = set(json.loads(row.member_gene_ids))
        if members <= single_exon:
            masked.update(members)
    return builder.load_dog_tumor_cohorts(
        dog_in,
        builder.DEFAULT_EXTRA_DIR,
        groups,
        lengths,
        symbols,
        olfactory,
        masked,
        set(targets.loc[targets.unsafe, "entity_id"]),
    )[0]


def cohort_tables(directory, human_catalog, dog_catalog, mouse_catalog, *, refresh=False):
    """Rebuild aggregate evidence from the original inputs or verify the frozen summaries."""
    species = {
        "mouse": (mouse, mouse_catalog, mouse_observations),
        "dog": (canine, dog_catalog, dog_observations),
    }
    tables = {}
    registry = []
    for name, (module, catalog, loader) in species.items():
        cohorts = module.tumor_cohorts()
        registry.append(cohorts.assign(species=name))
        path = directory / f"{name}-tumor-support.csv"
        frame = model_support(loader(catalog), catalog, cohorts) if refresh else pd.read_csv(path)
        check_support(frame, catalog, cohorts)
        if name == "mouse":
            # One mouse protein can have more than one human ortholog.
            links = pd.read_csv(directory.parent / "data" / "preprint-compara-human-mouse.csv")
            links = links.loc[links.human_category.eq("CTA") & links.mouse_category.eq("CTA")]
            labels = links.groupby("mouse_entity_id").human_label.agg(
                lambda x: " | ".join(sorted(set(x)))
            )
            if not labels.index.isin(frame.entity_id).all():
                raise ValueError("Unknown mouse ortholog in the Compara data")
            frame = frame.drop(columns=["human_cta_orthologs"], errors="ignore")
            frame.insert(2, "human_cta_orthologs", frame.entity_id.map(labels).fillna(""))
        tables[path.name] = frame

    if refresh:
        from .cta_patient_counts import owner_cta_expression

        rows = human_catalog.loc[
            human_catalog.is_cta | human_catalog.published_nomination.astype(bool)
        ]
        genes = set().union(*rows.member_gene_ids.map(json.loads))
        # Match the 10,796 specimens in the original US weighting analysis.
        matrix, cohorts, cuts = owner_cta_expression(
            genes, percentiles=(90, 95), excluded_codes=("NUTM",)
        )
        coverage, gains = paired_coverage(human_catalog, matrix, cohorts, cuts)
    else:
        coverage = pd.read_csv(directory / "definition-coverage.csv")
        gains = pd.read_csv(directory / "additional-coverage.csv")
    indexed = coverage.set_index(["cancer_code", "cutoff"])
    if (
        not indexed.index.is_unique
        or not indexed.all_ctas.sub(indexed.retained).eq(indexed.gained).all()
        or not indexed.all_ctas.sub(indexed.testis_supported).eq(indexed.beyond_testis).all()
        or not indexed.loc["ALL"].specimens.eq(10796).all()
        or not indexed.xs("p90", level="cutoff").specimens.equals(
            indexed.xs("p95", level="cutoff").specimens
        )
    ):
        raise ValueError("Inconsistent coverage counts or paired cohorts")
    members = definition_panels(human_catalog)
    if (
        not pd.MultiIndex.from_frame(gains[["cancer_code", "cutoff"]]).isin(indexed.index).all()
        or not gains.entity_id.isin(members.index[members.additional]).all()
        or (
            gains.set_index(["cancer_code", "cutoff"]).specimens
            > indexed.gained.reindex(pd.MultiIndex.from_frame(gains[["cancer_code", "cutoff"]]))
        ).any()
    ):
        raise ValueError("Invalid specimen attribution to additional candidates")
    cols = [
        "entity_id",
        "protein_group_label",
        "category",
        "tumor_support",
        "sex_restriction_code",
        "reproductive_qualifying_compartments",
        "tumor_activation_mode",
        "single_tumor_threshold_tpm",
        "independent_patients_at_tenfold",
        "patient_or_sample_witnesses_at_tenfold",
    ]
    tables["human-candidates.csv"] = (
        human_catalog.loc[human_catalog.is_cta, cols]
        .join(members[["retained", "testis_supported"]], on="entity_id")
        .sort_values("entity_id")
    )
    tables["animal-cohorts.csv"] = pd.concat(registry, ignore_index=True)
    tables["definition-coverage.csv"] = coverage
    tables["additional-coverage.csv"] = gains
    return {
        name: table.to_csv(index=False, float_format="%.9g", lineterminator="\n")
        for name, table in tables.items()
    }
