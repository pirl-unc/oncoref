"""Matched human RNA coverage and species-specific tumor support for the antigen paper."""

from __future__ import annotations

import json
from dataclasses import asdict

import numpy as np
import pandas as pd

from oncoref import canine, cta_literature, mouse
from oncoref.species_policies import species_policy
from oncoref.species_target_selection import classify_tumor_activation_mode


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
            "nominated_ctas": nominated & cta,
            "additional": ~nominated & cta,
            "all_ctas": cta,
            "testis_supported": cta & compartments.map(lambda parts: "testis" in parts),
            "repeated": cta & rows.tumor_support.eq("replicated"),
            "two_patients": cta & rows.independent_patients_at_tenfold.ge(2),
        }
    )


def nomination_sources(catalog):
    """Count protein groups once per eligible source, including later curated claims."""
    papers = catalog.nomination_source_ids.map(json.loads)
    if not papers.map(bool).eq(catalog.published_nomination).all():
        raise ValueError("Nomination flag disagrees with the recorded source IDs")
    links = catalog[["entity_id", "is_cta"]].assign(source_id=papers).explode("source_id").dropna()
    if links.duplicated(["entity_id", "source_id"]).any():
        raise ValueError("Duplicate source for a protein group")
    counts = links.groupby("source_id").agg(
        nominated_groups=("entity_id", "size"), ctas=("is_cta", "sum")
    )
    records = {row["source_id"]: row for row in cta_literature.registry()["sources"]}
    records.update(
        {row["source_id"]: row for row in cta_literature.publication_registry()["sources"]}
    )
    metadata = pd.DataFrame([records[key] for key in counts.index]).set_index("source_id")
    return counts.join(metadata[["citation", "title", "url"]]).reset_index()


def lineage_matches(ctas, cohorts, samples):
    """Identify lineage matches by protein and specimen independently of expression rank.

    Inherit the catalog's organ mappings and cancer subtypes. Overlapping diagnoses
    must agree on the assignment for any specimen they share.
    """
    patterns = {}
    for code, columns in cohorts.items():
        matched = tuple(
            row.Index
            for row in ctas.itertuples()
            if classify_tumor_activation_mode(
                is_cancer_antigen=True,
                qualifying_cancer_codes=[code],
                reproductive_qualifying_compartments=row.reproductive_qualifying_compartments,
                home_tissue=row.home_tissue,
            )
            == "lineage_retained"
        )
        for column in columns:
            if patterns.setdefault(column, matched) != matched:
                raise ValueError(
                    f"Inconsistent lineage assignments across overlapping cohorts at {code}"
                )
    masks = {matches: ctas.index.isin(matches) for matches in set(patterns.values())}
    return pd.DataFrame({col: masks[patterns[col]] for col in samples}, index=ctas.index)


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
    ctas = selected.loc[panels.all_ctas].fillna(
        {"home_tissue": "", "reproductive_qualifying_compartments": ""}
    )
    matches = lineage_matches(ctas, cohorts, samples)
    matches_tbxt = matches.copy()
    tbxt_ids = ctas.index[ctas.protein_group_label.eq("TBXT")]
    if len(tbxt_ids) and "SARC_CHOR" in cohorts:
        matches_tbxt.loc[tbxt_ids, cohorts["SARC_CHOR"]] = True
    prostate = ctas.reproductive_qualifying_compartments.str.split(" | ", regex=False).map(
        lambda x: "prostate" in x
    )
    unlisted = panels.index[panels.additional]
    counts, contributions = [], []
    for percentile in ("p90", "p95"):
        threshold = cutoffs.loc[samples, percentile]
        if not (np.isfinite(threshold) & threshold.gt(0)).all():
            raise ValueError(f"Missing or invalid {percentile} threshold")
        hits = summed.ge(threshold, axis="columns")
        covered = pd.DataFrame({key: hits.loc[keep].any() for key, keep in panels.items()})
        cta_hits = hits.loc[ctas.index]
        ectopic = cta_hits & ~matches
        local = (cta_hits & matches).any()
        outside = ectopic.any()
        outside_tbxt = (cta_hits & ~matches_tbxt).any()
        covered["lineage_only"] = local & ~outside
        covered["ectopic_only"] = outside & ~local
        covered["both"] = local & outside
        covered["nominated_ectopic"] = ectopic.loc[panels.index[panels.nominated_ctas]].any()
        covered["gained_lineage_only"] = covered.lineage_only & ~covered.nominated_ctas
        covered["gained_ectopic_only"] = covered.ectopic_only & ~covered.nominated_ctas
        covered["gained_both"] = covered.both & ~covered.nominated_ctas
        covered["gained_without_prostate_groups"] = (
            cta_hits.loc[unlisted.difference(prostate.index[prostate])].any()
            & ~covered.nominated_ctas
        )
        covered["tbxt_chordoma_ectopic"] = outside_tbxt
        covered["gained_tbxt_chordoma_ectopic"] = (
            outside_tbxt & covered.all_ctas & ~covered.nominated_ctas
        )
        available = pd.DataFrame(
            {key: summed.loc[panels[key]].notna().sum() for key in ("published", "all_ctas")}
        )
        for code, columns in {"ALL": list(samples), **cohorts}.items():
            block = covered.loc[columns]
            gained = block.index[block.all_ctas & ~block.nominated_ctas]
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
            totals = hits.loc[unlisted, columns].sum(axis=1)
            added = hits.loc[unlisted, gained].sum(axis=1)
            ectopic_totals = ectopic.loc[unlisted, columns].sum(axis=1)
            for eid, n in totals.items():
                if n or code == "ALL":
                    contributions.append(
                        {
                            "cancer_code": code,
                            "cutoff": percentile,
                            "entity_id": eid,
                            "protein": selected.at[eid, "protein_group_label"],
                            "above_cutoff": int(n),
                            "ectopic": int(ectopic_totals[eid]),
                            "gained_specimens": int(added[eid]),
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
    inputs = []
    for name, catalog in [("human", human_catalog), ("mouse", mouse_catalog), ("dog", dog_catalog)]:
        if (
            not (catalog.is_cancer_antigen & catalog.is_reproductive_antigen)
            .eq(catalog.is_cta)
            .all()
        ):
            raise ValueError(f"{name} CTA membership differs from CA intersection RA")
        policy = species_policy(name)
        for source in policy.datasets:
            inputs.append(
                {
                    "species": name,
                    "policy_id": policy.policy_id,
                    "enrichment_fold": policy.thresholds.enrichment_fold,
                    "detection_floor": policy.thresholds.detection_floor,
                    **asdict(source),
                }
            )
    tables = {
        "nomination-sources.csv": nomination_sources(human_catalog),
        "species-inputs.csv": pd.DataFrame(inputs),
    }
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
        evidence = [
            "reproductive_qualifying_compartments",
            "reproductive_qualifying_route",
            "reproductive_qualifying_source",
        ]
        frame = frame.drop(columns=[c for c in evidence if c in frame])
        indexed_catalog = catalog.set_index("entity_id")
        for position, column in enumerate(
            evidence, frame.columns.get_loc("tumor_activation_mode") + 1
        ):
            frame.insert(position, column, frame.entity_id.map(indexed_catalog[column]))
        tables[path.name] = frame

    if refresh:
        from ._shared import HISTORICAL_PREPRINT_EXCLUDED_COHORTS, HISTORICAL_PREPRINT_SAMPLE_QC
        from .cta_patient_counts import owner_cta_expression

        rows = human_catalog.loc[
            human_catalog.is_cta | human_catalog.published_nomination.astype(bool)
        ]
        genes = set().union(*rows.member_gene_ids.map(json.loads))
        # Preserve the historical 10,796-specimen comparison set from the dated manuscript.
        matrix, cohorts, cuts = owner_cta_expression(
            genes,
            percentiles=(90, 95),
            excluded_codes=tuple(HISTORICAL_PREPRINT_EXCLUDED_COHORTS),
            sample_qc=HISTORICAL_PREPRINT_SAMPLE_QC,
        )
        coverage, gains = paired_coverage(human_catalog, matrix, cohorts, cuts)
    else:
        coverage = pd.read_csv(directory / "definition-coverage.csv")
        gains = pd.read_csv(directory / "additional-coverage.csv")
    indexed = coverage.set_index(["cancer_code", "cutoff"])
    if (
        not indexed.index.is_unique
        or not indexed.all_ctas.sub(indexed.nominated_ctas).eq(indexed.gained).all()
        or not indexed[["lineage_only", "ectopic_only", "both"]]
        .sum(axis=1)
        .eq(indexed.all_ctas)
        .all()
        or not indexed[["gained_lineage_only", "gained_ectopic_only", "gained_both"]]
        .sum(axis=1)
        .eq(indexed.gained)
        .all()
        or (indexed.gained_without_prostate_groups > indexed.gained).any()
        or (indexed.tbxt_chordoma_ectopic > (indexed.ectopic_only + indexed.both)).any()
        or (
            indexed.gained_tbxt_chordoma_ectopic
            > (indexed.gained_ectopic_only + indexed.gained_both)
        ).any()
        or (indexed.nominated_ectopic > indexed.nominated_ctas).any()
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
        or gains.duplicated(["cancer_code", "cutoff", "entity_id"]).any()
        or not gains.loc[gains.cancer_code.eq("ALL")]
        .groupby("cutoff")
        .size()
        .eq(members.additional.sum())
        .all()
        or (gains.gained_specimens > gains.above_cutoff).any()
        or (gains.ectopic > gains.above_cutoff).any()
        or (
            gains.set_index(["cancer_code", "cutoff"]).gained_specimens
            > indexed.gained.reindex(pd.MultiIndex.from_frame(gains[["cancer_code", "cutoff"]]))
        ).any()
    ):
        raise ValueError("Invalid specimen attribution to additional candidates")
    cols = [
        "entity_id",
        "protein_group_label",
        "category",
        "published_nomination",
        "nomination_source_ids",
        "paper_source_ids",
        "tumor_support",
        "qualifying_cancer_codes",
        "reproductive_qualifying_route",
        "reproductive_qualifying_source",
        "sex_restriction_code",
        "reproductive_qualifying_compartments",
        "tumor_activation_mode",
        "single_tumor_threshold_tpm",
        "independent_patients_at_tenfold",
        "patient_or_sample_witnesses_at_tenfold",
    ]
    tables["human-candidates.csv"] = (
        human_catalog.loc[human_catalog.is_cta, cols]
        .join(members[["testis_supported"]], on="entity_id")
        .sort_values("entity_id")
    )
    tables["animal-cohorts.csv"] = pd.concat(registry, ignore_index=True)
    tables["definition-coverage.csv"] = coverage
    tables["additional-coverage.csv"] = gains
    return {
        name: table.to_csv(index=False, float_format="%.9g", lineterminator="\n")
        for name, table in tables.items()
    }
