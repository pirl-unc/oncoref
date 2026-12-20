"""Regressions for searchable identifiers and source-document provenance."""

import csv
import io
import json
from collections import Counter
from html.parser import HTMLParser

import build_issue_524_reference_inventory as inventory
import pytest


class BibliographyParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.cards = {}
        self.card = None
        self.link = None

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "article":
            self.card = {"text": "", "links": [], "group": attrs["data-group"]}
            self.cards[attrs["id"]] = self.card
        elif tag == "a" and self.card is not None:
            self.link = {"url": attrs["href"], "label": ""}
            self.card["links"].append(self.link)

    def handle_endtag(self, tag):
        if tag == "article":
            self.card = None
        elif tag == "a":
            self.link = None

    def handle_data(self, data):
        if self.card is not None:
            self.card["text"] += data
        if self.link is not None:
            self.link["label"] += data


@pytest.fixture(scope="module")
def report():
    artifacts = inventory.build_inventory()
    parser = BibliographyParser()
    parser.feed(artifacts["bibliography.html"])
    return {
        "artifacts": artifacts,
        "cards": parser.cards,
        "references": list(csv.DictReader(io.StringIO(artifacts["references.csv"]))),
        "records": list(csv.DictReader(io.StringIO(artifacts["flagged-records.csv"]))),
        "summary": json.loads(artifacts["lookup-audit.json"]),
    }


@pytest.mark.parametrize("field", ["pmid", "doi", "pmcid"])
def test_all_known_identifiers_are_visible_and_searchable(report, field):
    # The browser filters textContent, so identifiers in href alone do not qualify.
    for reference in report["references"]:
        if reference[field]:
            text = report["cards"][reference["reference_id"]]["text"]
            assert f"{field.upper()}:{reference[field]}" in text, reference["reference"]
            assert reference[field].lower() in text.lower(), reference["reference"]


def test_all_source_document_urls_are_rendered_once(report):
    for reference in report["references"]:
        urls = [link["url"] for link in report["cards"][reference["reference_id"]]["links"]]
        normalized = [url.lower() if url.startswith("https://doi.org/") else url for url in urls]
        for field in ("full_text_or_existing_document_urls", "followup_source_urls"):
            for url in reference[field].split(" | "):
                if url:
                    key = url.lower() if url.startswith("https://doi.org/") else url
                    assert key in normalized, reference["reference"]
        assert len(normalized) == len(set(normalized)), reference["reference"]


def test_dart_pmc_document_is_verified_and_cleared_from_flagged_records(report):
    identifier = "DOI:10.1158/1078-0432.CCR-19-3356"
    url = "https://pmc.ncbi.nlm.nih.gov/articles/PMC7231627/"
    assert not [row for row in report["references"] if row["reference"] == identifier]
    assert not [row for row in report["records"] if row["reference"] == identifier]
    locators = inventory.read_csv(
        inventory.ROOT / "oncoref/data/cancer-ici-source-locator-audit.csv"
    )
    dart_rows = [row for row in locators if row["ref"] == identifier]
    assert len(dart_rows) == 6
    for row in dart_rows:
        assert row["source_document_url"] == url
        assert row["source_document_kind"] == "pmc_full_text"
        assert row["source_locator_status"] == "verified"


def test_pmc_counts_distinguish_snapshot_identifiers_from_existing_urls(report):
    assert report["summary"]["references_with_pmc"] == 14
    assert report["summary"]["references_with_pmc_document_links"] == 14
    assert "14 references with snapshot PMCIDs" in report["artifacts"]["bibliography.html"]
    assert "14 references with PMC document links" in report["artifacts"]["bibliography.html"]


def test_scientific_review_annotations_and_bibliographic_snapshot_are_preserved(report):
    ledger = inventory.read_csv(inventory.ROOT / inventory.SOURCE_FILES[0])
    selected = {
        (row["dataset"], row["row_key"]): row
        for row in ledger
        if set(row["findings"].split(";")) & inventory.FLAGS
    }
    assert len(report["records"]) == len(selected) == 67
    for row in report["records"]:
        original = selected[(row["dataset"], row["row_key"])]
        assert {key: row[key] for key in original} == original
    flags = Counter(
        flag
        for row in report["records"]
        for flag in row["findings"].split(";")
        if flag in inventory.FLAGS
    )
    assert (
        flags
        == report["summary"]["flags"]
        == {
            "numeric_source_location_not_verified": 25,
            "endpoint_locator_pending": 20,
            "response_denominator_missing": 6,
            "small_denominator": 46,
        }
    )
    snapshot = json.loads((inventory.DEFAULT_DIRECTORY / "bibliographic-metadata.json").read_text())
    metadata = {row["reference"]: row for row in snapshot}
    for row in report["references"]:
        for field in ("pmid", "doi", "pmcid", "metadata_provider", "metadata_status"):
            assert row[field] == metadata[row["reference"]][field]
        assert row["numeric_claim_review_status"] == "unresolved_audit_flags"


def test_checked_in_inventory_reproduces(report):
    for name, content in report["artifacts"].items():
        assert (inventory.DEFAULT_DIRECTORY / name).read_bytes() == content.encode("utf-8")


def test_round8_ctgov_and_pmc_verifications_recover_denominators_and_clear_locators():
    estimates = {
        row["estimate_id"]: row
        for row in inventory.read_csv(
            inventory.ROOT / "oncoref/data/cancer-ici-response-estimates.csv"
        )
    }
    locators = {
        row["estimate_id"]: row
        for row in inventory.read_csv(
            inventory.ROOT / "oncoref/data/cancer-ici-source-locator-audit.csv"
        )
    }

    # KEYNOTE-181 ESCC (NCT02564263): recovered 33/198 and 95% CI 11.8-22.6
    kn181 = estimates["ICI-a4abe5b031-01"]
    assert kn181["responders"] == "33"
    assert kn181["metric_n"] == "198"
    assert kn181["ci_low"] == "11.8"
    assert kn181["ci_high"] == "22.6"
    assert locators["ICI-a4abe5b031-01"]["source_document_kind"] == "clinicaltrials_results"
    assert locators["ICI-a4abe5b031-01"]["source_locator_status"] == "verified"

    # Cemiplimab laBCC DOR (NCT03132636): corrected responder metric_n (84 -> 27) and lower CI 15.5
    bcc_dor = estimates["ICI-895dd9d929-01"]
    assert bcc_dor["metric_n"] == "27"
    assert bcc_dor["ci_low"] == "15.5"
    assert bcc_dor["ci_high_status"] == "NE"
    assert locators["ICI-895dd9d929-01"]["source_locator_status"] == "verified"

    # HIMALAYA (NCT03298451): recovered responder counts (66/389, 79/393, 20/389)
    assert estimates["ICI-e29b6e85a5-01"]["responders"] == "66"
    assert estimates["ICI-83bfc48f29-01"]["responders"] == "79"
    assert estimates["ICI-243fff63b6-01"]["responders"] == "20"

    # SARC_MPNST (PMC13065800): all 5 endpoints verified against PMC full text
    for eid in (
        "ICI-3d5c73d0ec-01",
        "ICI-3bdccb427b-01",
        "ICI-702c35cb4f-01",
        "ICI-02efacfe24-01",
        "ICI-966f14ec2d-01",
    ):
        assert locators[eid]["source_document_kind"] == "pmc_full_text"
        assert locators[eid]["source_locator_status"] == "verified"


def test_round9_fda_uspi_and_ctgov_verifications():
    estimates = {
        row["estimate_id"]: row
        for row in inventory.read_csv(
            inventory.ROOT / "oncoref/data/cancer-ici-response-estimates.csv"
        )
    }
    locators = {
        row["estimate_id"]: row
        for row in inventory.read_csv(
            inventory.ROOT / "oncoref/data/cancer-ici-source-locator-audit.csv"
        )
    }

    # KEYNOTE-006 (NCT01866319): recovered Q2W (94/279) and Q3W (91/277) counts & CIs
    assert (
        estimates["ICI-f5d6afe3dc-01"]["responders"],
        estimates["ICI-f5d6afe3dc-01"]["metric_n"],
        estimates["ICI-f5d6afe3dc-01"]["ci_low"],
        estimates["ICI-f5d6afe3dc-01"]["ci_high"],
    ) == ("94", "279", "28.2", "39.6")
    assert (
        estimates["ICI-61af6d64ce-01"]["responders"],
        estimates["ICI-61af6d64ce-01"]["metric_n"],
        estimates["ICI-61af6d64ce-01"]["ci_low"],
        estimates["ICI-61af6d64ce-01"]["ci_high"],
    ) == ("91", "277", "27.4", "38.7")

    # CheckMate 057 PD-L1 >=5% (NCT01673867): 34/94 = 36.2% (95% CI 26.5-46.7)
    cm057 = estimates["ICI-9abbc81fd4-01"]
    assert (cm057["responders"], cm057["metric_n"], cm057["value"]) == ("34", "94", "36.2")
    assert locators["ICI-9abbc81fd4-01"]["source_locator_status"] == "verified"

    # CheckMate 648 (NCT03143153): fixed off-by-1 responder counts (56/158 and 84/158)
    assert (
        estimates["ICI-1a821e877e-01"]["responders"],
        estimates["ICI-1a821e877e-01"]["value"],
    ) == ("56", "35.4")
    assert (
        estimates["ICI-30fdf982ae-01"]["responders"],
        estimates["ICI-30fdf982ae-01"]["value"],
    ) == ("84", "53.2")
    assert (
        estimates["ICI-7adb9b1ccb-01"]["responders"],
        estimates["ICI-7adb9b1ccb-01"]["value"],
    ) == ("152", "47.4")

    # CheckMate 743 (FDA OPDIVO USPI Table 67): verified ORR and DOR 95% CIs
    assert (
        estimates["ICI-436bf42bcc-01"]["ci_low"],
        estimates["ICI-436bf42bcc-01"]["ci_high"],
    ) == ("34", "45")
    assert (
        estimates["ICI-3eedef77bf-01"]["ci_low"],
        estimates["ICI-3eedef77bf-01"]["ci_high"],
    ) == ("8.1", "16.5")
    for eid in (
        "ICI-436bf42bcc-01",
        "ICI-3eedef77bf-01",
        "ICI-fc34e216db-01",
        "ICI-d8b4271412-01",
        "ICI-96b4d412b9-01",
        "ICI-db97f9fefe-01",
        "ICI-629c395ded-01",
        "ICI-608df4bed5-01",
        "ICI-f834cd0444-01",
        "ICI-75483f30c4-01",
    ):
        assert locators[eid]["source_document_kind"] == "regulatory_trial_report"
        assert locators[eid]["source_locator_status"] == "verified"

    # HIMALAYA CRR (FDA IMFINZI USPI Table 36): 12/393 STRIDE and 0/389 sorafenib
    assert estimates["ICI-608df4bed5-01"]["responders"] == "12"
    assert estimates["ICI-f834cd0444-01"]["responders"] == "0"

    # KEYNOTE-158 pancreatic MSI-H (FDA KEYTRUDA USPI Table 85): 4/22, 95% CI 5-40
    assert (
        estimates["ICI-75483f30c4-01"]["ci_low"],
        estimates["ICI-75483f30c4-01"]["ci_high"],
        estimates["ICI-75483f30c4-01"]["ci_basis"],
    ) == ("5", "40", "reported")

    # OAK PP-ITT atezolizumab (NCT02008227): recovered 58/425 = 13.6% (10.53-17.28)
    oak = estimates["ICI-25b2af6aac-01"]
    assert (
        oak["trial_nct"],
        oak["responders"],
        oak["metric_n"],
        oak["value"],
        oak["value_status"],
        oak["source_verified"],
    ) == ("NCT02008227", "58", "425", "13.6", "numeric", "True")
    assert locators["ICI-25b2af6aac-01"]["source_locator_status"] == "verified"

    # KEYNOTE-028 BTC DOR (NCT02054806): n=4 responders, median not_reached
    kn028_dor = estimates["ICI-bafeb33323-01"]
    assert (
        kn028_dor["trial_nct"],
        kn028_dor["metric_n"],
        kn028_dor["value_status"],
        kn028_dor["source_verified"],
    ) == ("NCT02054806", "4", "not_reached", "True")
    assert locators["ICI-bafeb33323-01"]["source_locator_status"] == "verified"


def test_round10_ema_fda_and_primary_verifications():
    estimates = {
        row["estimate_id"]: row
        for row in inventory.read_csv(
            inventory.ROOT / "oncoref/data/cancer-ici-response-estimates.csv"
        )
    }
    locators = {
        row["estimate_id"]: row
        for row in inventory.read_csv(
            inventory.ROOT / "oncoref/data/cancer-ici-source-locator-audit.csv"
        )
    }

    # HIMALAYA durvalumab mono CRR (FDA BLA 761289 Multi-Discipline Review Table 19): 6/389 (1.5%)
    assert (
        estimates["ICI-3356419757-01"]["responders"],
        estimates["ICI-3356419757-01"]["metric_n"],
        estimates["ICI-3356419757-01"]["value"],
    ) == ("6", "389", "1.5")
    assert locators["ICI-3356419757-01"]["source_document_kind"] == "regulatory_trial_report"
    assert locators["ICI-3356419757-01"]["source_locator_status"] == "verified"

    # CheckMate 648 all-randomized DOR (EMA/155438/2022): fixed lower CI 7.1 -> 8.3, n=90 responders
    cm648 = estimates["ICI-b6aab72384-01"]
    assert (cm648["value"], cm648["ci_low"], cm648["ci_high"], cm648["metric_n"]) == (
        "11.1",
        "8.3",
        "14.3",
        "90",
    )
    assert locators["ICI-b6aab72384-01"]["source_locator_status"] == "verified"

    # Libtayo Study 1620 laBCC (EMA/319415/2021): DCR 79.8 [69.6-87.7], dDCR 59.5 [48.3-70.1], PFS 19.3 [8.6-NE]
    assert (
        estimates["ICI-9394b751d8-01"]["value"],
        estimates["ICI-9394b751d8-01"]["ci_low"],
        estimates["ICI-9394b751d8-01"]["ci_high"],
    ) == ("79.8", "69.6", "87.7")
    assert (
        estimates["ICI-6eab5da93b-01"]["value"],
        estimates["ICI-6eab5da93b-01"]["ci_low"],
        estimates["ICI-6eab5da93b-01"]["ci_high"],
    ) == ("59.5", "48.3", "70.1")
    assert (
        estimates["ICI-d465ee2e25-01"]["value"],
        estimates["ICI-d465ee2e25-01"]["ci_low"],
        estimates["ICI-d465ee2e25-01"]["ci_high_status"],
    ) == ("19.3", "8.6", "NE")

    # KEYNOTE-048 mono DOR (EMA/CHMP/591139/2019/corr. Table 36): responder counts & arm Ns
    assert (
        estimates["ICI-3d65890d97-01"]["metric_n"],
        estimates["ICI-3d65890d97-01"]["source_n"],
    ) == ("49", "257")
    assert (
        estimates["ICI-4c8dcac8de-01"]["metric_n"],
        estimates["ICI-4c8dcac8de-01"]["source_n"],
    ) == ("51", "301")
    assert (
        estimates["ICI-6d0e8d650e-01"]["metric_n"],
        estimates["ICI-6d0e8d650e-01"]["source_n"],
    ) == ("31", "133")

    # CheckMate 057 PD-L1 >=1% (38/123) and <1% (10/108) (EMA/246304/2016 Table 16)
    assert (
        estimates["ICI-21dbb61b2b-01"]["responders"],
        estimates["ICI-21dbb61b2b-01"]["metric_n"],
        estimates["ICI-21dbb61b2b-01"]["value"],
        estimates["ICI-21dbb61b2b-01"]["ci_low"],
        estimates["ICI-21dbb61b2b-01"]["ci_high"],
    ) == ("38", "123", "30.9", "22.9", "39.9")
    assert (
        estimates["ICI-d7be178df9-01"]["responders"],
        estimates["ICI-d7be178df9-01"]["metric_n"],
        estimates["ICI-d7be178df9-01"]["value"],
        estimates["ICI-d7be178df9-01"]["ci_low"],
        estimates["ICI-d7be178df9-01"]["ci_high"],
    ) == ("10", "108", "9.3", "4.5", "16.4")

    # KEYNOTE-158 MSI-H pancreatic PFS (EMA/224161/2022 Table 44): 2.1 [1.9-3.4]
    assert (
        estimates["ICI-f45b1f0a1b-01"]["value"],
        estimates["ICI-f45b1f0a1b-01"]["ci_low"],
        estimates["ICI-f45b1f0a1b-01"]["ci_high"],
    ) == ("2.1", "1.9", "3.4")

    # CheckMate 743 3-year update (Peters et al. Ann Oncol 2022, PMID:35124183)
    assert (
        estimates["ICI-a2b8ab3474-01"]["ref"],
        estimates["ICI-a2b8ab3474-01"]["value"],
        estimates["ICI-a2b8ab3474-01"]["ci_low"],
        estimates["ICI-a2b8ab3474-01"]["ci_high"],
    ) == ("PMID:35124183", "23.2", "18.4", "28.2")
    assert (
        estimates["ICI-334657565c-01"]["ref"],
        estimates["ICI-334657565c-01"]["metric_n"],
        estimates["ICI-334657565c-01"]["ci_low"],
        estimates["ICI-334657565c-01"]["ci_high"],
    ) == ("PMID:35124183", "120", "8.2", "16.8")

    # DART/SWOG S1609 (PMC8330584, PMC12211841), KEYNOTE-051 (EMA), ATC (PMID:39446365), SGC counts
    assert estimates["ICI-cb72c7e2fd-01"]["ref"] == "PMID:39446365"
    assert estimates["ICI-cb72c7e2fd-01"]["responders"] == "5"
    assert (
        estimates["ICI-071eb5e3c9-01"]["responders"],
        estimates["ICI-071eb5e3c9-01"]["metric_n"],
    ) == (
        "3",
        "28",
    )
    assert (
        estimates["ICI-ace3bf531f-01"]["responders"],
        estimates["ICI-ace3bf531f-01"]["metric_n"],
    ) == (
        "2",
        "77",
    )
    for eid in (
        "ICI-3356419757-01",
        "ICI-b6aab72384-01",
        "ICI-9394b751d8-01",
        "ICI-6eab5da93b-01",
        "ICI-d465ee2e25-01",
        "ICI-3d65890d97-01",
        "ICI-4c8dcac8de-01",
        "ICI-6d0e8d650e-01",
        "ICI-7c1d85c64f-01",
        "ICI-21dbb61b2b-01",
        "ICI-d7be178df9-01",
        "ICI-f45b1f0a1b-01",
        "ICI-a2b8ab3474-01",
        "ICI-334657565c-01",
        "ICI-a30213aaed-01",
        "ICI-ca26aa02c1-01",
        "ICI-de9e5a30cc-01",
        "ICI-cb72c7e2fd-01",
        "ICI-071eb5e3c9-01",
        "ICI-ace3bf531f-01",
    ):
        assert locators[eid]["source_locator_status"] == "verified"
        assert estimates[eid]["source_verified"] == "True"


def test_round11_fulltext_and_asco_verifications():
    estimates = {
        row["estimate_id"]: row
        for row in inventory.read_csv(
            inventory.ROOT / "oncoref/data/cancer-ici-response-estimates.csv"
        )
    }
    locators = {
        row["estimate_id"]: row
        for row in inventory.read_csv(
            inventory.ROOT / "oncoref/data/cancer-ici-source-locator-audit.csv"
        )
    }

    # Zero remaining citation_only or located_unverified rows across the entire table
    statuses = {row["source_locator_status"] for row in locators.values()}
    assert "citation_only" not in statuses
    assert "located_unverified" not in statuses

    # CheckMate 032 SCLC (PMID:27269741): recovered CIs and fixed nivo+ipi DOR 11.7 -> 7.7 mo
    assert (
        estimates["ICI-82493d756c-01"]["ci_low"],
        estimates["ICI-82493d756c-01"]["ci_high"],
        estimates["ICI-82493d756c-01"]["ci_basis"],
    ) == ("1.4", "1.9", "reported")
    assert (
        estimates["ICI-41ab79b829-01"]["ci_low"],
        estimates["ICI-41ab79b829-01"]["ci_high"],
        estimates["ICI-41ab79b829-01"]["ci_basis"],
    ) == ("3.0", "9.3", "reported")
    assert (
        estimates["ICI-29c468a953-01"]["ci_low"],
        estimates["ICI-29c468a953-01"]["ci_high"],
        estimates["ICI-29c468a953-01"]["ci_basis"],
    ) == ("30", "56", "reported")
    cm032_dor = estimates["ICI-42926cc658-01"]
    assert (
        cm032_dor["value"],
        cm032_dor["ci_low"],
        cm032_dor["ci_high_status"],
        cm032_dor["metric_n"],
        cm032_dor["ci_basis"],
    ) == ("7.7", "4.0", "NR", "14", "reported")

    # KEYNOTE-100 Ovarian (PMID:31046082 Table 1B): recovered CPS denominators & reported CIs
    assert (
        estimates["ICI-c42fbc7316-01"]["responders"],
        estimates["ICI-c42fbc7316-01"]["metric_n"],
        estimates["ICI-c42fbc7316-01"]["ci_low"],
        estimates["ICI-c42fbc7316-01"]["ci_high"],
    ) == ("3", "73", "0.9", "11.5")
    assert (
        estimates["ICI-24dc92c1d2-01"]["responders"],
        estimates["ICI-24dc92c1d2-01"]["metric_n"],
        estimates["ICI-24dc92c1d2-01"]["ci_low"],
        estimates["ICI-24dc92c1d2-01"]["ci_high"],
    ) == ("5", "88", "1.9", "12.8")
    assert (
        estimates["ICI-ff2a7114e3-01"]["responders"],
        estimates["ICI-ff2a7114e3-01"]["metric_n"],
        estimates["ICI-ff2a7114e3-01"]["ci_low"],
        estimates["ICI-ff2a7114e3-01"]["ci_high"],
    ) == ("4", "40", "2.8", "23.7")

    # KEYNOTE-013 MM reported CI, CheckMate 227 23/396, KEYNOTE-158 PAAD metric_n=4
    assert (
        estimates["ICI-a45ca3ed48-01"]["ci_low"],
        estimates["ICI-a45ca3ed48-01"]["ci_high"],
        estimates["ICI-a45ca3ed48-01"]["ci_basis"],
    ) == ("37.4", "74.5", "reported")
    assert estimates["ICI-baed09d614-01"]["responders"] == "23"
    assert (
        estimates["ICI-f36557e601-01"]["metric_n"],
        estimates["ICI-f36557e601-01"]["ci_basis"],
    ) == ("4", "not_reported")

    # SKYSCRAPER-04 PD-L1high atezolizumab (6/29) & KEYNOTE-177 5-yr (70/153, 37.7-54.0)
    assert (
        estimates["ICI-2814c8c5da-01"]["responders"],
        estimates["ICI-2814c8c5da-01"]["source_n"],
        estimates["ICI-2814c8c5da-01"]["metric_n"],
    ) == ("6", "29", "29")
    assert (
        estimates["ICI-c51444aea4-01"]["responders"],
        estimates["ICI-c51444aea4-01"]["ci_low"],
        estimates["ICI-c51444aea4-01"]["ci_high"],
        estimates["ICI-c51444aea4-01"]["ci_basis"],
    ) == ("70", "37.7", "54.0", "reported")

    # Meningioma SNO 2021 CTIM-30 (N=24) re-cited to DOI:10.1093/neuonc/noab196.222 (PMC8598876)
    for eid in ("ICI-6391ac3bad-01", "ICI-2ddb5630e5-01"):
        assert estimates[eid]["ref"] == "DOI:10.1093/neuonc/noab196.222"
        assert (
            locators[eid]["source_document_url"]
            == "https://pmc.ncbi.nlm.nih.gov/articles/PMC8598876/"
        )
        assert locators[eid]["source_locator_status"] == "verified"

    for eid in (
        "ICI-8a975a40d8-01",
        "ICI-27d906d8d8-01",
        "ICI-e1696a6eee-01",
        "ICI-3c0861434d-01",
        "ICI-b6231dd107-01",
        "ICI-abaced8733-01",
        "ICI-d2872bd715-01",
        "ICI-cab740b982-01",
        "ICI-09663178bb-01",
        "ICI-ccaccda0f7-01",
        "ICI-ed31cd419b-01",
        "ICI-2814c8c5da-01",
        "ICI-c51444aea4-01",
        "ICI-a45ca3ed48-01",
        "ICI-baed09d614-01",
        "ICI-f36557e601-01",
    ):
        assert locators[eid]["source_locator_status"] == "verified"
        assert estimates[eid]["source_verified"] == "True"


def test_round12_final_four_papers_verifications_and_corrections():
    estimates = {
        row["estimate_id"]: row
        for row in inventory.read_csv(
            inventory.ROOT / "oncoref/data/cancer-ici-response-estimates.csv"
        )
    }
    locators = {
        row["estimate_id"]: row
        for row in inventory.read_csv(
            inventory.ROOT / "oncoref/data/cancer-ici-source-locator-audit.csv"
        )
    }

    # #11 KEYNOTE-158 Cervical (Chung et al. JCO 2019 Table 2, p. 1473): DCR 30.6% (30/98) [21.7-40.7]
    cesc_dcr = estimates["ICI-2e11ae750c-01"]
    assert (
        cesc_dcr["value"],
        cesc_dcr["responders"],
        cesc_dcr["metric_n"],
        cesc_dcr["ci_low"],
        cesc_dcr["ci_high"],
        cesc_dcr["ci_basis"],
        cesc_dcr["value_basis"],
    ) == ("30.6", "30", "98", "21.7", "40.7", "reported", "reported")
    assert locators["ICI-2e11ae750c-01"]["source_locator_status"] == "verified"

    # #2 AcSe Pembrolizumab: official Lancet Oncol e405 erratum corrects chordoma PFS 6.6 -> 6.1 mo
    assert estimates["ICI-c22314cfc5-01"]["value"] == "6.1"
    assert locators["ICI-c22314cfc5-01"]["source_locator_status"] == "verified"
    assert locators["ICI-07b7aa4086-01"]["source_locator_status"] == "verified"

    # #2 AcSe ASCO 2021 interim landmarks re-attributed to DOI:10.1200/JCO.2021.39.15_suppl.11520
    for eid, val in (("ICI-a95ee422da-01", "31.2"), ("ICI-20f6937be0-01", "76.6")):
        assert estimates[eid]["ref"] == "DOI:10.1200/JCO.2021.39.15_suppl.11520"
        assert estimates[eid]["role"] == "alternate"
        assert estimates[eid]["value"] == val
        assert locators[eid]["source_locator_status"] == "verified"

    # #2 AcSe data fixes: chordoma DCR 28/34 = 82.4%, SMARCA4 best response, epithelioid CR
    chor_dcr = estimates["ICI-0643a1207d-01"]
    assert (chor_dcr["value"], chor_dcr["responders"], chor_dcr["metric_n"]) == ("82.4", "28", "34")
    assert estimates["ICI-ede3c1f501-01"]["timepoint"] == "best response"
    assert "1 CR" in estimates["ICI-a2e719caec-01"]["note"]
    assert estimates["ICI-55894ec561-01"]["ci_high_status"] == "NR"

    # #2 AcSe honest demotion of 3 false-positive abstract matches pending body PDF
    for eid in ("ICI-0a58ba9e67-01", "ICI-9d9b2a4f31-01", "ICI-def38304ee-01"):
        assert locators[eid]["source_locator_status"] == "source_section"

    # #3 KEYNOTE-028 NPC: all 6 rows restored from 7.8-mo interim to 20-mo JCO 2017 estimates
    assert (
        estimates["ICI-afbed127c7-01"]["value"],
        estimates["ICI-afbed127c7-01"]["ci_low"],
        estimates["ICI-afbed127c7-01"]["ci_high"],
    ) == ("6.5", "3.6", "13.4")
    assert estimates["ICI-d5996912bf-01"]["value"] == "50.0"
    assert estimates["ICI-83f29e3c08-01"]["value"] == "33.4"
    assert (
        estimates["ICI-f4791d45c7-01"]["value"],
        estimates["ICI-f4791d45c7-01"]["value_status"],
        estimates["ICI-f4791d45c7-01"]["ci_low"],
        estimates["ICI-f4791d45c7-01"]["ci_high_status"],
    ) == ("16.5", "numeric", "10.1", "NR")
    assert estimates["ICI-c9c49d3d02-01"]["value"] == "63.0"
    assert (
        estimates["ICI-2c3303896a-01"]["value"],
        estimates["ICI-2c3303896a-01"]["value_status"],
    ) == ("17.1", "numeric")
    for eid in (
        "ICI-afbed127c7-01",
        "ICI-d5996912bf-01",
        "ICI-83f29e3c08-01",
        "ICI-f4791d45c7-01",
        "ICI-c9c49d3d02-01",
        "ICI-2c3303896a-01",
    ):
        assert locators[eid]["source_locator_status"] == "source_section"
        assert estimates[eid]["source_verified"] == "True"

    # #5 KEYNOTE-158 Mesothelioma: CRR 0/118 and 12-mo OS 45% verified via Yap et al. JTO 2021
    for eid in ("ICI-789050bded-01", "ICI-b69c9f3b38-01"):
        assert locators[eid]["source_locator_status"] == "verified"
        assert estimates[eid]["source_verified"] == "True"

    # Only the 3 intentionally rejected LUAD_STK11 rows remain not_verified across the full ledger
    not_verified_ids = {
        eid for eid, row in locators.items() if row["source_locator_status"] == "not_verified"
    }
    assert len(not_verified_ids) == 3
    assert all(estimates[eid]["cancer_code"] == "LUAD_STK11" for eid in not_verified_ids)


def test_inventory_keeps_every_pending_endpoint_including_unreached_medians(report):
    pending = {
        row["row_key"]: row
        for row in report["records"]
        if "endpoint_locator_pending" in row["findings"].split(";")
    }
    estimates = inventory.read_csv(inventory.ROOT / inventory.SOURCE_FILES[4])
    assert set(pending) == {
        row["estimate_id"] for row in estimates if row["source_locator_status"] == "source_section"
    }
    assert Counter(row["reference"] for row in pending.values()) == {
        "PMID:37429302": 12,
        "PMID:28837405": 6,
        "PMID:33836153": 2,
    }
    median = pending["ICI-ee5536cda9-01"]
    assert median["source_review_status"] == "prior_locator_source_section"
    assert (median["metric"], median["timepoint"], median["value_status"]) == (
        "OS",
        "median",
        "not_reached",
    )
    assert median["value"] == "" and median["ci_low"] == "14.9"
    assert "numeric_source_location_not_verified" not in median["findings"]
