"""Compare five bundled catalog snapshots with the public tables and offline CLI results."""
import argparse
import collections
import csv
import hashlib
import json
import subprocess
import tempfile
import zipfile
from datetime import date
from pathlib import Path


FIRST = "20261215"
SECOND = "20261220"
THIRD = "20261221"
PREVIOUS = "20261223"
CURRENT = "20261224"
RETIRED = ("P004", "P016", "P076", "P078")
EXCLUDED = ("P022",)
ADDED = ("R048", "R049", "R050", "R051", "R052")
FILES = ("papers.tsv", "tool-uses.tsv", "version-evidence.tsv", "implementation-status.tsv")


def read(p):
    with p.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def snapshot(archive, source, stamp):
    hashes = {}
    for name in FILES:
        key = f"org/jlinalg/catalog-{stamp}/{name}"
        assert archive.namelist().count(key) == 1, key
        b = (source / name).read_bytes()
        assert archive.read(key) == b, key
        hashes[name] = hashlib.sha256(b).hexdigest()
    papers, uses, evidence, tools = [read(source / name) for name in FILES]
    paper_ids = {p["paper_id"] for p in papers}
    assert len(paper_ids) == len(papers) == len({p["doi"].lower() for p in papers}) == 250
    for field in ("paper_id", "doi", "pmid", "pmcid"):
        ids = {p[field].strip().casefold() for p in papers}
        assert "" not in ids and len(ids) == 250, (stamp, field)
    counts = (63, 102, 85) if stamp >= THIRD else (66, 104, 80)
    journals = ("Nature", "Nature Genetics", "American Journal of Human Genetics")
    assert collections.Counter(p["journal"] for p in papers) == dict(zip(journals, counts))
    cutoff = date.fromisoformat(stamp)
    start = cutoff.replace(year=cutoff.year - 3)
    assert all(start <= date.fromisoformat(p["first_publication_date"]) <= cutoff for p in papers)
    assert {u["paper_id"] for u in uses} == paper_ids
    metadata = {t["tool_id"]: t for t in tools}
    assert len(metadata) == len(tools) and metadata.keys() == {u["tool_id"] for u in uses}
    versions = {int(v["observation_row"]): v for v in evidence}
    assert len(versions) == len(evidence) and all(1 <= i <= len(uses) for i in versions)
    records = []
    for i, u in enumerate(uses, 1):
        v = versions.get(i)
        t = metadata[u["tool_id"]]
        assert t["tool"] == u["tool"], (stamp, i)
        if v is not None:
            assert all(u[k] == v[k] for k in ("paper_id", "tool_id", "tool")), (stamp, i)
            assert v["version"] and v["source_url"]
        state = ("no-supplement" if v is None else "supplement-only" if not u["version"]
                 else "same" if u["version"] == v["version"] else "different")
        records.append(dict(u, observation_row=str(i), supplementary_version=v["version"] if v else "",
                            supplementary_type=v["evidence_type"] if v else "",
                            supplementary_url=v["source_url"] if v else "", version_evidence=state,
                            project_status=t["project_status"], source_publication=t["source_publication"]))
    observed = collections.Counter(u["tool_id"] for u in uses)
    counts = collections.Counter(t for _, t in {(u["paper_id"], u["tool_id"]) for u in uses})
    for key, t in metadata.items():
        assert (int(t["observations"]), int(t["papers"])) == (observed[key], counts[key]), (stamp, key)
    return dict(tables_sha256=hashes, papers=papers, records=records, metadata=metadata)


def check_retained(previous, current, common, releases=(), correction=None, supplementary=None):
    """Compare all retained fields after fingerprinted summary and release corrections."""
    by_row = collections.defaultdict(list)
    for item in releases:
        by_row[int(item["observation_row"])].append(item)
    preserved = [r for r in previous if r["paper_id"] in common]
    assert len(current) >= len(preserved)
    fields = "paper_id tool_id tool version use_summary evidence_kind evidence_section source_url"
    if supplementary is not None:
        assert 1 <= supplementary["observation_row"] <= len(preserved)
    if correction is not None:
        # Check the entire provenance record independently of the catalog generator.
        proof = json.dumps(correction, sort_keys=True, separators=(",", ":")).encode()
        expected = {
            ("P234", "coloc"): "e41acdb3aa83acece4d9ea16564779bb8a8870641b7a8f923408ee5dc66b2604",
            ("P086", "deseq2"): "e9df56f60f3682660339ad85928c265724974fdb82536af2df9bd2093bd2cc30",
        }
        assert hashlib.sha256(proof).hexdigest() == expected[correction["paper_id"], correction["tool_id"]]
        index = correction["observation_row"] - 1
        assert index < len(preserved)
        original = preserved[index]
        assert all(original[k] == correction[k] for k in ("paper_id", "tool_id", "source_url"))
        fingerprint = hashlib.sha256("\t".join(original[k] for k in fields.split()).encode()).hexdigest()
        assert fingerprint == correction["original_use_sha256"]
        preserved[index] = dict(original, use_summary=correction["use_summary"])
    for i, (old_row, new_row) in enumerate(zip(preserved, current), 1):
        expected = dict(old_row, observation_row=str(i), project_status=new_row["project_status"],
                        source_publication=new_row["source_publication"])
        changes = by_row.pop(i, [])
        if changes:
            assert not old_row["version"] and old_row["version_evidence"] == "no-supplement"
            original = "\t".join(old_row[k] for k in fields.split()).encode()
            for item in changes:
                assert (item["paper_id"], item["tool_id"]) == (old_row["paper_id"], old_row["tool_id"])
                assert item["original_use_sha256"] == hashlib.sha256(original).hexdigest()
                assert item["source_kind"] == changes[0]["source_kind"]
                assert item["release"] and item["release"] in item["anchor"]
            assert len({r["release"] for r in changes}) == len(changes)
            if changes[0]["source_kind"] in ("workflow", "article"):
                expected["version"] = ", ".join(
                    r["release"] if not r["scope"] else f"{r['release']} ({r['scope']})" for r in changes)
            else:
                evidence, = changes
                assert evidence["source_kind"] in ("author-code", "pdf-visual", "article-methods")
                expected.update(supplementary_version=evidence["release"], supplementary_url=evidence["source_url"],
                                supplementary_type=evidence["source_kind"], version_evidence="supplement-only")
        if supplementary is not None and i == supplementary["observation_row"]:
            assert not changes and old_row["version_evidence"] == "no-supplement"
            assert all(old_row[k] == supplementary[k] for k in ("paper_id", "tool_id"))
            original = "\t".join(old_row[k] for k in fields.split()).encode()
            assert hashlib.sha256(original).hexdigest() == supplementary["original_use_sha256"]
            assert old_row["version"] == supplementary["primary_version"] != supplementary["version"]
            expected.update(supplementary_version=supplementary["version"], supplementary_type=supplementary["evidence_type"],
                            supplementary_url=supplementary["source_url"], version_evidence="different")
        assert expected == new_row, ("A retained use or its supplementary citation changed", i)
    assert not by_row, "Unlinked release correction"
    return preserved


def check_appended(records, review, retained, metadata):
    """Check the added papers and any separately reviewed tail in manifest order."""
    observations = [(study, item) for study in review["added"] for item in study["observations"]]
    additions = review.get("additional_uses", [])
    assert isinstance(additions, list) and len(records) == len(observations) + len(additions)
    for row, (study, item) in zip(records, observations):
        anchor = item["anchor"]
        assert anchor["section"] in {"body", "back", "supplement"}
        supplement = anchor["section"] == "supplement"
        source = study["supplement" if supplement else "xml"]
        pdf = supplement and source.endswith(".pdf")
        field = "page" if pdf else "paragraph"
        assert anchor[field] >= 1
        section = f"{item['section']} / {anchor['section']} {field} {anchor[field]}"
        url = study["files"][source]["url"] + (f"#page={anchor[field]}" if pdf else "")
        assert row["paper_id"] == study["paper"]["paper_id"] and row["tool_id"] == item["tool_id"]
        assert row["tool"] == metadata[item["tool_id"]]["tool"]
        assert row["version"] == item["version"] and row["use_summary"] == item["use"]
        assert row["evidence_kind"] == ("supplementary methods" if supplement else "article")
        assert row["evidence_section"] == section and row["source_url"] == url
        report = item.get("report")
        expected = ("", "", "")
        if report:
            url = study["files"][study["reporting_summary"]]["url"]
            expected = (report["version"], "pdf-visual", url + "#page=" + str(report["page"]))
        assert (row["supplementary_version"], row["supplementary_type"], row["supplementary_url"]) == expected

    def identity(r):
        return r["paper_id"], r["tool_id"], " ".join(r["use_summary"].casefold().split())

    seen = {identity(r) for r in retained}
    paper_ids = {r["paper_id"] for r in retained}
    for row, item in zip(records[len(observations):], additions):
        assert item.keys() == {"paper_id", "tool_id", "version", "use", "evidence_kind", "evidence_section",
                               "source_url", "source_sha256", "source_file"}
        assert item["paper_id"] in paper_ids and item["tool_id"] in metadata
        assert all(row[k] == item[k] for k in ("paper_id", "tool_id", "version", "evidence_kind",
                                               "evidence_section", "source_url"))
        assert row["use_summary"] == item["use"] and row["tool"] == metadata[item["tool_id"]]["tool"]
        assert row["version_evidence"] == "no-supplement" and not any(
            row[k] for k in ("supplementary_version", "supplementary_type", "supplementary_url"))
        assert identity(row) not in seen, "Duplicate additional observation"
        seen.add(identity(row))
    return len(additions)


def transition(old, new, review, releases=()):
    assert review["previous"] == FIRST and review["window"][1].replace("-", "") == SECOND
    assert len(review["added"]) == 1
    assert all(old["tables_sha256"][name] == review["baseline"][name] for name in FILES)
    before, after = [{p["paper_id"]: p for p in s["papers"]} for s in (old, new)]
    assert before.keys() - after.keys() == {"P017"} and after.keys() - before.keys() == {"R047"}
    assert before["P017"]["pmcid"] == "PMC10849945"
    assert after["R047"]["pmcid"] == "PMC12443626" and after["R047"]["journal"] == "Nature"
    assert review["retired"] == ["P017"] and after["R047"] == review["added"][0]["paper"]
    common = before.keys() & after.keys()
    assert all(before[k] == after[k] for k in common)
    assert len(old["records"]) == 4174 and len(old["metadata"]) == 997
    assert sum(bool(r["supplementary_url"]) for r in old["records"]) == 125
    p017 = [r for r in old["records"] if r["paper_id"] == "P017" and r["tool_id"] in {"hyphy", "fasttree", "ete3"}]
    assert [(r["tool_id"], r["supplementary_version"], r["version_evidence"]) for r in p017] == [
        ("hyphy", "2.5.14", "supplement-only"), ("fasttree", "2.1", "different"), ("ete3", "3.1.2", "supplement-only")]
    assert all(r["supplementary_type"] == "pdf" and r["supplementary_url"].endswith(
        "/PMC10849945.1/41586_2023_6955_MOESM1_ESM.pdf#page=1") for r in p017)
    correction = review.get("summary_correction")
    assert isinstance(correction, dict) and before["P234"]["article_url"] == correction["source_url"]
    preserved = check_retained(old["records"], new["records"], common, releases, correction)
    additions = check_appended(new["records"][len(preserved):], review, preserved, new["metadata"])
    citations = sum(bool(r["supplementary_url"]) for r in preserved)
    removed = sorted(old["metadata"].keys() - new["metadata"].keys())
    assert len(preserved) == 4163 and citations == 122
    assert removed == ["alistat", "ete3", "fasttree", "hyphy", "prokka"], removed
    return dict(retired="P017", added="R047", retained_papers=len(common),
                retained_observations=len(preserved), retained_citations=citations, retired_labels=removed,
                additional_observations=additions)


def december_21_transition(old, new, review):
    """Verify the dated removals separately from the scope decision and incoming papers."""
    assert review["previous"] == SECOND and review["window"] == ["2023-12-21", "2026-12-21"]
    assert all(old["tables_sha256"][name] == review["baseline"][name] for name in FILES)
    assert not review.get("release_review")
    change = review["summary_correction"]
    assert (change["paper_id"], change["tool_id"], change["observation_row"]) == ("P086", "deseq2", 879)
    inference, heteroplasmy = review["additional_uses"]
    assert (inference["paper_id"], inference["tool_id"], inference["version"]) == ("P088", "prscs", "2022-11")
    assert inference["source_file"] == "P088.xml" and inference["evidence_kind"] == "article"
    assert inference["source_url"] == "https://pmc-oa-opendata.s3.amazonaws.com/PMC11631763.1/PMC11631763.1.xml"
    assert inference["source_sha256"] == "eca555c862aaec7bb1047da71824b51aa744f6bebf8361a3f1f598c6c8db5827"
    assert (heteroplasmy["paper_id"], heteroplasmy["tool_id"], heteroplasmy["version"]) == ("P144", "mgatk", "0.7.0")
    assert heteroplasmy["source_file"] == "P144.xml" and heteroplasmy["evidence_kind"] == "article"
    assert heteroplasmy["evidence_section"].endswith(" / body paragraph 51")
    assert heteroplasmy["source_url"] == "https://pmc-oa-opendata.s3.amazonaws.com/PMC12597822.1/PMC12597822.1.xml"
    assert heteroplasmy["source_sha256"] == "084f83cf713abecdee19731c157de0d166428cd5dd7cd00efc1a41c335288fc0"
    assert "mgatk" not in old["metadata"] and new["metadata"]["mgatk"]["project_status"] == "native-subset-validated"
    retired = [p["paper_id"] for p in old["papers"] if p["first_publication_date"] < review["window"][0]]
    excluded = [item["paper_id"] for item in review["scope_exclusions"]]
    assert sorted(retired) == review["retired"] == list(RETIRED)
    assert excluded == list(EXCLUDED)
    before = {p["paper_id"]: p for p in old["papers"]}
    assert all(before[k]["first_publication_date"] >= review["window"][0] for k in excluded)
    common = before.keys() - set(retired + excluded)
    added = [study["paper"] for study in review["added"]]
    assert [p["paper_id"] for p in added] == list(ADDED)
    assert all(p["journal"] == "American Journal of Human Genetics" for p in added)
    for key in ("paper_id", "pmid", "pmcid", "doi"):
        identifiers = {p[key].casefold() for p in old["papers"]}
        assert not identifiers.intersection(p[key].casefold() for p in added)
    assert new["papers"] == [before[k] for k in before if k in common] + added
    supplement = review["supplementary_review"]
    assert (supplement["paper_id"], supplement["tool_id"], supplement["observation_row"]) == ("R015", "limma", 2837)
    assert before["R015"]["pmcid"] == "PMC13364706"
    assert (supplement["primary_version"], supplement["version"], supplement["evidence_type"]) == ("3.46", "3.63.13", "pdf")
    assert (supplement["figure"], supplement["page"]) == ("Supplementary Figure 22", 35)
    assert supplement["source_file"] == "41588_2026_2646_MOESM1_ESM.pdf"
    assert supplement["source_url"] == "https://pmc-oa-opendata.s3.amazonaws.com/PMC13364706.1/" + supplement["source_file"] + "#page=35"
    assert supplement["sha256"] == "85d5bb4f5eaff11b1c0687abcddf158af590dab1c90e56f154a2391ab8438f26"
    assert supplement["bytes"] == 3927826
    assert supplement["anchor"] == "mean-rank gene set test implemented in the limma R package (v3.63.13)"
    preserved = check_retained(old["records"], new["records"], common, correction=change, supplementary=supplement)
    citations = sum(bool(r["supplementary_url"]) for r in preserved)
    assert len(common) == 245 and len(preserved) == 4236 and citations == 157
    additional_citations = sum(bool(r["supplementary_url"]) for r in new["records"]) - citations
    assert additional_citations == 1
    tail = new["records"][len(preserved):]
    additional = check_appended(tail, review, preserved, new["metadata"])
    incoming = len(tail) - additional
    assert additional == 2 and incoming == 101
    assert {r["paper_id"] for r in tail[:incoming]} == set(ADDED)
    assert not any(r["paper_id"] == "P088" and r["tool_id"] == "prscs" for r in preserved)
    removed = sorted(old["metadata"].keys() - new["metadata"].keys())
    introduced = sorted(new["metadata"].keys() - old["metadata"].keys())
    assert introduced == sorted(t["tool_id"] for t in review["new_tools"])
    for tool in review["new_tools"]:
        item = new["metadata"][tool["tool_id"]]
        assert all(item[k] == tool[k] for k in ("tool", "project_status", "source_publication", "public_source_url"))
    return dict(retired=list(RETIRED), scope_exclusions=excluded, added=list(ADDED), retained_papers=len(common),
                retained_observations=len(preserved), retained_citations=citations, retired_labels=removed,
                added_labels=introduced, added_observations=incoming, additional_observations=additional,
                additional_citations=additional_citations)


def december_23_transition(old, new, review):
    """Check the P172 retirement, the remapped citations and the incoming AJHG article, P195 fusion and P032 enrichment."""
    assert review["previous"] == THIRD and review["window"] == ["2023-12-23", "2026-12-23"]
    assert all(old["tables_sha256"][name] == review["baseline"][name] for name in FILES)
    assert not any(review.get(k) for k in ("scope_exclusions", "summary_correction", "supplementary_review",
                                           "release_review", "qualified_tools", "publish_sources"))
    expired = [p["paper_id"] for p in old["papers"] if p["first_publication_date"] < review["window"][0]]
    assert expired == review["retired"] == ["P172"]
    before = {p["paper_id"]: p for p in old["papers"]}
    assert before["P172"]["pmcid"] == "PMC10806738" and before["P172"]["first_publication_date"] == "2023-12-22"
    study, = review["added"]
    paper = study["paper"]
    assert paper["paper_id"] == "R053" and paper["journal"] == "American Journal of Human Genetics"
    assert (paper["pmcid"], paper["pmid"], paper["doi"], paper["first_publication_date"]) == (
        "PMC12256824", "40555237", "10.1016/j.ajhg.2025.06.001", "2025-06-23")
    xml = study["files"][study["xml"]]
    assert xml["sha256"] == "bb8e92c8f105e151fcfd89b13ade7fc5a6184439d75a17a10fd8803874ccf9d3"
    for key in ("paper_id", "pmid", "pmcid", "doi"):
        assert paper[key].casefold() not in {p[key].casefold() for p in old["papers"]}, key
    common = before.keys() - set(expired)
    assert new["papers"] == [p for p in old["papers"] if p["paper_id"] in common] + [paper]
    preserved = check_retained(old["records"], new["records"], common)
    citations = sum(bool(r["supplementary_url"]) for r in preserved)
    assert len(common) == 249 and len(preserved) == 4328 and citations == 158
    assert len({(r["paper_id"], r["tool_id"]) for r in preserved}) == 3920
    assert len(old["records"]) - len(preserved) == 11
    tail = new["records"][len(preserved):]
    additional = check_appended(tail, review, preserved, new["metadata"])
    assert additional == 14
    incoming = tail[:-additional]
    fusion, enrichment = tail[10:12]
    scripts = tail[12:]
    assert [r["tool_id"] for r in scripts] == [
        "limma", "review-biocparallel", "review-ggrepel", "readxl", "dplyr", "tibble", "tidyr", "readr",
        "deseq2", "rtracklayer", "enrichplot", "stringr"]
    for row in scripts:
        assert row["paper_id"] == "P032" and not row["version"]
        assert row["source_url"] == "https://zenodo.org/records/13924126/files/Statistical_analyses.zip"
        assert row["evidence_kind"] == "released analysis code" and "#L" in row["evidence_section"]
    assert sum(row["paper_id"] == "P032" for row in new["records"]) == 53
    assert len(incoming) == 10 and {r["paper_id"] for r in incoming} == {"R053"}
    assert [r["tool_id"] for r in incoming] == [
        "twosamplemr", "twosamplemr", "review-r", "coloc", "coloc", "deepphewas", "seurat", "umap",
        "zen", "review-locuszoom"]
    introduced = sorted(new["metadata"].keys() - old["metadata"].keys())
    assert introduced == ["deepphewas", "enrichplot", "pathfindr", "snftool", "stringr", "zen"]
    assert before["P032"]["pmcid"] == "PMC11754113"
    assert (enrichment["paper_id"], enrichment["tool_id"], enrichment["version"]) == ("P032", "pathfindr", "1.6.4")
    assert enrichment["source_url"] == "https://pmc-oa-opendata.s3.amazonaws.com/PMC11754113.1/PMC11754113.1.xml"
    assert review["additional_uses"][1]["source_sha256"] == "44df1e91dbc025680203535757e487d29cfe251baab78512eeda7d08aa9c018a"
    assert new["metadata"]["pathfindr"]["project_status"] == "native-subset-validated"
    assert any(r["paper_id"] == "P032" and r["tool_id"] == "clusterprofiler" for r in preserved)
    assert before["P195"]["pmcid"] == "PMC11639096"
    assert (fusion["paper_id"], fusion["tool_id"], fusion["version"]) == ("P195", "snftool", "")
    assert fusion["source_url"] == "https://pmc-oa-opendata.s3.amazonaws.com/PMC11639096.1/PMC11639096.1.xml"
    assert review["additional_uses"][0]["source_sha256"] == "f42adfaae63376a0e3e7dd8c67a92e4032fc806cb606803d4c5062dcff5715d9"
    assert new["metadata"]["snftool"]["project_status"] == "native-subset-validated"
    assert any(r["paper_id"] == "P195" and r["tool_id"] == "umap" for r in preserved)
    assert new["metadata"]["deepphewas"]["project_status"] == "native-subset-validated"
    assert new["metadata"]["zen"]["project_status"] == "missing"
    assert introduced == sorted(t["tool_id"] for t in review["new_tools"])
    for key, prior in old["metadata"].items():
        current = new["metadata"][key]
        assert all(prior[k] == current[k] for k in ("tool", "project_status", "source_publication", "public_source_url"))
    for tool in review["new_tools"]:
        current = new["metadata"][tool["tool_id"]]
        assert all(tool[k] == current[k] for k in ("tool", "project_status", "source_publication", "public_source_url"))
    added_citations = sum(bool(r["supplementary_url"]) for r in tail)
    assert added_citations == 0
    return dict(retired=expired, scope_exclusions=[], added=["R053"], retained_papers=len(common),
                retained_observations=len(preserved), retained_citations=citations, retired_labels=[],
                added_labels=introduced, added_observations=len(incoming), additional_observations=additional,
                additional_citations=added_citations)


def latest_transition(old, new, review):
    """Check the five added uses and two qualified operations against December 23."""
    assert review["previous"] == PREVIOUS and review["window"] == ["2023-12-24", "2026-12-24"]
    assert all(old["tables_sha256"][name] == review["baseline"][name] for name in FILES)
    assert review["added"] == review["retired"] == []
    assert not any(review.get(k) for k in ("scope_exclusions", "summary_correction", "supplementary_review",
                                           "release_review", "publish_sources"))
    vina, graftm = review["qualified_tools"]
    vina_source = "src/main/java/org/jlinalg/cli/VinaCli.java"
    assert vina["tool_id"] == "autodock" and vina["implementation_source"] == vina_source
    assert vina["project_status"] == "upstream-adapter-validated"
    for term in ("Independent Vina 1.1.2", "P006", "O75386, v6", "CID 9903", "poses were unavailable"):
        assert term in vina["scope"]
    graftm_source = "src/main/java/org/jlinalg/cli/GraftMCli.java"
    assert graftm["tool_id"] == "graftm" and graftm["implementation_source"] == graftm_source
    assert graftm["project_status"] == "native-subset-validated"
    for term in ("GraftM 0.14", "classified placement JSON", "taxonomy table", "published counts separately",
                 "P054 reproduction remains pending"):
        assert term in graftm["scope"]
    assert new["papers"] == old["papers"] and len(new["papers"]) == 250
    for name in ("papers.tsv", "version-evidence.tsv"):
        assert new["tables_sha256"][name] == old["tables_sha256"][name]
    paper, = (p for p in new["papers"] if p["paper_id"] == "P191")
    assert (paper["pmcid"], paper["pmid"], paper["doi"]) == (
        "PMC13384252", "42330952", "10.1016/j.ajhg.2026.05.014")
    paper, = (p for p in new["papers"] if p["paper_id"] == "P193")
    assert (paper["pmcid"], paper["pmid"], paper["doi"]) == (
        "PMC12808957", "41192419", "10.1016/j.ajhg.2025.10.002")
    tool, siri, mes = review["new_tools"]
    source = "https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/AouPrsCli.java"
    assert tool == dict(tool_id="aouprs", tool="AoUPRS", project_status="native-subset-validated",
                        source_publication="published", public_source_url=source)
    siri_source = "https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/SiriCli.java"
    assert siri == dict(tool_id="siri", tool="SIRI", project_status="native-subset-validated",
                        source_publication="published", public_source_url=siri_source)
    mes_source = "https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/MaxEntScanCli.java"
    assert mes == dict(tool_id="maxentscan", tool="MaxEntScan", project_status="native-subset-validated",
                       source_publication="published", public_source_url=mes_source)
    assert list(new["metadata"]) == [*old["metadata"], "aouprs", "siri", "maxentscan"]
    candidate = old["metadata"]["autodock"]
    assert candidate == dict(tool_id="autodock", tool="AutoDock Vina", project_status="missing",
                             papers="1", observations="1", source_publication="", public_source_url="-")
    qualified = dict(candidate, project_status="upstream-adapter-validated", source_publication="published",
                     public_source_url="https://github.com/robbyjo/OmicsMatic/blob/main/" + vina_source)
    previous_graftm = old["metadata"]["graftm"]
    assert previous_graftm == dict(tool_id="graftm", tool="GraftM", project_status="missing",
                                   papers="1", observations="1", source_publication="", public_source_url="-")
    classified = dict(previous_graftm, project_status="native-subset-validated", source_publication="published",
                      public_source_url="https://github.com/robbyjo/OmicsMatic/blob/main/" + graftm_source)
    assert new["metadata"] == dict(old["metadata"], autodock=qualified, graftm=classified,
                                   aouprs=dict(tool, papers="1", observations="1"),
                                   siri=dict(siri, papers="1", observations="1"),
                                   maxentscan=dict(mes, papers="3", observations="3"))
    preserved = old["records"].copy()
    # The two joined status fields change. The article record and all version evidence stay fixed.
    original = preserved[52]
    assert (original["paper_id"], original["tool_id"], original["version"]) == ("P006", "autodock", "1.1.2")
    preserved[52] = dict(original, project_status=qualified["project_status"], source_publication="published")
    original = preserved[676]
    assert (original["paper_id"], original["tool_id"], original["version"]) == ("P054", "graftm", "0.14")
    assert "nitrogen-cycle genes" in original["use_summary"] and "Danish" in original["use_summary"]
    preserved[676] = dict(original, project_status=classified["project_status"], source_publication="published")
    assert len(preserved) == 4352 and new["records"][:-5] == preserved
    star, = (r for r in preserved if r["paper_id"] == "P193" and r["tool_id"] == "star")
    assert star["version"] == "2.7.0d" and "SIRI" in star["use_summary"]
    hail, = (r for r in preserved if r["paper_id"] == "P191" and r["tool_id"] == "hail")
    assert hail["version"] == "0.2.130" and "AoUPRS" in hail["use_summary"]
    assert check_appended(new["records"][-5:], review, preserved, new["metadata"]) == 5
    item, retention, *splice = review["additional_uses"]
    assert (item["paper_id"], item["tool_id"], item["version"]) == ("P191", "aouprs", "")
    assert item["evidence_kind"] == "article" and "PGS calculation" in item["evidence_section"]
    assert item["source_url"] == "https://pmc-oa-opendata.s3.amazonaws.com/PMC13384252.2/PMC13384252.2.xml"
    assert item["source_sha256"] == "96a1c141fa2f7cf63772f032d05ad87481bacdd79ead0b9c3ecdbcb7236f61ad"
    assert (retention["paper_id"], retention["tool_id"], retention["version"]) == ("P193", "siri", "")
    assert retention["evidence_kind"] == "article" and "paragraphs 6, 7 and 13" in retention["evidence_section"]
    assert retention["source_url"] == "https://pmc-oa-opendata.s3.amazonaws.com/PMC12808957.1/PMC12808957.1.xml"
    assert retention["source_sha256"] == "c6ed664e11e3e118dd8eda5db826ca7afe87613dce0cce6817700881f7839708"
    expected = [
        ("P175", "PMC13504339", "12", "VEP", "775c8c04cb014e3c8f88d773fe7edd96586a19e16ff44a10488a704b47951528"),
        ("P193", "PMC12808957", "10 and 23", "rs2335521", retention["source_sha256"]),
        ("P206", "PMC11568752", "12", "SpliceAI", "61532cc75b29313ea0a7424eed1366098d0831f78438e71d070879871713a630"),
    ]
    for record, (paper_id, pmcid, location, term, checksum) in zip(splice, expected, strict=True):
        assert (record["paper_id"], record["tool_id"], record["version"]) == (paper_id, "maxentscan", "")
        assert record["evidence_kind"] == "article" and record["evidence_section"].endswith(" " + location)
        assert record["source_file"] == paper_id + ".xml" and record["source_sha256"] == checksum
        assert record["source_url"] == f"https://pmc-oa-opendata.s3.amazonaws.com/{pmcid}.1/{pmcid}.1.xml"
        assert term in record["use"]
    assert [r["observation_row"] for r in new["records"][-5:]] == ["4353", "4354", "4355", "4356", "4357"]
    citations = sum(bool(r["supplementary_url"]) for r in preserved)
    assert citations == 158
    return dict(retired=[], scope_exclusions=[], added=[], retained_papers=len(new["papers"]),
                retained_observations=len(preserved), retained_citations=citations, retired_labels=[],
                added_labels=["aouprs", "maxentscan", "siri"], qualified_labels=["autodock", "graftm"],
                added_observations=0, additional_observations=5,
                additional_citations=0)


def same_export(root, stamp, left, right):
    """Compare the CLI data outputs byte for byte across catalog selection modes."""
    for name in ("papers.tsv", "observations.tsv", "tools.tsv", "skipped.tsv", "summary.tsv"):
        a = root / f"{stamp}-{left}" / name
        b = root / f"{stamp}-{right}" / name
        assert a.read_bytes() == b.read_bytes(), (stamp, left, right, name)


def check_results(dest, expected, data, stderr, origin, warning):
    assert read(dest / "observations.tsv") == expected, dest.name
    paper_ids = {r["paper_id"] for r in expected}
    assert read(dest / "papers.tsv") == [p for p in data["papers"] if p["paper_id"] in paper_ids]
    uses_per_tool = collections.Counter(r["tool_id"] for r in expected)
    links = {(r["paper_id"], r["tool_id"]) for r in expected}
    papers_per_tool = collections.Counter(t for _, t in links)
    selected = read(dest / "tools.tsv")
    assert [t["tool_id"] for t in selected] == [k for k in data["metadata"] if k in uses_per_tool]
    for t in selected:
        key = t["tool_id"]
        assert t["next_step"].strip()
        if key == "graftm":
            if t["project_status"] == "native-subset-validated":
                for term in ("graftm classify", "GraftM 0.14", "classified placement JSON", "taxonomy table",
                             "Skip classification", "graftm abundance", "published P054 nitrogen-cycle counts",
                             "placement engine", "P054 reproduction remains pending", "docs/literature/graftm.md"):
                    assert term in t["next_step"]
            else:
                assert t["project_status"] == "missing"
                assert "graftm classify" not in t["next_step"] and "graftm abundance" not in t["next_step"]
        if key == "autodock":
            if t["project_status"] == "upstream-adapter-validated":
                for term in ("vina p006 --inputs DIR --executable PATH --out NEW", "independent Vina 1.1.2",
                             "O75386, v6", "CID 9903", "poses were unavailable", "Skip", "docs/literature/vina.md"):
                    assert term in t["next_step"]
            else:
                assert t["project_status"] == "missing" and "vina p006" not in t["next_step"]
        if key == "maxentscan":
            assert t["project_status"] == "native-subset-validated"
            for term in ("study-stats maxentscan", "model files", "donor", "acceptor", "docs/literature/maxentscan.md"):
                assert term in t["next_step"]
        if key == "siri":
            assert t["project_status"] == "native-subset-validated"
            for term in ("study-stats siri", "--lib", "--anchor", "intron.PI.txt", "U-only", "docs/literature/siri.md"):
                assert term in t["next_step"]
        if key == "aouprs":
            assert t["project_status"] == "native-subset-validated"
            for term in ("prs-validation aouprs", "prs-validation calibrate", "docs/literature/aouprs.md"):
                assert term in t["next_step"]
        if key in ("enrichplot", "stringr"):
            method = "gseaplot" if key == "enrichplot" else "str-extract"
            assert "enrichment-tools " + method in t["next_step"]
            assert "docs/literature/gseaplot.md" in t["next_step"]
        if key == "regenie":
            assert "--sex-specific" in t["next_step"] and "LOCO row 23" in t["next_step"]
            assert "docs/literature/regenie-x.md" in t["next_step"]
            assert "docs/literature/regenie-bgen.md" in t["next_step"]
            assert "docs/literature/regenie-nonadditive.md" in t["next_step"]
            assert "docs/literature/regenie-qc.md" in t["next_step"]
        if key == "ldsc":
            assert "ldsc-tools h2-cts --scores TSV --counts TSV --tests TSV" in t["next_step"]
            assert "docs/literature/ldsc-seg.md" in t["next_step"]
        if key == "pathfindr":
            for term in ("enrichment-tools pathfindr", "--networks", "--search-jar", "docs/literature/pathfindr.md"):
                assert term in t["next_step"]
        if key == "seurat":
            assert "docs/literature/seurat-groups/features.md" in t["next_step"]
        if key in {"review-sas", "review-tibco-spotfire-s", "review-churchill"}:
            assert "docs/literature/frequency-audit.md" in t["next_step"]
            if key == "review-churchill":
                assert "Skip Churchill execution" in t["next_step"]
        assert int(t["matching_papers"]) == papers_per_tool[key]
        assert int(t["matching_uses"]) == uses_per_tool[key]
        assert all(t[k] == data["metadata"][key][k] for k in ("tool", "project_status", "source_publication",
                                                              "public_source_url"))
    reasons = {"missing": "No validated implementation",
               "needs-project-review": "Reported use needs review", "excluded-by-user": "Excluded by user"}
    skipped = []
    for t in selected:
        reason = ("Pending publication" if t["source_publication"] == "pending publication"
                  else reasons.get(t["project_status"]))
        if reason:
            papers = sorted(p for p, tool in links if tool == t["tool_id"])
            record = {k: t[k] for k in ("tool_id", "tool", "project_status", "matching_papers",
                                        "matching_uses", "next_step")}
            skipped.append(dict(record, skip_reason=reason, paper_ids=",".join(papers)))
    skipped.sort(key=lambda r: (-int(r["matching_papers"]), r["tool_id"]))
    assert read(dest / "skipped.tsv") == skipped, dest.name
    if skipped:
        assert b"skipped.tsv" in stderr and "skipped.tsv" in (dest / "WARNINGS.md").read_text(encoding="utf8")
    totals = dict(papers=len(paper_ids), labels=len(uses_per_tool), observations=len(expected),
                  paper_tool_pairs=len(links),
                  supplementary_citations=sum(bool(r["supplementary_url"]) for r in expected),
                  different_versions=sum(r["version_evidence"] == "different" for r in expected),
                  skip_labels=sum(t["project_status"] in {"missing", "needs-project-review", "excluded-by-user"}
                                  or t["source_publication"] == "pending publication" for t in selected))
    assert {r["metric"]: int(r["value"]) for r in read(dest / "summary.tsv")} == totals
    manifest = (dest / "manifest.yaml").read_text(encoding="utf8")
    assert f"catalog: {origin}" in manifest.splitlines(), dest.name
    for name, digest in data["tables_sha256"].items():
        assert name.replace(".", "_") + "_sha256: " + digest in manifest, name
    if warning:
        assert warning in (dest / "WARNINGS.md").read_text(encoding="utf8") and warning.encode() in stderr
    return totals


def check_searches(command, source, stamp, data, root):
    results = {}
    records = data["records"]
    doi = next(p["doi"] for p in data["papers"] if p["paper_id"] == "R038")
    queries = [
        ("all", [], lambda r: True),
        ("external", ["--catalog", str(source.resolve())], lambda r: True),
        ("maxentscan", ["--id", "maxentscan"], lambda r: r["tool_id"] == "maxentscan"),
        ("p193_siri", ["--paper", "P193", "--id", "siri"],
         lambda r: r["paper_id"] == "P193" and r["tool_id"] == "siri"),
        ("p191_aouprs", ["--paper", "P191", "--id", "aouprs"],
         lambda r: r["paper_id"] == "P191" and r["tool_id"] == "aouprs"),
        ("p010_features", ["--paper", "P010", "--id", "seurat"],
         lambda r: r["paper_id"] == "P010" and r["tool_id"] == "seurat"),
        ("p031_features", ["--paper", "P031", "--id", "seurat"],
         lambda r: r["paper_id"] == "P031" and r["tool_id"] == "seurat"),
        ("p093_features", ["--paper", "P093", "--id", "seurat"],
         lambda r: r["paper_id"] == "P093" and r["tool_id"] == "seurat"),
        ("p096_features", ["--paper", "P096", "--id", "seurat"],
         lambda r: r["paper_id"] == "P096" and r["tool_id"] == "seurat"),
        ("r006_frequencies", ["--paper", "R006", "--id", "review-sas"],
         lambda r: r["paper_id"] == "R006" and r["tool_id"] == "review-sas"),
        ("r006_churchill", ["--paper", "R006", "--id", "review-churchill"],
         lambda r: r["paper_id"] == "R006" and r["tool_id"] == "review-churchill"),
        ("deseq2", ["--id", "deseq2"], lambda r: r["tool_id"] == "deseq2"),
        ("p013_rlog", ["--paper", "P013", "--id", "deseq2"],
         lambda r: r["paper_id"] == "P013" and r["tool_id"] == "deseq2"),
        ("p046_rlog", ["--paper", "P046", "--id", "deseq2"],
         lambda r: r["paper_id"] == "P046" and r["tool_id"] == "deseq2"),
        ("p049_rlog", ["--paper", "P049", "--id", "deseq2"],
         lambda r: r["paper_id"] == "P049" and r["tool_id"] == "deseq2"),
        ("p220_rlog", ["--paper", "P220", "--id", "deseq2"],
         lambda r: r["paper_id"] == "P220" and r["tool_id"] == "deseq2"),
        ("limma", ["--id", "limma"], lambda r: r["tool_id"] == "limma"),
        ("p046_limma", ["--paper", "P046", "--id", "limma"],
         lambda r: r["paper_id"] == "P046" and r["tool_id"] == "limma"),
        ("p168_limma", ["--paper", "P168", "--id", "limma"],
         lambda r: r["paper_id"] == "P168" and r["tool_id"] == "limma"),
        ("p201_limma", ["--paper", "P201", "--id", "limma"],
         lambda r: r["paper_id"] == "P201" and r["tool_id"] == "limma"),
        ("edger", ["--id", "edger"], lambda r: r["tool_id"] == "edger"),
        ("p237_edger", ["--paper", "P237", "--id", "edger"],
         lambda r: r["paper_id"] == "P237" and r["tool_id"] == "edger"),
        ("p212_metal", ["--paper", "P212", "--id", "metal"],
         lambda r: r["paper_id"] == "P212" and r["tool_id"] == "metal"),
        ("p212_apex", ["--paper", "P212", "--id", "apex"],
         lambda r: r["paper_id"] == "P212" and r["tool_id"] == "apex"),
        ("p107_metal", ["--paper", "P107", "--id", "metal"],
         lambda r: r["paper_id"] == "P107" and r["tool_id"] == "metal"),
        ("metal", ["--id", "metal"], lambda r: r["tool_id"] == "metal"),
        ("p032_enrichplot", ["--paper", "P032", "--id", "enrichplot"],
         lambda r: r["paper_id"] == "P032" and r["tool_id"] == "enrichplot"),
        ("p032_stringr", ["--paper", "P032", "--id", "stringr"],
         lambda r: r["paper_id"] == "P032" and r["tool_id"] == "stringr"),
        ("p032_roles", ["--paper", "P032"], lambda r: r["paper_id"] == "P032"),
        ("p032_pathfindr", ["--paper", "P032", "--id", "pathfindr", "--edition", "1.6.4"],
         lambda r: r["paper_id"] == "P032" and r["tool_id"] == "pathfindr" and r["version"] == "1.6.4"),
        ("p195_snf", ["--paper", "P195", "--id", "snftool"],
         lambda r: r["paper_id"] == "P195" and r["tool_id"] == "snftool"),
        ("p247", ["--paper", "P247"], lambda r: r["paper_id"] == "P247"),
        ("p247_external", ["--catalog", str(source.resolve()), "--paper", "P247"],
         lambda r: r["paper_id"] == "P247"),
        ("versions", ["--paper", "https://doi.org/" + doi, "--edition", "2.00a6LM", "--id", "plink2"],
         lambda r: r["paper_id"] == "R038" and r["tool_id"] == "plink2"
         and "2.00a6LM" in (r["version"], r["supplementary_version"])),
        ("missing", ["--status", "missing"], lambda r: r["project_status"] == "missing"),
        ("ambiguous", ["--tool", "CICERO"], lambda r: r["tool"].lower() == "cicero"),
        ("licensed", ["--id", "review-gurobi"], lambda r: r["tool_id"] == "review-gurobi"),
        ("exact", ["--tool", "PLINK"], lambda r: r["tool"] == "PLINK"),
        ("none", ["--search", "absent-test-phrase-42376"], lambda r: False),
        ("retired", ["--paper", "P017"], lambda r: r["paper_id"] == "P017"),
        ("retired_tool", ["--id", "hyphy", "--edition", "2.5.14"], lambda r: r["tool_id"] == "hyphy"
         and "2.5.14" in (r["version"], r["supplementary_version"])),
        ("new_study", ["--paper", "PMC12443626"], lambda r: r["paper_id"] == "R047")
    ]
    if stamp != FIRST:
        queries.append(("explicit", ["--snapshot", stamp], lambda r: True))
    if stamp >= PREVIOUS:
        queries.append(("p130_missing", ["--paper", "P130", "--id", "plink"],
                        lambda r: r["paper_id"] == "P130" and r["tool_id"] == "plink"))
        queries.append(("p130_psam", ["--paper", "P130", "--id", "plink2"],
                        lambda r: r["paper_id"] == "P130" and r["tool_id"] == "plink2"))
        queries.append(("p130_second_ids", ["--paper", "P130", "--id", "data-table"],
                        lambda r: r["paper_id"] == "P130" and r["tool_id"] == "data-table"))
        queries.append(("p130_king", ["--paper", "P130", "--id", "king"],
                        lambda r: r["paper_id"] == "P130" and r["tool_id"] == "king"))
        queries.append(("p168_king", ["--paper", "P168", "--id", "king"],
                        lambda r: r["paper_id"] == "P168" and r["tool_id"] == "king"))
        for key, paper, tool in (("p192_sex", "P192", "plink"), ("p203_sex", "P203", "plink"),
                                 ("p019_sex", "P019", "plink"), ("r039_sex", "R039", "plink"),
                                 ("r039_ricopili", "R039", "review-ricopili")):
            queries.append((key, ["--paper", paper, "--id", tool],
                            lambda r, p=paper, t=tool: r["paper_id"] == p and r["tool_id"] == t))
        queries.append(("pcair_family", ["--id", "review-pc-air"],
                        lambda r: r["tool_id"] == "review-pc-air"))
        queries.append(("pcair_genesis", ["--id", "genesis"],
                        lambda r: r["tool_id"] == "genesis"))
        queries.append(("p191_calibration", ["--paper", "P191", "--id", "hail"],
                        lambda r: r["paper_id"] == "P191" and r["tool_id"] == "hail"))
        queries.append(("p191_pca", ["--paper", "P191", "--id", "plink2"],
                        lambda r: r["paper_id"] == "P191" and r["tool_id"] == "plink2"))
        queries.append(("p249_pca", ["--paper", "P249", "--id", "plink2"],
                        lambda r: r["paper_id"] == "P249" and r["tool_id"] == "plink2"))
        queries.append(("p073_pca", ["--paper", "P073", "--id", "plink"],
                        lambda r: r["paper_id"] == "P073" and r["tool_id"] == "plink"))
        queries.append(("p073_bars", ["--paper", "P073", "--id", "ggplot2"],
                        lambda r: r["paper_id"] == "P073" and r["tool_id"] == "ggplot2"))
        queries.append(("p032_gtf", ["--paper", "P032", "--id", "rtracklayer"],
                        lambda r: r["paper_id"] == "P032" and r["tool_id"] == "rtracklayer"))
        queries.append(("p032_pca", ["--paper", "P032", "--id", "deseq2"],
                        lambda r: r["paper_id"] == "P032" and r["tool_id"] == "deseq2"))
    retired, added = {
        THIRD: (RETIRED + EXCLUDED, ADDED),
        PREVIOUS: (("P172",), ("R053",)),
        CURRENT: (("P172",), ("R053",)),
    }.get(stamp, ((), ()))
    for paper in retired + added:
        pick = lambda r, p=paper: r["paper_id"] == p
        flags = ["--paper", paper]
        queries.append((paper, flags, pick))
        queries.append((paper + "_external", ["--catalog", str(source.resolve()), *flags], pick))
    for key, paper, tool, token in (
        ("dcm_prscs", "P088", "prscs", "2022-11"),
        ("mito_mgatk", "P144", "mgatk", "0.7.0"),
        ("maxquant_dda", "P014", "maxquant", "2.5.1.0"),
        ("maxquant_tmt", "P144", "maxquant", "1.6.14.0"),
        ("module", "P014", "maxdia", "2.5.1.0"),
        ("limma_first", "P086", "limma", "3.58.1"),
        ("limma_second", "P086", "limma", "3.50.3"),
        ("limma_methods", "R015", "limma", "3.46"),
        ("limma_figure", "R015", "limma", "3.63.13"),
        ("workflow_pin", "P036", "sambamba", "1.0"),
        ("code_release", "P216", "mosdepth", "0.3.3"),
        ("binary_path", "R037", "review-impute5", "1.1.5"),
        ("form", "R041", "review-peacok", "1.0.7"),
        ("published_model", "P107", "review-metafor", "4.6.0"),
        ("runtime_spelling", "P107", "review-metafor", "4.6-0"),
        ("partial", "P144", "maxquant", "1.6.14"),
    ):
        flags = ["--id", tool, "--paper", paper, "--release", token]
        select = lambda r, p=paper, t=tool, v=token: (
            r["paper_id"] == p and r["tool_id"] == t and
            any(entry.split(" (")[0] == v for field in ("version", "supplementary_version")
                for entry in r[field].split(", ")))
        queries.append((key, flags, select))
    warnings = {"licensed": "GRB_LICENSE_FILE", "ambiguous": "Multiple IDs", "all": "different version strings"}
    if stamp >= THIRD:
        warnings.update(limma_methods="different version strings", limma_figure="different version strings")
    for name, flags, select in queries:
        dest = root / f"{stamp}-{name}"
        external = "--catalog" in flags
        if stamp != CURRENT and not external and "--snapshot" not in flags:
            flags = ["--snapshot", stamp, *flags]
        p = subprocess.run([*command, "--out", dest, *flags, "--no-config", "--no-log"],
                           cwd=root, capture_output=True, timeout=90)
        if p.returncode:
            raise RuntimeError(p.stderr.decode(errors="replace")[-600:])
        expected = [r for r in records if select(r)]
        origin = "local" if external else "bundled-" + stamp
        warning = warnings.get(name) if expected else "No matches"
        results[name] = check_results(dest, expected, data, p.stderr, origin, warning)
    for name in ("maxquant_dda", "maxquant_tmt", "limma_first", "limma_second", "workflow_pin",
                 "code_release", "binary_path", "form"):
        assert results[name]["observations"] == int(stamp != FIRST), (stamp, name)
    for name in ("dcm_prscs", "mito_mgatk"):
        assert results[name]["observations"] == int(stamp >= THIRD), (stamp, name)
        assert results[name]["paper_tool_pairs"] == int(stamp >= THIRD), (stamp, name)
    assert results["limma_methods"]["observations"] == 1
    assert results["limma_figure"]["observations"] == int(stamp >= THIRD)
    for name in ("limma_methods", "limma_figure"):
        assert results[name]["different_versions"] == results[name]["supplementary_citations"] == int(stamp >= THIRD)
    if stamp >= THIRD:
        same_export(root, stamp, "limma_methods", "limma_figure")
    # P107 has a separate, already cited article observation in all editions.
    assert results["published_model"]["observations"] == 1 + int(stamp != FIRST)
    assert results["published_model"]["paper_tool_pairs"] == 1
    for name in ("module", "runtime_spelling", "partial"):
        assert results[name]["observations"] == 0, (stamp, name)
    for name in ("p032_enrichplot", "p032_stringr"):
        assert results[name]["observations"] == results[name]["paper_tool_pairs"] == int(stamp >= PREVIOUS)
    if stamp >= PREVIOUS:
        for key, count in (("pcair_family", 2), ("pcair_genesis", 6)):
            assert results[key]["observations"] == results[key]["paper_tool_pairs"] == count
        for key in ("p191_calibration", "p192_sex", "p203_sex", "p019_sex", "r039_sex", "r039_ricopili", "p191_pca", "p249_pca", "p073_pca", "p130_king", "p168_king", "p130_second_ids", "p130_missing", "p130_psam"):
            assert results[key]["observations"] == results[key]["paper_tool_pairs"] == 1
        assert results["p073_bars"]["observations"] == 1
        assert results["p073_bars"]["paper_tool_pairs"] == 1
        assert results["p032_gtf"]["observations"] == 2
        assert results["p032_gtf"]["paper_tool_pairs"] == 1
        assert results["p032_pca"]["observations"] == 2
        assert results["p032_pca"]["paper_tool_pairs"] == 1
        assert results["p032_roles"]["observations"] == 53
        assert results["p032_roles"]["paper_tool_pairs"] == 51
    assert results["p032_pathfindr"]["observations"] == int(stamp >= PREVIOUS)
    assert results["p032_pathfindr"]["paper_tool_pairs"] == int(stamp >= PREVIOUS)
    assert results["p195_snf"]["observations"] == int(stamp >= PREVIOUS)
    assert results["p195_snf"]["paper_tool_pairs"] == int(stamp >= PREVIOUS)
    assert results["all"] == results["external"]
    assert results["p247"] == results["p247_external"]
    assert results["retired_tool"]["observations"] == (1 if stamp == FIRST else 0)
    same_export(root, stamp, "all", "external")
    same_export(root, stamp, "p247", "p247_external")
    if stamp != FIRST:
        same_export(root, stamp, "all", "explicit")
    for paper in retired + added:
        assert results[paper]["papers"] == int(paper in added), paper
        same_export(root, stamp, paper, paper + "_external")
    count = int(stamp == CURRENT)
    assert results["p191_aouprs"] == dict(papers=count, labels=count, observations=count, paper_tool_pairs=count,
                                           supplementary_citations=0, different_versions=0, skip_labels=0)
    assert results["p193_siri"] == dict(papers=count, labels=count, observations=count, paper_tool_pairs=count,
                                         supplementary_citations=0, different_versions=0, skip_labels=0)
    assert results["maxentscan"] == dict(papers=3*count, labels=count, observations=3*count, paper_tool_pairs=3*count,
                                         supplementary_citations=0, different_versions=0, skip_labels=0)
    if stamp == CURRENT:
        assert results["all"] == dict(papers=250, labels=1046, observations=4357, paper_tool_pairs=3945,
                                      supplementary_citations=158, different_versions=8, skip_labels=20)
    if stamp == PREVIOUS:
        assert results["all"] == dict(papers=250, labels=1043, observations=4352, paper_tool_pairs=3940,
                                      supplementary_citations=158, different_versions=8, skip_labels=22)
    if stamp >= PREVIOUS:
        assert results["R053"] == dict(papers=1, labels=8, observations=10, paper_tool_pairs=8,
                                       supplementary_citations=0, different_versions=0, skip_labels=1)
    return dict(snapshot=stamp, tables_sha256=data["tables_sha256"],
                version_evidence=dict(collections.Counter(r["version_evidence"] for r in records)), queries=results)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions by running without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parents[1] / f"catalog-{CURRENT}")
    parser.add_argument("--previous-source", type=Path, help=f"Defaults to the catalog-{PREVIOUS} sibling of --source")
    parser.add_argument("--third-source", type=Path, help=f"Defaults to the catalog-{THIRD} sibling of --source")
    parser.add_argument("--second-source", type=Path, help=f"Defaults to the catalog-{SECOND} sibling of --source")
    parser.add_argument("--first-source", type=Path, help=f"Defaults to the catalog-{FIRST} sibling of --source")
    opts = parser.parse_args()
    first_source = opts.first_source or opts.source.resolve().with_name(f"catalog-{FIRST}")
    second_source = opts.second_source or opts.source.resolve().with_name(f"catalog-{SECOND}")
    third_source = opts.third_source or opts.source.resolve().with_name(f"catalog-{THIRD}")
    previous_source = opts.previous_source or opts.source.resolve().with_name(f"catalog-{PREVIOUS}")
    jar = opts.jar.resolve(strict=True)
    with zipfile.ZipFile(jar) as archive:
        first = snapshot(archive, first_source, FIRST)
        second = snapshot(archive, second_source, SECOND)
        third = snapshot(archive, third_source, THIRD)
        previous = snapshot(archive, previous_source, PREVIOUS)
        new = snapshot(archive, opts.source, CURRENT)
    review = json.loads((second_source / "review.json").read_bytes())
    version_file = second_source / "release-review.tsv"
    assert hashlib.sha256(version_file.read_bytes()).hexdigest() == review["release_review"]["sha256"]
    releases = read(version_file)
    assert len(releases) == review["release_review"]["anchors"] == 157
    assert len({r["observation_row"] for r in releases}) == review["release_review"]["observations"] == 149
    first_change = transition(first, second, review, releases)
    second_change = december_21_transition(second, third, json.loads((third_source / "review.json").read_bytes()))
    third_change = december_23_transition(third, previous, json.loads((previous_source / "review.json").read_bytes()))
    change = latest_transition(previous, new, json.loads((opts.source / "review.json").read_bytes()))
    command = [opts.java, "-jar", jar, "omics-catalog", "search"]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        report = check_searches(command, first_source, FIRST, first, root)
        for source, stamp, data, delta in (
                (second_source, SECOND, second, first_change),
                (third_source, THIRD, third, second_change),
                (previous_source, PREVIOUS, previous, third_change),
                (opts.source, CURRENT, new, change)):
            report = dict(check_searches(command, source, stamp, data, root), previous=report, transition=delta)
        for name, flags in [("unknown", ["--snapshot", "20261219"]),
                            ("conflict", ["--snapshot", FIRST, "--catalog", str(opts.source.resolve())])]:
            dest = root / name
            p = subprocess.run([*command, "--out", dest, *flags, "--no-config", "--no-log"],
                               cwd=root, capture_output=True, timeout=90)
            assert p.returncode == 2 and b"FAIL2" in p.stderr and not list(dest.glob("*.tsv")), name
    with jar.open("rb") as f:
        report["jar_sha256"] = hashlib.file_digest(f, "sha256").hexdigest()
    with opts.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
