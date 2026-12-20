"""Compare both bundled catalog snapshots with the public tables and offline CLI results."""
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


PREVIOUS = "20261215"
CURRENT = "20261220"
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
    assert collections.Counter(p["journal"] for p in papers) == {
        "Nature": 66, "Nature Genetics": 104, "American Journal of Human Genetics": 80}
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


def transition(old, new):
    before, after = [{p["paper_id"]: p for p in s["papers"]} for s in (old, new)]
    assert before.keys() - after.keys() == {"P017"} and after.keys() - before.keys() == {"R047"}
    assert before["P017"]["pmcid"] == "PMC10849945"
    assert after["R047"]["pmcid"] == "PMC12443626" and after["R047"]["journal"] == "Nature"
    common = before.keys() & after.keys()
    assert all(before[k] == after[k] for k in common)
    assert len(old["records"]) == 4174 and len(old["metadata"]) == 997
    assert sum(bool(r["supplementary_url"]) for r in old["records"]) == 125
    p017 = [r for r in old["records"] if r["paper_id"] == "P017" and r["tool_id"] in {"hyphy", "fasttree", "ete3"}]
    assert [(r["tool_id"], r["supplementary_version"], r["version_evidence"]) for r in p017] == [
        ("hyphy", "2.5.14", "supplement-only"), ("fasttree", "2.1", "different"), ("ete3", "3.1.2", "supplement-only")]
    assert all(r["supplementary_type"] == "pdf" and r["supplementary_url"].endswith(
        "/PMC10849945.1/41586_2023_6955_MOESM1_ESM.pdf#page=1") for r in p017)
    # A paper may report multiple uses of the same tool. Compare full observations
    # with their attached citations, ignoring only row numbers and implementation state.
    def retained(s):
        ignore = {"observation_row", "project_status", "source_publication"}
        return collections.Counter(tuple(sorted((k, v) for k, v in r.items() if k not in ignore))
                                   for r in s["records"] if r["paper_id"] in common)

    preserved = retained(old)
    assert preserved == retained(new), "A retained use or its supplementary citation changed"
    citations = sum(bool(r["supplementary_url"]) for r in old["records"] if r["paper_id"] in common)
    removed = sorted(old["metadata"].keys() - new["metadata"].keys())
    assert preserved.total() == 4163 and citations == 122
    assert removed == ["alistat", "ete3", "fasttree", "hyphy", "prokka"], removed
    return dict(retired="P017", added="R047", retained_papers=len(common),
                retained_observations=preserved.total(), retained_citations=citations, retired_labels=removed)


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
        assert int(t["matching_papers"]) == papers_per_tool[key]
        assert int(t["matching_uses"]) == uses_per_tool[key]
        assert all(t[k] == data["metadata"][key][k] for k in ("tool", "project_status", "source_publication",
                                                              "public_source_url"))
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
    if stamp == CURRENT:
        queries.append(("explicit", ["--snapshot", stamp], lambda r: True))
    warnings = {"licensed": "GRB_LICENSE_FILE", "ambiguous": "Multiple IDs", "all": "different version strings"}
    for name, flags, select in queries:
        dest = root / f"{stamp}-{name}"
        if stamp == PREVIOUS and name != "external":
            flags = ["--snapshot", stamp, *flags]
        p = subprocess.run([*command, "--out", dest, *flags, "--no-config", "--no-log"],
                           cwd=root, capture_output=True, timeout=90)
        if p.returncode:
            raise RuntimeError(p.stderr.decode(errors="replace")[-600:])
        expected = [r for r in records if select(r)]
        origin = "local" if name == "external" else "bundled-" + stamp
        warning = warnings.get(name) if expected else "No matches"
        results[name] = check_results(dest, expected, data, p.stderr, origin, warning)
    assert results["all"] == results["external"]
    assert results["retired_tool"]["observations"] == (1 if stamp == PREVIOUS else 0)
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
    opts = parser.parse_args()
    previous_source = opts.previous_source or opts.source.resolve().with_name(f"catalog-{PREVIOUS}")
    jar = opts.jar.resolve(strict=True)
    with zipfile.ZipFile(jar) as archive:
        old = snapshot(archive, previous_source, PREVIOUS)
        new = snapshot(archive, opts.source, CURRENT)
    change = transition(old, new)
    command = [opts.java, "-jar", jar, "omics-catalog", "search"]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        report = check_searches(command, opts.source, CURRENT, new, root)
        report["previous"] = check_searches(command, previous_source, PREVIOUS, old, root)
        for name, flags in [("unknown", ["--snapshot", "20261219"]),
                            ("conflict", ["--snapshot", PREVIOUS, "--catalog", str(opts.source.resolve())])]:
            dest = root / name
            p = subprocess.run([*command, "--out", dest, *flags, "--no-config", "--no-log"],
                               cwd=root, capture_output=True, timeout=90)
            assert p.returncode == 2 and b"FAIL2" in p.stderr and not list(dest.glob("*.tsv")), name
    report["transition"] = change
    with jar.open("rb") as f:
        report["jar_sha256"] = hashlib.file_digest(f, "sha256").hexdigest()
    with opts.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
