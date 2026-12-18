"""Independent comparison of the packaged offline search with the four public tables."""
import argparse
import collections
import csv
import hashlib
import json
import subprocess
import tempfile
import zipfile
from pathlib import Path


def read(p):
    with p.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions by running without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--source", type=Path, default=Path(__file__).resolve().parents[1] / "catalog-20261215")
    opts = parser.parse_args()
    jar = opts.jar.resolve(strict=True)
    files = ["papers.tsv", "tool-uses.tsv", "version-evidence.tsv", "implementation-status.tsv"]
    hashes = {}
    with zipfile.ZipFile(jar) as z:
        for name in files:
            key = "org/jlinalg/catalog-20261215/" + name
            assert z.namelist().count(key) == 1
            b = (opts.source / name).read_bytes()
            assert z.read(key) == b
            hashes[name] = hashlib.sha256(b).hexdigest()
    papers, uses, evidence, tools = [read(opts.source / name) for name in files]
    metadata = {t["tool_id"]: t for t in tools}
    versions = {int(v["observation_row"]): v for v in evidence}
    assert len(versions) == len(evidence)
    records = []
    for i, u in enumerate(uses, 1):
        v = versions.get(i)
        t = metadata[u["tool_id"]]
        if v is not None:
            assert all(u[k] == v[k] for k in ("paper_id", "tool_id", "tool"))
        state = ("no-supplement" if v is None else "supplement-only" if not u["version"]
                 else "same" if u["version"] == v["version"] else "different")
        records.append(dict(u, observation_row=str(i), supplementary_version=v["version"] if v else "",
                            supplementary_type=v["evidence_type"] if v else "",
                            supplementary_url=v["source_url"] if v else "", version_evidence=state,
                            project_status=t["project_status"], source_publication=t["source_publication"]))
    p017 = [r for r in records if r["paper_id"] == "P017" and r["tool_id"] in {"hyphy", "fasttree", "ete3"}]
    assert [(r["tool_id"], r["supplementary_version"], r["version_evidence"]) for r in p017] == [
        ("hyphy", "2.5.14", "supplement-only"), ("fasttree", "2.1", "different"), ("ete3", "3.1.2", "supplement-only")]
    assert all(r["supplementary_type"] == "pdf" and r["supplementary_url"].endswith(
        "/PMC10849945.1/41586_2023_6955_MOESM1_ESM.pdf#page=1") for r in p017)
    results = {}
    doi = next(p["doi"] for p in papers if p["paper_id"] == "R038")
    queries = [
        ("all", [], lambda r: True),
        ("external", ["--catalog", str(opts.source.resolve())], lambda r: True),
        ("versions", ["--paper", "https://doi.org/" + doi, "--edition", "2.00a6LM", "--id", "plink2"],
         lambda r: r["paper_id"] == "R038" and r["tool_id"] == "plink2"
         and "2.00a6LM" in (r["version"], r["supplementary_version"])),
        ("missing", ["--status", "missing"], lambda r: r["project_status"] == "missing"),
        ("ambiguous", ["--tool", "CICERO"], lambda r: r["tool"].lower() == "cicero"),
        ("licensed", ["--id", "review-gurobi"], lambda r: r["tool_id"] == "review-gurobi"),
        ("exact", ["--tool", "PLINK"], lambda r: r["tool"] == "PLINK"),
        ("none", ["--search", "absent-test-phrase-42376"], lambda r: False)
    ]
    with tempfile.TemporaryDirectory() as root:
        for name, flags, select in queries:
            dest = Path(root) / name
            p = subprocess.run([opts.java, "-jar", jar, "omics-catalog", "search", "--out", dest,
                                *flags, "--no-config", "--no-log"], cwd=root, capture_output=True, timeout=90)
            if p.returncode:
                raise RuntimeError(p.stderr.decode(errors="replace")[-600:])
            expected = [r for r in records if select(r)]
            assert read(dest / "observations.tsv") == expected
            paper_ids = {r["paper_id"] for r in expected}
            assert read(dest / "papers.tsv") == [p for p in papers if p["paper_id"] in paper_ids]
            uses_per_tool = collections.Counter(r["tool_id"] for r in expected)
            links = {(r["paper_id"], r["tool_id"]) for r in expected}
            papers_per_tool = collections.Counter(t for _, t in links)
            selected = read(dest / "tools.tsv")
            assert len(selected) == len(uses_per_tool) and {t["tool_id"] for t in selected} == uses_per_tool.keys()
            for t in selected:
                key = t["tool_id"]
                assert t["next_step"].strip()
                assert int(t["matching_papers"]) == papers_per_tool[key]
                assert int(t["matching_uses"]) == uses_per_tool[key]
                assert all(t[k] == metadata[key][k] for k in ("tool", "project_status", "source_publication",
                                                              "public_source_url"))
            totals = dict(papers=len(paper_ids), labels=len(uses_per_tool), observations=len(expected),
                          paper_tool_pairs=len(links),
                          supplementary_citations=sum(bool(r["supplementary_url"]) for r in expected),
                          different_versions=sum(r["version_evidence"] == "different" for r in expected),
                          skip_labels=sum(t["project_status"] in {"missing", "needs-project-review", "excluded-by-user"}
                                          or t["source_publication"] == "pending publication" for t in selected))
            assert {r["metric"]: int(r["value"]) for r in read(dest / "summary.tsv")} == totals
            if name in {"licensed", "ambiguous", "none", "all"}:
                msg = {"licensed": "GRB_LICENSE_FILE", "ambiguous": "Multiple IDs", "none": "No matches",
                       "all": "different version strings"}[name]
                assert msg in (dest / "WARNINGS.md").read_text(encoding="utf8") and msg.encode() in p.stderr
            results[name] = totals
    report = dict(jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(), tables_sha256=hashes,
                  version_evidence=dict(collections.Counter(r["version_evidence"] for r in records)), queries=results)
    with opts.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
