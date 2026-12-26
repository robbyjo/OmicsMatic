#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify packaged paper-method links and the optional PMC paragraph anchors."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parents[2]
SNAPSHOT = "catalog-20261225-r16"
TABLES = ROOT / "docs/literature" / SNAPSHOT
INDEX = "org/jlinalg/" + SNAPSHOT + "/methods.tsv"
RESOURCE = ROOT / "src/main/resources" / INDEX
RECORD = TABLES.parent / "catalog-methods.json"


def check(ok, error):
    if not ok:
        raise ValueError(error)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def evidence(record, rows):
    from concurrent.futures import ThreadPoolExecutor

    def verify(item):
        paper, original = item
        url = original["url"]
        check(url.startswith("https://pmc-oa-opendata.s3.amazonaws.com/" + original["pmcid"] + "."),
              "unexpected source")
        with urllib.request.urlopen(url, timeout=45) as response:
            data = response.read()
        check(sha(data) == original["sha256"], paper + " XML changed")
        paragraphs = ET.fromstring(data).findall("./body//p")
        seen = set()
        for row in rows:
            if paper == row["paper_id"]:
                n = int(row["body_paragraph"])
                normal = " ".join("".join(paragraphs[n].itertext()).split())
                check(sha(normal.encode()) == row["paragraph_sha256"], f"{paper} paragraph {n}")
                seen.add(n)
        return len(seen)

    with ThreadPoolExecutor(max_workers=3) as pool:
        return sum(pool.map(verify, record["papers"].items()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--verify-articles", action="store_true", help="Fetch the pinned public PMC XML in memory")
    args = parser.parse_args()
    args.work.mkdir(parents=True, exist_ok=False)
    rows = table(RESOURCE)
    record = json.loads(RECORD.read_text(encoding="utf8"))
    with zipfile.ZipFile(args.jar) as archive:
        check(archive.read(INDEX) == RESOURCE.read_bytes(), "wrong method resource")
        for name, digest in record["catalog_sha256"].items():
            data = archive.read("org/jlinalg/" + SNAPSHOT + "/" + name)
            check(data == (TABLES / name).read_bytes() and sha(data) == digest, name)
        for edition in ("20261226", "20261226-r2"):
            for name in ("papers.tsv", "tool-uses.tsv"):
                current = archive.read(f"org/jlinalg/catalog-{edition}/" + name)
                check(current == (TABLES / name).read_bytes(), f"shared method index mismatch in {edition}/{name}")
    check(sha(RESOURCE.read_bytes()) == record["methods_sha256"], "method review changed")
    papers = {r["paper_id"]: r for r in table(TABLES / "papers.tsv")}
    uses = table(TABLES / "tool-uses.tsv")
    keys = set()
    labels = set()
    for row in rows:
        index = int(row["observation_row"])
        paper = row["paper_id"]
        check(1 <= index <= len(uses), "invalid row")
        use = uses[index - 1]
        check(use["paper_id"] == paper and use["tool_id"] == row["tool_id"], "wrong parent")
        check(record["papers"][paper]["pmcid"] == papers[paper]["pmcid"], "wrong article")
        check(record["papers"][paper]["url"] == row["xml_url"], "wrong XML")
        check((ROOT / row["guide"]).is_file(), row["guide"])
        check((row["kind"] == "unresolved") == (row["command"] == "SKIP"), "check admission")
        key = index, row["method"].lower()
        check(key not in keys, "duplicate method on observation")
        keys.add(key)
        labels.add(key[1])
        labels.update(a.lower() for a in row["aliases"].split("|") if a)
    check(set(record["papers"]) == {r["paper_id"] for r in rows}, "incomplete article set")

    def run(label, *filters, code=0):
        dest = args.work / label
        cmd = [args.java, "-jar", str(args.jar), "omics-catalog", "search", "--out", str(dest),
               "--no-log", "--no-config", *filters]
        proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf8", errors="replace")
        check(proc.returncode == code, proc.stdout + proc.stderr)
        return dest

    full = run("all")
    check(table(full / "methods.tsv") == rows, "incomplete method export")
    for edition in ("20261225-r16", "20261226", "20261226-r2"):
        snapshot = run(edition, "--snapshot", edition)
        check(table(snapshot / "methods.tsv") == rows, f"lost {edition} method export")
    baseline = table(full / "observations.tsv")
    check(len(uses) == len(baseline) == 4409, "observation count")
    for i, (u, v) in enumerate(zip(uses, baseline), 1):
        check(all(v[k] == value for k, value in u.items()) and int(v["observation_row"]) == i, str(i))
    for i, label in enumerate(sorted(labels)):
        expected = [r for r in rows if label in [r["method"].lower(), *r["aliases"].lower().split("|")]]
        wanted = {r["observation_row"] for r in expected}
        dest = run("exact-" + str(i), "--method", label.upper())
        check(table(dest / "methods.tsv") == expected, label)
        check(table(dest / "observations.tsv") == [r for r in baseline if r["observation_row"] in wanted], label)
    for paper, query, expected in [("P032", "GSEA", [391, 419, 4351]), ("P042", "drivef", [506]),
                                    ("R053", "SuSiE", [4333]), ("P169", "MutPanning", [])]:
        result = run(paper, "--search", query, "--paper", paper)
        check([int(r["observation_row"]) for r in table(result / "observations.tsv")] == expected, paper)
    for name, flag, value in [("old", "--snapshot", "20261225-r15"), ("external", "--catalog", str(TABLES))]:
        check(not (run(name, flag, value) / "methods.tsv").exists(), name)
        run(name + "-invalid", flag, value, "--method", "GSEA", code=2)
    report = dict(status="PASS", records=len(rows), papers=len(record["papers"]),
                  parent_observations=len({r["observation_row"] for r in rows}), exact_filters=len(labels),
                  primary_methods=len({r["method"] for r in rows}), observations=len(baseline),
                  unresolved=sum(r["kind"] == "unresolved" for r in rows),
                  jar=sha(args.jar.read_bytes()), index=record["methods_sha256"],
                  paragraphs=evidence(record, rows) if args.verify_articles else None)
    with args.out.open("x", encoding="utf8") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
