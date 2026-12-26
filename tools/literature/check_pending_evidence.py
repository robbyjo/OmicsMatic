# SPDX-License-Identifier: GPL-3.0-or-later
"""Export pending actions for the 26 December catalog. Optionally verify five article attributions."""
import argparse
import csv
import hashlib
import re
import sys
import urllib.request
import xml.etree.ElementTree as ET
import json
from collections import defaultdict
from pathlib import Path

DOCS = Path(__file__).resolve().parents[2] / "docs" / "literature"
EDITION = DOCS / "catalog-20261226-r2"
HEADER = ("tool_id", "tool", "status", "papers", "source_review", "action")
PENDING = {"missing", "needs-project-review"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_table(name):
    with (EDITION / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def evidence(rows, uses, papers, fetch):
    """Check exact paper, source version, paragraph anchors and the separate implementation state."""
    reviewed, articles = {}, {}
    sources = json.loads((DOCS / "pending-source-review.json").read_text(encoding="utf8"))
    for record in sources:
        label, paper = record["tool_id"], record["paper_id"]
        require(label not in reviewed, "Duplicate review record.")
        row = rows[label]
        expected_status = record["project_status"]
        if label == "review-medaka":
            # Keep the original article review and hash checks, even though the separate
            # model operation has since qualified and is absent from the pending list.
            require((paper, record["reported_version"], expected_status) == ("P054", "", "needs-project-review"),
                    "Keep the original unversioned medaka attribution.")
            expected_status = "native-subset-validated"
        require((row["tool"], row["project_status"]) == (record["tool"], expected_status),
                "Review is stale. Reconcile the tool name and status.")
        require(uses[label] == [(paper, record["reported_version"])], "Check paper, tool and version.")
        require(papers[paper].lower() == record["doi"].lower(), "Check the source DOI.")
        pmc, version = record["pmcid"], record["version"]
        require(re.fullmatch("PMC[0-9]+", pmc) and type(version) is int and version > 0,
                "Check the PMC identifier and version.")
        anchors = record["paragraphs"]
        require(anchors and all(re.fullmatch(r"Par[0-9]+", key) for key in anchors), "Check paragraph IDs.")
        if fetch:
            name = f"{pmc}.{version}"
            if name not in articles:
                url = f"https://pmc-oa-opendata.s3.amazonaws.com/{name}/{name}.xml"
                with urllib.request.urlopen(url, timeout=35) as response:
                    content = response.read(4 * 1024 * 1024 + 1)
                require(hashlib.sha256(content).hexdigest() == record["xml_sha256"],
                        "Article differs from the reviewed version. Inspect the source before updating.")
                articles[name] = (record["xml_sha256"], ET.fromstring(content))
            digest, article = articles[name]
            require(digest == record["xml_sha256"], "Inconsistent file hashes for one paper.")
            require(record["doi"] in [s.text for s in article.findall(".//article-id[@pub-id-type='doi']")],
                    "Article DOI mismatch.")
            for key, expected in anchors.items():
                parts = article.findall(f".//body//p[@id='{key}']")
                require(len(parts) == 1, "Missing or repeated paragraph anchor.")
                text = "".join(parts[0].itertext()).strip()
                require(hashlib.sha256(text.encode()).hexdigest() == expected, "Review the source paragraph.")
        reviewed[label] = record
    require(set(reviewed) == {"ice-analysis", "review-longread-umi", "review-medaka",
                              "deepstarr", "review-alphafold-3"}, "Check the five reviewed labels.")
    return reviewed


def pending(fetch=False):
    labels = {r["tool_id"]: r for r in read_table("implementation-status.tsv")}
    rows = {key: row for key, row in labels.items() if row["project_status"] in PENDING}
    names = {r["tool"]: k for k, r in rows.items()}
    uses = defaultdict(list)
    for use in read_table("tool-uses.tsv"):
        uses[use["tool_id"]].append((use["paper_id"], use["version"]))
    papers = {r["paper_id"]: r["doi"] for r in read_table("papers.tsv")}
    reviewed = evidence(labels, uses, papers, fetch)
    text = (DOCS / "toolbox-handover.md").read_text(encoding="utf8")
    section = text.split("## Skipped analyses for 26 December 2026\n", 1)[1].split("### Excluded by request", 1)[0]
    found = {}
    for line in section.splitlines():
        if not line.startswith("| ") or line.startswith(("| Tool |", "| ---")):
            continue
        tool, studies, action = (v.strip() for v in line.strip("|").split("|"))
        label = names[tool]
        require(label not in found and action, "Check for duplicate rows or missing actions.")
        require(studies == ", ".join(sorted({p for p, _ in uses[label]})), "Incorrect list of papers.")
        record = reviewed.get(label)
        if record:
            require(record["action"] in action and record["identity"] in action, "Check handover wording.")
        action = re.sub(r"\[([^]]+)\]\([^)]+\)", r"\1", action)
        found[label] = (label, tool, rows[label]["project_status"], studies,
                        record["pmcid"] if record else "", action)
    require(set(found) == set(rows) and len(found) == 15, "Reconcile the open items with the pinned edition.")
    return list(found.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Verify four public PMC XML files in memory.")
    opts = parser.parse_args()
    try:
        results = pending(opts.fetch)
    except (OSError, TimeoutError):
        print("SKIP3. Check local catalog files and network access, or omit --fetch for offline checks.",
              file=sys.stderr)
        return 3
    except (IndexError, KeyError, TypeError, ValueError, ET.ParseError):
        print("FAIL2. Review the dated catalog, article fingerprints and handover before using this list.",
              file=sys.stderr)
        return 2
    print(f"WARNING. Skip all {len(results)} pending operations. No study analysis was run.", file=sys.stderr)
    print("Five paper attributions checked against four article snapshots." if opts.fetch else
          "Offline catalog check only. Use --fetch to verify the source paragraphs.", file=sys.stderr)
    sys.stdout.reconfigure(encoding="utf-8", newline="")
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(results)
    return 0


if __name__ == "__main__":
    sys.exit(main())
