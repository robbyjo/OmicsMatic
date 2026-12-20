#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Regenerate and audit a dated catalog using the preceding public tables and reviewed additions."""
import argparse
import collections
import csv
from datetime import date
import hashlib
import io
import json
from pathlib import Path
import re
from urllib.parse import urlsplit
import xml.etree.ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parents[2] / "docs/literature"
TABLES = ("papers.tsv", "tool-uses.tsv", "version-evidence.tsv", "implementation-status.tsv")
ADDITIONAL_FIELDS = {"paper_id", "tool_id", "version", "use", "evidence_kind", "evidence_section",
                     "source_url", "source_sha256", "source_file"}


def require(condition, error):
    if not condition:
        raise ValueError(error)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def table(columns, records):
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in records:
        require(set(row) == set(columns), "Unexpected columns")
        require(all(isinstance(v, str) and not any(c in v for c in "\t\r\n") for v in row.values()),
                "A table field contains a control character")
        writer.writerow(row)
    return buf.getvalue().encode("utf-8")


def paragraphs(xml, word):
    root = ET.parse(xml)
    result = {tag: [" ".join("".join(p.itertext()).split()) for p in root.findall("./" + part + "//p")]
              for tag, part in (("body", "body"), ("back", "back"))}
    ns = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    with zipfile.ZipFile(word) as z:
        document = ET.fromstring(z.read("word/document.xml"))
    result["supplement"] = [" ".join("".join(t.text or "" for t in p.iter(ns + "t")).split())
                            for p in document.iter(ns + "p")]
    return result


def verify_sources(record, directory):
    for name, metadata in record["files"].items():
        require(Path(name).name == name, "Invalid source name")
        data = (directory / name).read_bytes()
        require(len(data) == metadata["bytes"] and digest(data) == metadata["sha256"], name)
    xml = directory / record["xml"]
    pub = ET.parse(xml).find("./front/article-meta")
    article = record["paper"]
    ids = {v.attrib.get("pub-id-type"): v.text for v in pub.findall("article-id")}
    require(ids["doi"] == article["doi"] and ids["pmid"] == article["pmid"], "Persistent ID mismatch")
    title = "".join(pub.find("title-group/article-title").itertext())
    require(title == article["title"], "Title mismatch")
    posted = pub.find("pub-date[@pub-type='epub']")
    d = date(*(int(posted.findtext(field)) for field in ("year", "month", "day")))
    require(d.isoformat() == article["first_publication_date"], "Date mismatch")
    sources = paragraphs(xml, directory / record["supplement"])
    for item in record["observations"]:
        anchor = item["anchor"]
        p = anchor["paragraph"]
        require(1 <= p <= len(sources[anchor["section"]]), "Bad paragraph index")
        text = sources[anchor["section"]][p - 1]
        require(text and digest(text.encode()) == anchor["sha256"], "Changed paragraph " + str(p))


def publish_sources(previous, manifest, tools):
    """Apply reviewed publications without changing the preceding edition."""
    path = previous.parent / ("public-source-backlog-" + manifest["previous"] + ".tsv")
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames
        require(fields and "implementation_source" in fields and "tool_id" in fields, "Missing backlog header")
        backlog = {}
        for row in reader:
            key = row["tool_id"]
            require(key in tools and key not in backlog, "Unrecognized or duplicate backlog entry " + key)
            require(tools[key]["source_publication"] == "pending publication", "Unexpected backlog state " + key)
            backlog[key] = row
    pending = {k for k, t in tools.items() if t["source_publication"] == "pending publication"}
    require(set(backlog) == pending, "Backlog and pending implementations differ")
    for key in manifest.get("publish_sources", []):
        require(key in backlog, "Unknown or repeated publication " + key)
        source = backlog.pop(key)["implementation_source"]
        require(source.startswith("src/main/java/") and source.endswith(".java")
                and all(part.isidentifier() for part in source[:-5].split("/")), "Invalid Java source path")
        tools[key] = dict(tools[key], source_publication="published",
                          public_source_url="https://github.com/robbyjo/OmicsMatic/blob/main/" + source)
    return fields, list(backlog.values())


def qualify_existing(manifest, tools):
    """Record a newly tested operation without changing the prior edition."""
    for item in manifest.get("qualified_tools", []):
        key = item["tool_id"]
        require(key in tools, "Unrecognized previous tool " + key)
        original = tools[key]
        if original["project_status"] == "study-specific-workflow":
            require(isinstance(item.get("scope"), str) and item["scope"].strip(),
                    "A study workflow qualification needs an explicit operation scope for " + key)
        require(original["project_status"] in {"missing", "needs-project-review", "study-specific-workflow"}
                and not original["source_publication"], "Invalid or repeated qualification " + key)
        status = item["project_status"]
        require(status in {"native-subset-validated", "upstream-adapter-validated"},
                "Expected a qualified implementation for " + key)
        source = item["implementation_source"]
        require(source.startswith("src/main/java/") and source.endswith(".java")
                and all(part.isidentifier() for part in source[:-5].split("/")), "Invalid Java source path")
        tools[key] = dict(original, project_status=status, source_publication="published",
                          public_source_url="https://github.com/robbyjo/OmicsMatic/blob/main/" + source)


def additional_uses(manifest, retained, tools, uses, sources=None):
    """Append primary observations only. Shared files may cite different pages."""
    items = manifest.get("additional_uses", [])
    require(isinstance(items, list), "additional_uses must be an array")
    if not items:
        return []

    def identity(paper, tool, summary):
        return paper, tool, " ".join(summary.casefold().split())

    seen = {identity(r["paper_id"], r["tool_id"], r["use_summary"]) for r in uses}
    files, urls, rows = {}, {}, []
    for item in items:
        require(isinstance(item, dict) and item.keys() == ADDITIONAL_FIELDS, "Invalid additional use fields")
        require(all(isinstance(v, str) and v.isprintable() and v == v.strip() and (v or k == "version")
                    for k, v in item.items()), "Invalid additional use text")
        paper, tool, summary = item["paper_id"], item["tool_id"], item["use"]
        require(paper in retained, "Additional use requires a retained paper " + paper)
        require(tool in tools, "Unknown additional tool " + tool)
        key = identity(paper, tool, summary)
        require(key not in seen, "Duplicate additional use " + paper + "/" + tool)
        seen.add(key)

        name, checksum, url = item["source_file"], item["source_sha256"], item["source_url"]
        require(re.fullmatch(re.escape(paper) + r"(?:-[A-Za-z0-9_-]+)?\.[A-Za-z0-9]+", name),
                "Invalid or unlinked source file " + name)
        require(re.fullmatch(r"[0-9a-f]{64}", checksum), "Invalid SHA-256 for " + name)
        base, marker, fragment = url.partition("#")
        parsed = urlsplit(base)
        require(parsed.scheme == "https" and re.fullmatch(r"[a-zA-Z0-9.-]+", parsed.netloc)
                and re.fullmatch(r"/[A-Za-z0-9_./-]+", parsed.path) and "?" not in base
                and all(p not in ("", ".", "..") for p in parsed.path.split("/")[1:])
                and parsed.path.endswith(Path(name).suffix), "Invalid primary source URL " + url)
        require(not marker or (name.endswith(".pdf") and re.fullmatch(r"page=[1-9][0-9]*", fragment)),
                "Invalid source page " + url)
        if parsed.hostname == "pmc-oa-opendata.s3.amazonaws.com":
            pmcid = retained[paper]["pmcid"]
            require(re.fullmatch(r"/" + re.escape(pmcid) + r"\.[1-9][0-9]*/[^/]+", parsed.path),
                    "Source does not match " + paper)
        if parsed.hostname == "raw.githubusercontent.com":
            require(re.fullmatch(r"/[^/]+/[^/]+/[0-9a-f]{40}/.+", parsed.path),
                    "Use an immutable revision for " + url)
        require(files.setdefault(name.casefold(), (name, base, checksum)) == (name, base, checksum)
                and urls.setdefault(base, name) == name, "Conflicting primary source " + name)
        rows.append(dict(paper_id=paper, tool_id=tool, tool=tools[tool]["tool"], version=item["version"],
                         use_summary=summary, evidence_kind=item["evidence_kind"],
                         evidence_section=item["evidence_section"], source_url=url))

    if sources is not None:
        for name, _, checksum in files.values():
            source = sources / name
            require(source.is_file() and source.resolve().parent == sources.resolve(),
                    "Missing or misplaced primary source " + name)
            require(digest(source.read_bytes()) == checksum, "Changed primary source " + name)
    return rows


def build(previous, manifest, sources=None):
    papers, uses, evidence, status = [read(previous / name) for name in TABLES]
    tools = {t["tool_id"]: t for t in status}
    require(len(tools) == len(status), "Repeated tool")
    first, last = map(date.fromisoformat, manifest["window"])
    require(last.replace(year=last.year - 3) == first, "Not a three-year window")
    expired = {p["paper_id"] for p in papers if date.fromisoformat(p["first_publication_date"]) < first}
    require(expired == set(manifest["retired"]), "Retirement list differs from expired publications")
    result = [p for p in papers if p["paper_id"] not in expired]
    retained = {p["paper_id"]: p for p in result}
    kept = []
    index = {}
    for row, item in enumerate(uses, 1):
        if item["paper_id"] not in expired:
            kept.append(item)
            index[row] = len(kept)

    citations = []
    for v in evidence:
        line = int(v["observation_row"])
        require(1 <= line <= len(uses) and all(v[k] == uses[line - 1][k] for k in ("paper_id", "tool_id", "tool")),
                "Prior citation does not match its observation")
        if line in index:
            citations.append(dict(v, observation_row=str(index[line])))

    backlog_fields, old = publish_sources(previous, manifest, tools)
    qualify_existing(manifest, tools)
    for tool in manifest["new_tools"]:
        key = tool["tool_id"]
        require(key not in tools, "Reused label " + key)
        tools[key] = tool
    for record in manifest["added"]:
        paper = record["paper"]
        result.append(paper)
        for item in record["observations"]:
            t = tools[item["tool_id"]]
            anchor = item["anchor"]
            source = record["supplement"] if anchor["section"] == "supplement" else record["xml"]
            kind = "supplementary methods" if source == record["supplement"] else "article"
            row = dict(paper_id=paper["paper_id"], tool_id=item["tool_id"], tool=t["tool"],
                       version=item["version"], use_summary=item["use"], evidence_kind=kind,
                       evidence_section=f"{item['section']} / {anchor['section']} paragraph {anchor['paragraph']}",
                       source_url=record["files"][source]["url"])
            kept.append(row)
            if "report" in item:
                report = item["report"]
                url = record["files"][record["reporting_summary"]]["url"]
                citations.append(dict(paper_id=row["paper_id"], tool_id=row["tool_id"], tool=row["tool"],
                                      observation_row=str(len(kept)), version=report["version"],
                                      evidence_type="pdf-visual", source_url=url + "#page=" + str(report["page"])))

    kept.extend(additional_uses(manifest, retained, tools, kept, sources))
    require(len(result) == 250, "Expected 250 papers")
    for name in ("paper_id", "doi", "pmid", "pmcid"):
        ids = [p[name].strip().casefold() for p in result]
        require(all(ids) and len(set(ids)) == 250, "Duplicate or missing " + name)
    require(all(first <= date.fromisoformat(p["first_publication_date"]) <= last for p in result), "Out of window")
    require({p["journal"] for p in result} == {p["journal"] for p in papers}, "Unexpected journals")
    require({p["paper_id"] for p in result} == {row["paper_id"] for row in kept}, "Unlinked paper")
    require(len(citations) == len({v["observation_row"] for v in citations}), "Duplicate secondary citation")
    count = collections.Counter(r["tool_id"] for r in kept)
    distinct = collections.defaultdict(set)
    for u in kept:
        require(u["tool"] == tools[u["tool_id"]]["tool"] and u["use_summary"].strip() and u["source_url"],
                "Incomplete or inconsistent use")
        distinct[u["tool_id"]].add(u["paper_id"])
    current = [dict(t, papers=str(len(distinct[key])), observations=str(count[key]))
               for key, t in tools.items() if count[key]]
    by_id = {r["tool_id"]: r for r in current}
    output = {}
    for name, original, updated in zip(TABLES, (papers, uses, evidence, status), (result, kept, citations, current)):
        output[name] = table(original[0].keys(), updated)
    backlog = [dict(t, papers=by_id[t["tool_id"]]["papers"], observations=by_id[t["tool_id"]]["observations"])
               for t in old if t["tool_id"] in by_id]
    output["../public-source-backlog-" + last.strftime("%Y%m%d") + ".tsv"] = table(backlog_fields, backlog)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edition", default="20261220")
    parser.add_argument("--sources", type=Path, help="Folder containing the exact public reference files")
    parser.add_argument("--write", action="store_true", help="Create missing tables. Existing tables must agree.")
    args = parser.parse_args()
    date.fromisoformat(args.edition)
    dest = ROOT / ("catalog-" + args.edition)
    manifest = json.loads((dest / "review.json").read_bytes())
    require(manifest["window"][1].replace("-", "") == args.edition, "Wrong edition")
    previous = ROOT / ("catalog-" + manifest["previous"])
    for filename, checksum in manifest["baseline"].items():
        require(digest((previous / filename).read_bytes()) == checksum, "Changed baseline " + filename)
    for record in manifest["added"]:
        if args.sources:
            verify_sources(record, args.sources)
            print(record["paper"]["paper_id"], "verified original files and", len(record["observations"]), "anchors")
    outputs = build(previous, manifest, args.sources)
    if args.sources and manifest.get("additional_uses"):
        print("Verified primary files for", len(manifest["additional_uses"]), "additional observations")
    for name, data in outputs.items():
        path = dest / name
        if args.write and not path.exists():
            with path.open("xb") as f:
                f.write(data)
        require(path.read_bytes() == data, "Unexpected contents in " + name)
        print(name, len(data.splitlines()) - 1, digest(data))
    if not args.sources:
        print("Original files were not checked. Use --sources to verify their hashes and paragraph anchors.")


if __name__ == "__main__":
    main()
