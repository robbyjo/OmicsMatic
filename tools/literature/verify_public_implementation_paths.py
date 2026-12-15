#!/usr/bin/env python3
"""Check literature implementation and backlog TSVs against the current checkout's Git tree."""

import argparse
import csv
from pathlib import Path
import subprocess
import sys
from urllib.parse import unquote

VALIDATED = {"native-subset-validated", "upstream-adapter-validated"}
SOURCE_PREFIX = "https://github.com/robbyjo/OmicsMatic/blob/main/"
INDEX_FIELDS = {"tool_id", "project_status", "source_publication", "public_source_url"}
BACKLOG_FIELDS = {"tool_id", "implementation_source"}


def read_rows(stream, required):
    reader = csv.DictReader(stream, delimiter="\t", strict=True)
    headers = reader.fieldnames or []
    missing = required.difference(headers)
    if missing or len(headers) != len(set(headers)):
        raise ValueError(f"{stream.name}: duplicate headers or missing columns {sorted(missing)}")
    result = {}
    for row in reader:
        tool = row["tool_id"]
        if None in row or None in row.values():
            raise ValueError(f"{stream.name}:{reader.line_num}: wrong number of fields")
        if not tool or tool != tool.strip() or tool in result:
            raise ValueError(f"{stream.name}:{reader.line_num}: blank, padded or duplicate tool_id {tool!r}")
        result[tool] = row
    return result


def git_tree(ref):
    def run(*args):
        return subprocess.run(["git", *args], check=True, capture_output=True).stdout

    tree = run("rev-parse", "--verify", "--end-of-options", ref + "^{tree}").decode().strip()
    paths = {}
    for entry in run("ls-tree", "-r", "-t", "-z", "--full-tree", tree).split(b"\0"):
        if entry:
            info, path = entry.split(b"\t", 1)
            mode, kind, _ = info.split()
            paths[path.decode("utf-8", "surrogateescape")] = (mode, kind)
    return paths


def valid_path(path):
    return bool(path and path != "-" and "\\" not in path and
                all(part not in ("", ".", "..") for part in path.split("/")))


def audit(index, backlog, paths):
    issues = []
    published = set()
    aliases = {}
    pending = set()
    for tool, row in index.items():
        status = row["project_status"]
        state = row["source_publication"]
        url = row["public_source_url"]
        if status in VALIDATED and state == "pending publication":
            pending.add(tool)
            if url not in ("", "-"):
                issues.append(f"{tool}: pending publication has a public URL")
            continue
        if status in VALIDATED and state != "published":
            issues.append(f"{tool}: validated implementation has unrecognized publication state {state!r}")
            continue
        if status not in VALIDATED and (state, status) != ("published family", "validated-family-alias"):
            if state or url not in ("", "-"):
                issues.append(f"{tool}: unexpected publication state or link for {status!r}")
            continue
        if not url.startswith(SOURCE_PREFIX) or "?" in url or "#" in url:
            issues.append(f"{tool}: invalid public implementation URL {url!r}")
            continue
        path = unquote(url[len(SOURCE_PREFIX):], errors="strict")
        entry = paths.get(path)
        if not valid_path(path) or entry not in ((b"100644", b"blob"), (b"100755", b"blob")):
            issues.append(f"{tool}: implementation source is not a regular Git file: {path}")
        if state == "published family":
            aliases[tool] = path
        else:
            published.add(path)
    for tool, path in aliases.items():
        if path not in published:
            issues.append(f"{tool}: family link has no published native or upstream implementation: {path}")
    for tool in sorted(pending.difference(backlog)):
        issues.append(f"{tool}: pending in the implementation index but missing from the backlog")
    for tool, row in backlog.items():
        if tool not in pending:
            issues.append(f"{tool}: backlog ID is not pending in the implementation index")
        if tool in index:
            for field in ("tool", "project_status", "papers", "observations"):
                if field in row and field in index[tool] and row[field] != index[tool][field]:
                    issues.append(f"{tool}: {field} differs between backlog and implementation index")
        path = row["implementation_source"]
        if not valid_path(path):
            issues.append(f"{tool}: invalid pending repository path {path!r}")
        elif path in paths:
            issues.append(f"{tool}: pending implementation path already exists in Git: {path}")
    return issues


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=Path, help="Implementation-status TSV")
    parser.add_argument("backlog", type=Path, help="Public-source backlog TSV")
    parser.add_argument("--ref", default="HEAD", help="Git revision to inspect (default: HEAD)")
    args = parser.parse_args()
    try:
        with args.index.open(encoding="utf-8-sig", newline="") as source:
            index = read_rows(source, INDEX_FIELDS)
        with args.backlog.open(encoding="utf-8-sig", newline="") as source:
            backlog = read_rows(source, BACKLOG_FIELDS)
        if not index:
            raise ValueError("The implementation index has no data rows")
        issues = audit(index, backlog, git_tree(args.ref))
    except subprocess.CalledProcessError as error:
        print(error.stderr.decode(errors="replace").strip(), file=sys.stderr)
        return 2
    except (OSError, UnicodeError, csv.Error, ValueError) as error:
        print(error, file=sys.stderr)
        return 2
    if issues:
        print("\n".join(issues), file=sys.stderr)
        return 1
    primary = sum(r["source_publication"] == "published" for r in index.values())
    families = sum(r["source_publication"] == "published family" for r in index.values())
    print(f"{args.ref}: {len(index)} labels, {primary} published implementations, "
          f"{families} published family links, {len(backlog)} pending paths verified")
    return 0


if __name__ == "__main__":
    sys.exit(main())
