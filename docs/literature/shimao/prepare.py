#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare the archived P071 human marker comparison. Use only the specified public inputs."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, quotechar=None)
        w.writerow(header)
        w.writerows(rows)


def calls(row, counts):
    ranges = set()
    for token in row["Range"].split():
        a, _, b = token.partition("-")
        first, last = int(a), int(b or a)
        require(0 <= first <= last <= 16569 and last >= 1, "Invalid reported range")
        if first == 0:
            counts["reported_start_zero"] += 1
        block = range(max(1, first), last+1)
        require(ranges.isdisjoint(block), "Overlapping reported ranges")
        ranges.update(block)
    require(ranges, "No reported range")
    values, deletions = {}, set()
    for token in row["Input_Sample"].split():
        if re.fullmatch(r"[0-9]+[.][0-9]+[ACGTN]+", token):
            counts["excluded_insertion_tokens"] += 1
            continue
        require(re.fullmatch(r"[0-9]+[ACGTd]", token), "Unknown marker notation")
        position = int(token[:-1])
        require(1 <= position <= 16569 and position not in values, "Invalid or repeated coordinate")
        if token[-1] == "d":
            counts["masked_deletion_tokens"] += 1
            deletions.add(position)
            values[position] = "."
        elif position not in ranges:
            counts["outside_reported_range"] += 1
            values[position] = "."
        else:
            counts["retained_tokens"] += 1
            values[position] = str("ACGT".index(token[-1])+1)
    if set(range(8281, 8290)) <= deletions:
        counts["explicit_8281_8289"] += 1
    return ranges, values


def prepare(root, out, crosswalk):
    pin = json.loads((HERE/"sources.json").read_text())
    for name, info in pin["files"].items():
        p = root/name
        require(p.stat().st_size == info["bytes"] and sha(p) == info["sha256"], "Archive mismatch for " + name)
    fasta = root/"study/assemblies.fasta"
    require(sha(fasta) == pin["assemblies"], "Public assemblies changed")
    records = json.loads((root/"study/records.json").read_text())
    source = json.loads((HERE.parent/"haplogrep2/STUDY-SOURCES.json").read_text())["P071"]["sources"]
    require(len(records) == len(source) == 205, "Check study accessions")
    first = {v["accession"]:v for v in source}
    for r in records:
        require(all(r[k] == x for k, x in first[r["accession"]].items()), "Accession or checksum changed")
    new, old, methods, unmatched, _ = crosswalk.recover_ids(root, records)
    require(len(new) == 204 and len(old) == 172 and len(unmatched) == 3, "Crosswalk changed")
    changes = Counter((old[key], v[1]) for key, v in new.items() if key in old and old[key] != v[1])
    expected = {("R+16189","B4c1a"):2, ("B4a5*","B4a"):2, ("B4b1c2","B4b1"):1, ("B4c1b2b","B4c1b"):1}
    require(changes == expected, "Check earlier and current workbook labels")
    for file, version in [("h21.tsv","2.1.16"), ("h24.tsv","2.4.0")]:
        require(sha(root/file) == pin["reports"][version], "Check Build 17 report " + version)
    require(sha(root/"extended.tsv") == pin["extended"], "Check extended Build 17 report")
    x = read_rows(root/"extended.tsv")
    require(len(x) == 205 and {r["SampleID"] for r in x} == set(first), "Check extended sample order and identities")
    for a,b in zip(x, read_rows(root/"h24.tsv"), strict=True):
        require(all(a[k] == v for k,v in b.items()), "Extended report fields disagree")
    release = {r["SampleID"]:r["Haplogroup"] for r in read_rows(root/"h21.tsv")}
    counts = Counter(explicit_8281_8289=0)
    reported = {r["SampleID"]:r["Haplogroup"] for r in x}
    states = {r["SampleID"]:calls(r, counts) for r in x}
    require(set(states) == set(release), "Release IDs disagree")
    ids = sorted(new)

    def state(key, position):
        ranges, values = states[key]
        return values.get(position, "0" if position in ranges else ".")

    positions = sorted({pos for key in ids for pos in states[key][1]})
    positions = [p for p in positions if len({state(k,p) for k in ids} - {"."}) >= 2]
    require(positions, "No variable coordinates")
    out.mkdir()
    write(out/"calls.tsv", ["accession", *positions], ([k, *(state(k,p) for p in positions)] for k in ids))
    write(out/"labels.tsv", ["accession","published","earlier","v2116","v240"],
          ([k, new[k][1], old.get(k,"."), release[k], reported[k]] for k in ids))
    nonzero = {r["SampleID"] for r in x if not r["Range"].startswith("0-")}
    retained = sorted(set(ids) & nonzero)
    for name in ["calls", "labels"]:
        lines = (out/(name+".tsv")).read_text().splitlines()
        reduced = [line for line in lines[1:] if line.partition("\t")[0] in nonzero]
        require(len(reduced)==len(retained), "Check range sensitivity rows")
        (out/(name+"-positive.tsv")).write_text("\n".join([lines[0], *reduced])+"\n")
    summary = dict(positive_start_rows=len(retained), source_records=len(records), matched=len(ids), joins=methods, unmatched=len(unmatched),
                   earlier_matched=len(set(new)&set(old)), workbook_changes=sorted([*k,v] for k,v in changes.items()),
                   report_tokens=dict(counts), variable_positions=len(positions),
                   calls_sha256=sha(out/"calls.tsv"), labels_sha256=sha(out/"labels.tsv"))
    (out/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary))


def classify(root, java):
    pin = json.loads((HERE/"sources.json").read_text())
    for name, info in pin["files"].items():
        require(sha(root/name) == info["sha256"], "Restore the pinned " + name)
    fasta = root/"study/assemblies.fasta"
    require(sha(fasta) == pin["assemblies"], "Public assemblies changed")
    files = ["h21.tsv", "h24.tsv", "extended.tsv"]
    require(not any(os.path.lexists(root/f) for f in files), "Preserve existing reports and use a new directory")
    with tempfile.TemporaryDirectory() as place:
        work = Path(place)
        engine = work/"engine.jar"
        with zipfile.ZipFile(root/"haplogrep-2.4.0.zip") as z:
            engine.write_bytes(z.read("haplogrep.jar"))
        require(sha(engine) == pin["upstream_jar"], "HaploGrep release mismatch")
        for i,name in enumerate(files):
            cli = [engine,"classify"] if i else [root/"haplogrep-2.1.16.jar"]
            output = work/name
            cmd = [java,"-XX:ActiveProcessorCount=2","-Xmx2g","-jar",*cli,"--in",fasta,
                   "--format","fasta","--phylotree","17","--out",output]
            subprocess.run(cmd + (["--extend-report"] if i == 2 else []), check=True, cwd=work)
            require(output.is_file() and output.stat().st_size > 0, "Check release output")
        for name in files:
            with (root/name).open("xb") as dest:
                dest.write((work/name).read_bytes())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--classify", action="store_true", help="Run the two pinned releases on the archived public input")
    p.add_argument("--java", default="java")
    args = p.parse_args()
    os.umask(0o077)
    try:
        sys.path.insert(0, str(HERE.parents[2]/"tools/literature/haplogrep2"))
        import study_compare
        require(not os.path.lexists(args.out), "Choose a fresh output directory")
        root = args.inputs.resolve(strict=True)
        if args.classify:
            classify(root, args.java)
        prepare(root, args.out, study_compare)
    except (ImportError, FileNotFoundError, PermissionError) as exc:
        print("SKIP3. Restore the public input, Python dependencies, Java or permissions, or skip.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, KeyError, IndexError, TypeError, OSError, zipfile.BadZipFile, subprocess.CalledProcessError) as exc:
        print("FAIL2. Check file identities and the study comparison output. Use a new directory.", exc, file=sys.stderr)
        sys.exit(2)
