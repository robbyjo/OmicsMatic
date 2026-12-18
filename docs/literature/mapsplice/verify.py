# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline verification of partner annotation on the pinned EnFusion reports.

The combined v26 settings were selected after inspecting these rows. This is
a reconstruction and sensitivity check, not a blinded benchmark or a run of
the original aligner. The companion gene IDs do not identify MapSplice's GTF.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile


TYPES = ("protein_coding", "IG_C_gene")
VERSIONS = {26: 58, 29: 65, 45: 11}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def reference(version):
    return f"gencode.v{version}.annotation.gtf.gz"


def check_inputs(directory):
    with Path(__file__).with_name("sources.json").open(encoding="utf-8") as f:
        pins = json.load(f)
    names = ["annotated.txt", "companion.tsv"] + [reference(v) for v in VERSIONS]
    require([p["name"] for p in pins] == names, "Check sources.json file list")
    for p in pins:
        file = directory / p["name"]
        h = hashlib.sha256()
        with file.open("rb") as f:
            for block in iter(lambda: f.read(1024 * 1024), b""):
                h.update(block)
        require(file.stat().st_size == p["bytes"] and h.hexdigest() == p["sha256"],
                f"Size or SHA-256 mismatch for {file}. Restore the pinned file in sources.json.")


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def query(row, i):
    return "chr" + row[0].split("~")[i], int(row[i + 1]), row[5][i]


def scan(gtf, points, ids):
    """Scan all gene features and test inclusive intervals against the query points."""
    loci = defaultdict(set)
    for chrom, pos, strand in points:
        loci[chrom, strand].add(pos)
    totals = Counter()
    matches = set()
    genes = defaultdict(dict)
    exons = defaultdict(set)
    with gzip.open(gtf, "rt", encoding="utf-8") as f:
        for line in f:
            if "\tgene\t" not in line and "\texon\t" not in line:
                continue
            chrom, _, kind, start, end, _, strand, _, attr = line.split("\t", 8)
            if kind not in ("gene", "exon"):
                continue
            totals[kind] += 1
            if kind == "gene":
                gid = re.search(r'gene_id "([^"]+)"', attr).group(1)
                if gid in ids:
                    matches.add(gid)
            sites = loci.get((chrom, strand))
            if not sites:
                continue
            lo, hi = int(start), int(end)
            for pos in sites:
                if not lo <= pos <= hi:
                    continue
                p = chrom, pos, strand
                attrs = dict(re.findall(r'(gene_id|gene_name|gene_type) "([^"]+)"', attr))
                if kind == "gene":
                    genes[p][gid] = attrs["gene_name"], attrs["gene_type"]
                else:
                    exons[p, attrs["gene_id"]].add((lo, hi))
    require(set(genes) == points, "A pinned endpoint is outside all same-strand genes")
    hits = {}
    for p in points:
        found = []
        for gid, (name, biotype) in genes[p].items():
            spans = exons[p, gid]
            found.append((name, gid, biotype, bool(spans),
                          any(p[1] == a for a, _ in spans), any(p[1] == b for _, b in spans)))
        hits[p] = sorted(found)
    return hits, len(matches), totals


def strings(*values):
    return [str(v).lower() if isinstance(v, bool) else str(v) for v in values]


def compare(folder, rows, hits, totals, types, prefer, masked):
    status = json.loads((folder / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["status"] == "completed" and status["exit_code"] == 0, str(status))
    counts = Counter(input_rows=len(rows), unique_stranded_points=len(hits),
                     gtf_genes=totals["gene"], gtf_exons=totals["exon"])
    for key in ("absent_contig_ends multiple_span_ends missing_ends ambiguous_ends missing "
                "ambiguous same_gene keep exact_ends different_ends partial_ends included_ends "
                "unchecked_ends both_exact").split():
        counts[key] = 0
    candidates, endpoints, decisions, output = [], [], [], []
    multiple, different = [], []
    for n, row in enumerate(rows, 1):
        selected = []
        exact = 0
        for i, side in enumerate("AB"):
            p = query(row, i)
            available = hits[p]
            eligible = [h for h in available if not types or h[2] in TYPES]
            exonic = [h for h in eligible if h[3]]
            chosen = exonic if prefer and exonic else eligible
            selected.append(chosen)
            for hit in available:
                name, gid, biotype, exon, start, end = hit
                candidates.append(strings(n, side, gid, name, biotype, exon, start,
                                          end, hit in eligible, hit in chosen))
            names = sorted({h[0] for h in chosen})
            supplied = "" if masked else row[60 + i].rstrip(",")
            if masked:
                relation = "UNCHECKED"
            elif supplied not in names:
                relation = "DIFFERENT"
                different.append([n, side, supplied, names])
            elif len(chosen) == 1:
                relation = "EXACT"
                exact += 1
            else:
                relation = "INCLUDED"
            if len(available) > 1:
                multiple.append([n, side, [h[0] for h in available], names])
            counts[relation.lower() + "_ends"] += 1
            counts["multiple_span_ends"] += len(available) > 1
            counts["ambiguous_ends"] += len(chosen) > 1
            counts["missing_ends"] += not chosen
            endpoints.append(strings(n, side, *p, supplied, len(chosen), ",".join(names), relation))
        counts["both_exact"] += exact == 2
        a, b = selected
        if not a or not b:
            decision = "MISSING"
        elif len(a) > 1 or len(b) > 1:
            decision = "AMBIGUOUS"
        elif a[0][0] == b[0][0] or a[0][1] == b[0][1]:
            decision = "SAME_GENE"
        else:
            decision = "KEEP"
            suffix = ["from_fusion", "fusion", ",".join(row[5]), a[0][0] + ",", b[0][0] + ",", ""]
            output.append("\t".join(row[:57] + suffix) + "\n")
        counts[decision.lower()] += 1
        decisions.append(strings(n, row[3], decision, len(a), len(b),
                                 len(output) if decision == "KEEP" else ""))
    counts["output_rows"] = len(output)
    for name, expected in (("candidates", candidates), ("endpoints", endpoints),
                           ("decisions", decisions)):
        actual = table(folder / (name + ".tsv"))[1:]
        require(actual == expected, f"Unexpected {name} in {folder.name}")
    observed = {k: int(v) for k, v in table(folder / "summary.tsv")[1:]}
    require(observed == dict(counts), f"Totals disagree for {folder.name}: {observed} vs {counts}")
    report = (folder / "fusions_well_annotated.txt").read_bytes()
    require(report == "".join(output).encode(), f"Unexpected reconstruction for {folder.name}")
    return dict(counts, report_sha256=hashlib.sha256(report).hexdigest(),
                multiple=multiple, different=different), report


def verify(args, work):
    source = args.inputs / "annotated.txt"
    rows = table(source)
    points = {query(r, side) for r in rows for side in (0, 1)}
    companion = table(args.inputs / "companion.tsv")
    ids = {row[i].split("^")[-1] for row in companion[1:] for i in (4, 6)}
    require(len(ids) == 65 and len(rows) == 26, "Unexpected input dimensions")
    masked_file = work / "masked.tsv"
    masked_file.write_bytes("".join("\t".join(r[:57]) + "\n" for r in rows).encode())
    matched, profiles = {}, {}
    for version, expected in VERSIONS.items():
        gtf = args.inputs / reference(version)
        hits, matched[str(version)], totals = scan(gtf, points, ids)
        require(matched[str(version)] == expected, f"Check companion IDs against v{version}")
        settings = [("", False, False, False)]
        if version == 26:
            settings += [("_types", True, False, False), ("_exon", False, True, False),
                         ("_combined", True, True, False), ("_masked", True, True, True)]
        for suffix, types, prefer, masked in settings:
            name = f"v{version}{suffix}"
            dest = work / name
            cmd = [args.java, "-Xmx1g", "-jar", args.jar, "mapsplice", "annotate" if masked else "audit",
                   "--input", masked_file if masked else source, "--gtf", gtf, "--add-chr", "--out", dest]
            if types:
                cmd.extend(["--gene-types", ",".join(TYPES)])
            if prefer:
                cmd.append("--prefer-exon")
            run = subprocess.run(cmd)
            if run.returncode == 3:
                raise FileNotFoundError(f"Restore missing MapSplice inputs for {name}")
            require(run.returncode == 0, f"Check Java warnings for {name}")
            profile, report = compare(dest, rows, hits, totals, types, prefer, masked)
            profile["byte_exact"] = report == source.read_bytes()
            profiles[name] = profile
            if types and prefer:
                require(profile["byte_exact"] and profile["output_rows"] == 26,
                        f"Mismatch in v26 reconstruction for {name}")
                require(profile["unchecked_ends" if masked else "exact_ends"] == 52,
                        f"Expected both partners for 26 rows in {name}")
    return dict(status="verified", rows=len(rows), ends=2 * len(rows), companion_ids=len(ids),
                matched_ids=matched, profiles=profiles)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        require(not args.out.exists(), f"Choose a new --out file. Already exists at {args.out}")
        check_inputs(args.inputs)
        if not args.jar.is_file():
            raise FileNotFoundError(args.jar)
        with tempfile.TemporaryDirectory(prefix="mapsplice-") as tmp:
            summary = verify(args, Path(tmp))
        with args.out.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(summary, f, indent=2, sort_keys=True)
            f.write("\n")
    except (FileNotFoundError, PermissionError) as err:
        print(f"SKIP3. Check Java, the JAR, sources.json inputs and output permissions. {err}", file=sys.stderr)
        return 3
    except (OSError, ValueError, KeyError, IndexError, EOFError) as err:
        print(f"FAIL2. Check pinned inputs, Java output and destination. {err}", file=sys.stderr)
        return 2
    print("Verified seven profiles for 26 previously called human fusion rows.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
