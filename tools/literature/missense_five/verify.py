#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged CLI to explicit binary completions and public dbNSFP example calls."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from functools import lru_cache
import gzip
import hashlib
import io
import itertools
import json
from pathlib import Path
import subprocess
import sys

EXAMPLE = "https://raw.githubusercontent.com/pcingola/SnpSift/a9122d0283cad1475ec475b1623f87bbd8fbfec5/test/dbNSFP2.4.chr4_55946200_55946300.txt.gz"
PIN = "6f6110f80604dae6aacc49968e0bd7def2f9352034e580718f92063d1f169105"
LABELS = "SIFT_pred Polyphen2_HDIV_pred Polyphen2_HVAR_pred LRT_pred MutationTaster_pred".split()
IDS = "genome_build chrom pos ref alt gene transcript consequence".split()
HEADER = IDS + LABELS + ["aaf", "alt_count"]
MASKS = "plof five any all plof_five plof_any plof_all".split()
CUTOFFS = {
    "p152-methods": ("0.01", "0.005", "0.001", "0.0001"),
    "p152-results": ("0.01", "0.001", "0.0001", "0.00001"),
    "p127-regenie": ("0.01", "0.001", "0.00001"),
    "p127-meta": ("0.01", "0.005", "0.001", "0.00001"),
}
LOSS = "start_lost stop_gained stop_lost frameshift_variant splice_donor_variant splice_acceptor_variant".split()
MISS = "missense_variant"


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def fixture(source):
    data = source.read_bytes()
    require(hashlib.sha256(data).hexdigest() == PIN, "Restore the pinned SnpSift fixture")
    raw = list(csv.DictReader(io.StringIO(gzip.decompress(data).decode()), delimiter="\t"))
    require(len(raw) == 232, "Wrong fixture row count")
    rows = []
    for r in raw:
        require(r["genename"] == "KDR" and r["Ensembl_transcriptid"] == "ENST00000263923", "Unexpected gene")
        if r["aaalt"] == "X":
            continue
        require(r["aaref"] != r["aaalt"], "Unexpected same-amino-acid change")
        rows.append(["GRCh37", r["#chr"], r["pos(1-coor)"], r["ref"], r["alt"], r["genename"],
                     r["Ensembl_transcriptid"], MISS, *(r[k] for k in LABELS), ".", "."])
    require(len(rows) == 217, "Wrong missense count")
    return rows


def synthetic():
    rows = []
    edges = sorted({Decimal(s) for cuts in CUTOFFS.values() for s in cuts})
    frequencies = [str(x + delta) for x in edges for delta in (-Decimal("1e-23"), 0, Decimal("1e-23"))] + ["."]
    for calls in itertools.product("10.", repeat=5):
        for i, aaf in enumerate(frequencies):
            rows.append(["GRCh37", "1", str(len(rows)+1), "A", "G", "A", "T", MISS, *calls,
                         aaf, ("1", "2", ".")[i % 3]])
    for term in LOSS + ["synonymous_variant", "stop_gained&missense_variant", "missense_variant&splice_region_variant"]:
        rows.append(["GRCh37", "1", str(len(rows)+1), "A", "G", "B", "T2", term, *"10101", "1e-6", "1"])
    return rows


def categorical():
    return [["GRCh37", "1", str(i), "A", "G", "C", "T3", MISS, *calls, "1e-6", "1"]
            for i, calls in enumerate(itertools.product("DT.", "DPB.", "DPB.", "DNU.", "ADNP."), 1)]


def encode(calls, poly):
    if poly is None:
        return tuple(calls)
    positive = ("D", poly.upper(), poly.upper(), "D", "AD")
    return tuple("." if ch in ".U" else str(int(ch in yes)) for ch, yes in zip(calls, positive))


def code(flags):
    return {frozenset([False]): "0", frozenset([True]): "1"}.get(frozenset(flags), "NA")


@lru_cache(None)
def reference(votes, consequence, zero_only):
    totals = {sum(int(x) for x in calls)
              for calls in itertools.product(*("01" if v == "." else v for v in votes))}
    loss = bool(set(consequence.split("&")).intersection(LOSS))
    miss = MISS in consequence.split("&") and not loss
    if miss:
        labels = {"ZERO" if n == 0 else "FIVE" if n == 5 else "SOME" for n in totals}
        classification = next(iter(labels)) if len(labels) == 1 else "UNRESOLVED"
        result = [str(min(totals)), str(max(totals)), classification]
    else:
        result = ["NA", "NA", "PLOF" if loss else "OTHER"]
    groups = []
    for n in totals:
        five, any_vote = miss and n == 5, miss and n >= 1
        all_vote = miss and (n == 0 or not zero_only)
        groups.append((loss, five, any_vote, all_vote, loss or five, loss or any_vote, loss or all_vote))
    flags = list(zip(*groups))
    return result + [code(miss and n == 0 for n in totals)] + [code(f) for f in flags[1:4]], flags


def bins(profile, aaf, count):
    inclusive = profile == "p152-methods"
    for cutoff in CUTOFFS[profile]:
        key = ("LE_" if inclusive else "LT_") + cutoff
        if aaf == ".":
            yield key, [True, False]
        else:
            x, y = Decimal(aaf), Decimal(cutoff)
            yield key, [x <= y if inclusive else x < y]
    yield "SINGLETON", [True, False] if count == "." else [int(count) == 1]


def read(out, name):
    with (out / (name + ".tsv")).open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def compare(path, source, profile, policy, poly):
    masks = iter(read(path, "memberships"))
    counts = defaultdict(Counter)
    cells, hist = Counter(), Counter()
    for line, (r, a) in enumerate(zip(source, read(path, "rows"), strict=True), 2):
        votes = encode(r[8:13], poly)
        expected, flags = reference(votes, r[7], policy == "zero")
        ident = [str(line)] + r[1:7]
        id_columns = ["source_line"] + IDS[1:7]
        require([a[k] for k in id_columns] == ident, (line, "identity"))
        require([a[k] for k in ("sift", "hdiv", "hvar", "lrt", "mutation_taster")] ==
                ["NA" if v == "." else v for v in votes], (line, "call"))
        keys = "min_positive max_positive class zero five any all".split()
        require([a[k] for k in keys] == expected, (line, "vote bounds", expected, a))
        hist[a["min_positive"]] += 1
        for key, eligible in bins(profile, r[-2], r[-1]):
            row = next(masks, None)
            require(row and [row[k] for k in id_columns] == ident, (line, "mask key"))
            require(row["bin"] == key and row["eligible"] == code(eligible), (line, key))
            for mask, group in zip(MASKS, flags, strict=True):
                value = code(freq and yes for freq in eligible for yes in group)
                require(row[mask] == value, (line, mask, key, value, row[mask]))
                counts[(r[5], key, mask)][value] += 1
                cells[value] += 1
    require(next(masks, None) is None, "Extra memberships")
    count_rows = len(counts)
    for row in read(path, "counts"):
        key = (row["gene"], row["bin"], row["mask"])
        require(key in counts, ("Extra gene, bin or mask", key))
        c = counts.pop(key)
        require([int(row[k]) for k in ("min_variants", "max_variants", "unresolved")] ==
                [c["1"], c["1"] + c["NA"], c["NA"]], ("Gene count", key))
    require(not counts, "Omitted gene summaries")
    return dict(profile=profile, p127_all=policy, polyphen=poly, rows=len(source),
                membership_cells=cells, gene_summary_rows=count_rows, min_vote_histogram=hist)


def run(args):
    example = fixture(args.source / EXAMPLE.split("/")[-1])
    args.out.mkdir(exist_ok=False)
    result = dict(source=EXAMPLE, bytes=(args.source / EXAMPLE.split("/")[-1]).stat().st_size,
                  sha256=PIN, fixture="SnpSift dbNSFP 2.4 example. No cohort frequencies. Excluded 15 stop gains.",
                  binary_patterns=243, comparisons={}, failures_checked={})
    synth, categories = synthetic(), categorical()

    def check(tag, rows, profile, policy=None, poly=None, expected=0, selection=None):
        inputs = args.out / (tag + ".tsv")
        dest = args.out / tag
        if rows is not None:
            with inputs.open("x", encoding="utf-8", newline="") as f:
                w = csv.writer(f, delimiter="\t")
                w.writerow(HEADER)
                w.writerows(rows)
        cmd = [args.java, "-jar", str(args.jar), "missense-votes", "five", "--input", str(inputs),
               "--profile", profile, "--order", "position", "--build", "GRCh37",
               "--calls", "binary" if poly is None else "dbnsfp", "--out", str(dest)]
        if selection:
            cmd.extend(["--selected", str(selection)])
        if policy:
            cmd.extend(["--p127-all", policy])
        if poly:
            cmd.extend(["--polyphen", poly])
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        require(proc.returncode == expected, (tag, proc.returncode, proc.stderr[-900:]))
        warnings = (dest / "WARNINGS.md").read_text(encoding="utf-8")
        status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
        require(status["exit_code"] == expected and warnings, (tag, status))
        if expected:
            require(("SKIP3" if expected == 3 else "FAIL2") in warnings and not list(dest.glob("*.tsv")), tag)
            result["failures_checked"][tag] = expected
            return
        report = compare(dest, rows, profile, policy, poly)
        if rows is example:
            histogram = [report["min_vote_histogram"][str(i)] for i in range(6)]
            require(histogram == ([5, 14, 50, 27, 96, 25] if poly == "d" else [5, 10, 25, 27, 118, 32]), tag)
            require("MISSING EVIDENCE" in warnings and "NO DEFINITE MEMBERSHIPS" in warnings, tag)
        result["comparisons"][tag] = report

    for key in CUTOFFS:
        if key.startswith("p127"):
            for policy in ("zero", "inclusive"):
                check(key + "-" + policy, synth, key, policy)
        else:
            check(key, synth, key)
    for poly in ("d", "dp"):
        check("kdr-" + poly, example, "p152-methods", poly=poly)
        check("categorical-" + poly, categories, "p152-methods", poly=poly)
    check("missing", None, "p152-methods", expected=3)
    check("header", [], "p152-methods", expected=3)
    check("duplicate", synth[:2] + [synth[1]], "p152-methods", expected=2)
    check("all-unspecified", synth[:1], "p127-meta", expected=2)
    vcf = args.out / "canonical.vcf"
    vcf.write_text('##fileformat=VCFv4.2\n##VEP="v105"\n'
                   '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: '
                   'Allele|Consequence|Gene|Feature_type|Feature|BIOTYPE|ALLELE_NUM|CANONICAL|MANE_SELECT">\n'
                   '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                   '1\t1\t.\tA\tG\t.\tPASS\tCSQ=G|stop_gained|A|Transcript|T1|protein_coding|1||,'
                   'G|missense_variant|A|Transcript|T|protein_coding|1|YES|\n', encoding="utf-8")
    selected = args.out / "selected"
    proc = subprocess.run([args.java, "-jar", str(args.jar), "vep-tools", "--select", "canonical",
                           "--input", str(vcf), "--out", str(selected)], capture_output=True, text=True, timeout=120)
    require(proc.returncode == 0, proc.stderr[-900:])
    check("vep", synth[:1], "p127-regenie", "inclusive", selection=selected / "selected.tsv")
    mismatch = list(synth[0])
    mismatch[6] = "T1"
    check("mismatched-transcript", [mismatch], "p127-regenie", "inclusive",
          expected=2, selection=selected / "selected.tsv")
    reports = list(result["comparisons"].values())
    result.update(total_rows=sum(r["rows"] for r in reports),
                  total_membership_cells=sum(sum(r["membership_cells"].values()) for r in reports),
                  total_summary_rows=sum(r["gene_summary_rows"] for r in reports))
    with (args.out / "comparison.json").open("x", encoding="utf-8", newline="\n") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")
    print("PASS", result["total_rows"], "rows and", result["total_membership_cells"], "membership cells")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        if not args.jar.is_file():
            raise FileNotFoundError(args.jar)
        run(args)
    except FileNotFoundError as exc:
        print("SKIP3. Restore missing Java, JAR or fixture.", exc, file=sys.stderr)
        return 3
    except (ValueError, OSError, subprocess.SubprocessError, KeyError) as exc:
        print("FAIL2. Review the JAR, paths, and comparison. Use a fresh output directory.", exc, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
