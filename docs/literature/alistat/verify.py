#!/usr/bin/env python3
"""Compare native statistics on synthetic character matrices to SQUID Alistat 1.9g. Python 3.9+."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import subprocess
import tempfile


def check(condition, msg):
    if not condition:
        raise ValueError(msg)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def file_hash(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def cases():
    yield "unequal", ["AxS_.~", "AAS-CC", "-XS___"]
    yield "extrema", ["AAAA", "AAAB", "AABB", "BBBB"]
    yield "ties", ["XXX", "XXY", "XYX", "YXX"]
    yield "duplicates", ["abX", "AbX", "ABx"]
    yield "none", ["AAAA", "BBBB", "CCCC"]
    yield "disjoint", ["A__-", "_A_-", "~.A-"]
    yield "gap-only", ["----", "~~~~", "....", "____"]
    yield "some-empty", ["A-A", "---", "AAA"]
    yield "symbols", ["XBbZ", "XBBB", "XbZB"]
    yield "singleton", ["AaX"]
    yield "round-half-even", ["A"*8, "ABBBBBBB"]
    yield "round-up", ["A"*8, "AAABBBBB"]
    yield "neighbors", ["AAAAAAAAAA", "AAAABBBBAA", "AAAABAABAA", "AAAABBBABB"]
    # The same generated inputs exercise summation order on each platform.
    rng = random.Random(17045)
    for n, width in [(5, 81), (11, 201), (29, 93), (97, 25), (205, 33)]:
        yield f"rows-{n}", ["".join(rng.choice("AaXXBB-.~_") for _ in range(width)) for __ in range(n)]


def pairs_sha(pairs):
    return digest("".join(f"{i}\t{j}\t{a}\t{b}\t{v}\n" for i, j, a, b, v in sorted(pairs)).encode())


def squids(binary, root, path, case):
    pairfile = root/"id.txt"
    cmd = [binary, "-q", "--informat", "a2m", "--identmx", pairfile]
    if case == "neighbors":
        cmd.append("-a")
    out = subprocess.run(cmd + [path], cwd=root, capture_output=True, check=True, timeout=60)
    check(not out.stderr, out.stderr)
    entries = {}
    members = []
    for line in out.stdout.decode().splitlines():
        if ": " in line:
            key, val = line.split(":", 1)
            entries[key] = val.strip().rstrip("%")
        if line.startswith("* "):
            members.append(line.split()[1:])
    rows = [entries[k] for k in (
        "Number of sequences", "Total # residues", "Smallest", "Largest", "Average length",
        "Alignment length", "Average identity", "Most related pair", "Most unrelated pair", "Most distant seq")]
    pairs = []
    for line in pairfile.read_text().splitlines():
        i, j, left, right, val = line.split()
        pairs.append((int(i)+1, int(j)+1, left, right, val))
    if case == "singleton":
        check("nan" in rows[6].lower() and rows[7:] == ["0", "100", "0"], rows)
        rows[6:] = ["NA"]*4
    if case == "neighbors":
        check(len(members) == 4, members)
    return dict(values=rows, count=len(pairs), pairs_sha256=pairs_sha(pairs), members=members)


def table(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def native(args, root, paths):
    manifest = root/"families.tsv"
    manifest.write_bytes(("family\tinput\n"+"".join(f"{k}\t{p.name}\n" for k, p in paths.items())).encode())
    result = root/"reports"
    subprocess.run([args.java, "-jar", args.jar.resolve(), "alistat", "summarize", "--manifest", manifest,
                    "--pairs", "yes", "--out", result, "--no-config"], cwd=root, timeout=90, check=True)
    summaries = table(result/"summary.tsv")
    check([r["family"] for r in summaries] == list(paths), "Family order mismatch")
    pairs = {k: [] for k in paths}
    for p in table(result/"pairs.tsv"):
        pairs[p["family"]].append((int(p["i"]), int(p["j"]), p["id_i"], p["id_j"], p["identity"]))
    selected = [[m[k] for k in ("id", "length", "best_pct", "best_id", "worst_pct", "worst_id")]
                for m in table(result/"members.tsv") if m["family"] == "neighbors"]
    reports = {}
    for r in summaries:
        name = r["family"]
        check(r["status"] == ("NO_RESULT" if name == "singleton" else "completed"), r)
        values = [r[k] for k in ("sequences","total_residues","smallest","largest","average_length",
                                  "alignment_length","average_identity_pct","most_related_pair_pct",
                                  "most_unrelated_pair_pct","most_distant_seq_pct")]
        check(int(r["pair_count"]) == len(pairs[name]), name)
        reports[name] = dict(values=values, count=len(pairs[name]), pairs_sha256=pairs_sha(pairs[name]),
                             members=selected if name == "neighbors" else [])
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--reference", type=Path)
    mode.add_argument("--jar", type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists() or (args.jar and not args.baseline):
        parser.error("Choose a fresh output and pass --baseline when comparing Java")
    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        paths = {}
        for name, values in cases():
            path = root/(name+".afa")
            path.write_bytes("".join(f">row{i} example\n{v}\n" for i, v in enumerate(values,1)).encode())
            paths[name] = path
        if args.reference:
            binary = args.reference.resolve(strict=True)
            version = subprocess.check_output([binary,"-h"], text=True).splitlines()[1]
            check("SQUID 1.9g" in version, version)
            result = dict(version=version, executable_sha256=file_hash(binary))
            reports = {k: squids(binary, root, p, k) for k, p in paths.items()}
        else:
            original = json.loads(args.baseline.read_text(encoding="utf8"))
            check("SQUID 1.9g" in original["version"], "Wrong reference")
            result = dict(jar_sha256=file_hash(args.jar), baseline_sha256=file_hash(args.baseline))
            reports = native(args, root, paths)
        for name, report in reports.items():
            report["input_sha256"] = file_hash(paths[name])
            n = int(report["values"][0])
            check(report["count"] == n*(n-1)//2, name)
            if args.jar:
                check(report == original["cases"][name], (name, report, original["cases"][name]))
        if args.jar:
            check(reports == original["cases"], "Unexpected reference cases")
        result.update(cases=reports, pairs=sum(r["count"] for r in reports.values()))
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    print(len(reports), "cases and", result["pairs"], "pairs")


if __name__ == "__main__":
    main()
