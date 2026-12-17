#!/usr/bin/env python3
"""Compare synthetic coordinates on a Linux reference host and a Java host. Python 3.9+."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile


def digest(data):
    return hashlib.sha256(data).hexdigest()


def checksum(path):
    with path.open("rb") as src:
        h = hashlib.sha256()
        for chunk in iter(lambda: src.read(1048576), b""):
            h.update(chunk)
        return h.hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fixtures():
    # Every nonempty subinterval, including touching and partially overlapping requests.
    for row, cigar in enumerate(("8=", "3=2I2=1D1X2=", "1X3D1=1I2X3I1=", "2M3I1M4D3M",
                                "1=1I1=1I1=1D1X", "2=1D2I3=2I1D2X", "1X", "5=3X4=2D3=")):
        ops = [(int(n), op) for n, op in re.findall(r"(\d+)(.)", cigar)]
        target = sum(n for n, op in ops if op != "I")
        query = sum(n for n, op in ops if op != "D")
        block = sum(n for n, op in ops)
        matches = sum(n for n, op in ops if op in "=M")
        paf = "".join(f"q{i}\t80\t{10+i}\t{10+i+query}\t{strand}\tt\t99\t3\t{3+target}"
                      f"\t{matches}\t{block}\t{45+i}\tcg:Z:{cigar}\n"
                      for i, strand in enumerate("+-"))
        bed = "".join(f"t\t{lo}\t{hi}\tb{lo}_{hi}\n" for lo in range(target+5)
                      for hi in range(lo+1, target+6) if not (lo < 3 and hi > 3+target))
        yield f"slices-{row}", bed + "absent\t1\t3\tother\n", paf
        # 0.1.29 emits an empty id:Z: only on the strict containment fast path.
        yield f"contains-{row}", f"t\t1\t{target+4}\touter\n", paf
    yield "empty", "t\t0\t3\tleft\nt\t4\t8\tright\n", (
        "q\t12\t3\t4\t-\tt\t12\t3\t4\t1\t1\t60\tcg:Z:1=\n")
    yield "unnamed", "t\t0\t3\n", "q\t10\t0\t3\t+\tt\t10\t0\t3\t3\t3\t60\tcg:Z:3=\n"


def upstream(binary, bed, paf, case):
    result = subprocess.run([binary, "liftover", "--bed", bed, paf], capture_output=True,
                            env=dict(os.environ, RAYON_NUM_THREADS="1"), timeout=30, check=True)
    log = result.stderr.decode()
    require(not re.search("warn|error|panic", log, re.I), log)
    for line in result.stdout.decode().splitlines():
        f = line.split("\t")
        require(len(f) == 14 and f[12].startswith("id:Z:") and f[13].startswith("cg:Z:"), line)
        name = f[12][5:]
        if case.startswith("contains-"):
            require(name == "", "Upstream strict-containment ID behavior changed")
            name = "outer"  # Single known request. Check the native ID independently.
        yield [name, *f[:12], f[13][5:]]


def table(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def native(args, bed, paf, case):
    out = bed.parent / case
    subprocess.run([str(Path(args.java).resolve()) if Path(args.java).is_file() else args.java, "-jar", args.jar.resolve(strict=True), "rustybam", "liftover", "--bed", bed, "--paf", paf,
                    "--out", out], cwd=bed.parent, timeout=60, check=True, capture_output=True)
    status = json.loads((out / "analysis-status.json").read_text(encoding="utf8"))
    require(status["status"] == ("NO_RESULT" if case == "empty" else "completed"), status)
    hits = table(out / "mappings.tsv")
    requests = table(out / "requests.tsv")
    require(len(requests) == len(bed.read_bytes().splitlines()), case)
    require(len(hits) == status["output_records"] == sum(int(r["mappings"]) for r in requests), case)
    for hit in hits:
        req = requests[int(hit["bed_row"])-1]
        require(req["id"] == hit["id"], hit)
        yield [hit["id"]] + [hit[k] for k in (
            "query", "query_length", "query_start", "query_end", "strand", "target",
            "target_length", "target_start", "target_end", "aligned_pairs", "block_length", "mapq", "cigar")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--reference", type=Path)
    mode.add_argument("--jar", type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose a fresh output path")
    if args.reference:
        binary = args.reference.resolve(strict=True)
        version = subprocess.check_output([binary, "--version"], text=True, timeout=10).strip()
        require(version == "rustybam 0.1.29", version)
        report = dict(version=version, executable_sha256=checksum(binary))
    else:
        if not args.baseline:
            parser.error("Pass the 0.1.29 reference JSON via --baseline")
        baseline = json.loads(args.baseline.read_text(encoding="utf8"))
        require(baseline["version"] == "rustybam 0.1.29", "Wrong reference version")
        report = dict(jar_sha256=checksum(args.jar), baseline_sha256=checksum(args.baseline))
    cases = {}
    with tempfile.TemporaryDirectory() as folder:
        bed, paf = Path(folder)/"loci.bed", Path(folder)/"aligned.paf"
        for case, regions, rows in fixtures():
            bed.write_bytes(regions.encode())
            paf.write_bytes(rows.encode())
            result = (upstream(binary, bed, paf, case) if args.reference else native(args, bed, paf, case))
            data = sorted("\t".join(record) for record in result)
            cases[case] = dict(requests=len(regions.splitlines()), mappings=len(data), bed_sha256=checksum(bed),
                               paf_sha256=checksum(paf), sorted_sha256=digest("\n".join(data).encode()))
            if args.jar:
                require(cases[case] == baseline["cases"][case], (case, cases[case], baseline["cases"][case]))
    if args.jar:
        require(cases == baseline["cases"], "Unexpected reference cases")
    report.update(cases=cases, requests=sum(c["requests"] for c in cases.values()),
                  mappings=sum(c["mappings"] for c in cases.values()))
    with args.out.open("x", encoding="utf8", newline="\n") as out:
        json.dump(report, out, indent=2)
        out.write("\n")
    print(len(cases), "cases,", report["requests"], "requests,", report["mappings"], "mappings")


if __name__ == "__main__":
    main()
