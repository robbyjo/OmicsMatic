# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare main-output SAM records with SAMBLASTER 0.1.25 on synthetic coordinates.

No participant data, reference sequences or raw reads are needed.
"""
import argparse
import csv
import gzip
import hashlib
import json
import random
import subprocess
import tempfile
from pathlib import Path


def row(name, flag, ref="A", pos=100, cigar="10M", mapq=42, tag=""):
    return f"{name}\t{flag}\t{ref}\t{pos}\t{mapq}\t{cigar}\t*\t0\t0\t*\t*{tag}\n"


def pair(name, x=100, y=400, a="10M", b="10M", flag1=99, flag2=147, ref="A"):
    return row(name, flag1, "A", x, a) + row(name, flag2, ref, y, b)


def directed():
    # Canonical endpoints at 100 and 409, despite a different CIGAR and mate order.
    yield pair("first")
    yield row("independent", 0, "A", 100)
    yield row("clipped", 355, "A", 123)
    yield row("clipped", 147, "A", 391, "6M1I1=1X4D2N2S3H")
    yield row("clipped", 99, "A", 105, "2H3S8M")
    yield row("clipped", 2147, "B", 654)
    yield row("swapped", 83, "A", 400) + row("swapped", 163, "A", 100)
    yield pair("other", ref="B")
    yield pair("other2", ref="B", flag1=65, flag2=145)
    yield pair("reverse", x=91, flag1=115)
    yield row("orphan", 89, "A", 103, "3S15M")
    yield row("orphan", 165, "*", 0, "*", 0)
    yield row("solo", 16, "A", 100, "10M")
    yield row("no-mate", 73, "A", 100, "50M")
    for i in range(2):
        yield row(f"unmapped{i}", 77, "*", 0, "*", 0) + row(f"unmapped{i}", 141, "*", 0, "*", 0)
    yield pair("flagged", x=501, flag1=1123)
    yield pair("next", x=501)
    yield pair("negative", x=2, a="10S10M")
    yield pair("negative2", x=3, a="11S10M")
    yield pair("strand1", x=901, y=901, a="1M", b="1M")
    yield pair("strand2", x=901, y=901, a="1M", b="1M", flag1=83, flag2=163)


def mixed():
    rng = random.Random(212025)
    blocks = []
    for i in range(3200):
        # Exercise both sides of bin boundaries, with exactly repeated blocks interspersed.
        if i and rng.random() < .36:
            one, two = rng.choice(blocks)
        else:
            x = rng.choice([rng.randrange(100, 249000000), 134217728 - 500 + rng.randrange(-3, 4)])
            y = rng.randrange(100, 242000000)
            a, b = rng.choice([(99, 147), (83, 163), (65,129), (81,145)])
            one = (a, "A", x, rng.choice(["10M", "4S5M2I1X2=", "2H8M7S", "8M2D4M", "20M3N1M"]))
            two = (b, rng.choice(["A", "B"]), y, rng.choice(["5M", "1H4S5M", "4M1I8M2S"]))
        blocks.append((one, two))
        order = (one, two) if rng.random() < .5 else (two, one)
        name = f"group{i}"
        for hit in order:
            yield row(name, *hit, mapq=rng.randrange(61), tag=f"\tRG:Z:{i%2}\tNM:i:0")
        if i % 6 == 0:
            yield row(name, 355, pos=70)
        if i % 19 == 0:
            yield row(name, 2195, pos=90)


def cases():
    header = "@HD\tVN:1.6\tSO:unsorted\tGO:query\n@SQ\tSN:A\tLN:249250621\n@SQ\tSN:B\tLN:243199373\n"
    small = "@SQ\tSN:A\tLN:10000\n@SQ\tSN:B\tLN:10000\n"
    lines = "".join(directed())
    yield "direct", header + lines, [], []
    yield "tiny", small + lines, [], []
    yield "existing", header + lines, ["--acceptDupMarks"], ["--accept-dup-marks", "yes"]
    yield "incomplete", header + row("missing", 99) + row("secondary", 355) + lines, \
        ["--ignoreUnmated"], ["--ignore-unmated", "yes"]
    yield "custom", header + lines, ["--maxReadLength", "1200"], ["--max-read-length", "1200"]
    yield "mixed", header + "".join(mixed()), [], []
    yield "empty", header, [], []


def dissect(content):
    headers, records = [], []
    for line in content.splitlines():
        (headers if line.startswith(b"@") else records).append(line)
    return headers, records


def compare(args, folder):
    ref = args.reference.resolve()
    version = subprocess.run([ref, "--version"], capture_output=True, check=True)
    assert version.stderr.strip() == b"samblaster: Version 0.1.25"
    reports = []
    for name, source, upstream, native in cases():
        content = source.encode("ascii")
        header, records = dissect(content)
        path = folder/(name+".sam.gz")
        path.write_bytes(gzip.compress(content, mtime=0))
        for mode in ["mark", "remove"]:
            result = subprocess.run([ref, *upstream, *(["--removeDups"] if mode == "remove" else [])],
                                    input=content, capture_output=True, check=True, cwd=folder)
            out = folder/(name+"-"+mode)
            subprocess.run([args.java, "-jar", args.jar.resolve(), "samblaster", mode, "--input", path,
                            "--out", out, *native], cwd=folder, check=True, capture_output=True)
            h1, expected = dissect(result.stdout)
            h2, got = dissect((out/"alignments.sam").read_bytes())
            # Each program appends its own provenance header. No other lines are exempted.
            assert h1[:-1] == h2[:-1] == header and h1[-1].startswith(b"@PG\t") and h2[-1].startswith(b"@PG\t")
            if expected != got:
                i = next((k for k, (x, y) in enumerate(zip(expected, got)) if x != y), min(len(got), len(expected)))
                raise ValueError((name, mode, i, expected[i:i+1], got[i:i+1]))
            status = json.loads((out/"analysis-status.json").read_text())
            assert status["status"] == ("completed" if got else "NO_RESULT")
            with (out/"summary.tsv").open(newline="") as f:
                summary, = csv.DictReader(f, delimiter="\t")
            assert int(summary["input_records"]) == len(records)
            assert int(summary["output_records"]) == len(got) == status["output_records"]
            assert int(summary["removed_records"]) == len(records)-len(got)
            if mode == "mark":
                assert len(got) == len(records)
                flagged = sum(bool(int(x.split(b"\t")[1]) & 1024) for x in got)
                assert flagged == int(summary["premarked_records"]) + int(summary["newly_flagged_records"])
            else:
                assert not any(int(x.split(b"\t")[1]) & 1024 for x in got)
            reports.append(dict(case=name, mode=mode, input_sha256=hashlib.sha256(content).hexdigest(),
                                records_sha256=hashlib.sha256(b"\n".join(got)).hexdigest(), counts=summary))
    by_key = {(x["case"], x["mode"]): x["counts"] for x in reports}
    assert int(by_key["mixed", "mark"]["duplicate_groups"]) > 1000
    assert int(by_key["tiny", "mark"]["duplicate_groups"]) > int(by_key["direct", "mark"]["duplicate_groups"])
    for name, code in [("missing", 3), ("incomplete", 2)]:
        out = folder/("control-"+name)
        result = subprocess.run([args.java, "-jar", args.jar.resolve(), "samblaster", "remove",
                                 "--input", folder/(name+".sam.gz"), "--out", out], cwd=folder, capture_output=True)
        assert result.returncode == code and not (out/"alignments.sam").exists()
        assert ("SKIP3" if code == 3 else "FAIL2") in (out/"WARNINGS.md").read_text(encoding="utf8")
    return dict(comparisons=reports, controls=dict(missing=3, incomplete=2),
                original_sha256=hashlib.sha256(ref.read_bytes()).hexdigest(),
                jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not args.reference.is_file():
        parser.exit(3, "SKIP3. Supply a permitted SAMBLASTER 0.1.25 executable for this comparison.\n")
    with tempfile.TemporaryDirectory() as temp:
        results = compare(args, Path(temp))
    with args.out.open("x", encoding="utf8") as dest:
        json.dump(results, dest, indent=2)


if __name__ == "__main__":
    main()
