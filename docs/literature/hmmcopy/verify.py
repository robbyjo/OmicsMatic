"""Verify Java HMMcopy against source functions and compiled upstream kernels."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

PINS = {
    "sc.R": "678bfe66ccbcef00838eecb983306ab925100e1d6173905479280c8c0e58540a",
    "bio-segmentation.R": "e58624d54ec7984de29d3413343144dc46c994663feed9f4bd8c1b0dd6d9956c",
    "bio-forward_backward.c": "93c1f0c3a057220c814ab946deca77e0f2c8e9aac2ecbcb5c0b2b55a17e036aa",
    "bio-viterbi.c": "a76563ba13785df37ae09b02cae18f579b443c35b615d0261f137fff1894f587",
    "bio-register.c": "6e6cfd89e10ec15495e60ecc8f2b82fb65696ebf6d70c94cbca8c6aa682170e3",
    "bio-hmmcopy.h": "49041cd3134a4b0c44167fd6c1d1e2d79f157bcc8d4591744ca91ff1eafc3593",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def generate(file, second):
    with file.open("w", newline="", encoding="ascii") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow("cell_id chr start end reads gc map cor_gc copy valid ideal modal_curve modal_quantile cor_map".split())
        profiles = [("1", [(320, 2), (90, 1)]), ("2", [(183, 1), (232, 3)]),
                    ("3", [(279, 2), (84, 4)]), ("X", [(75, 2)])]
        if second:
            profiles = [("1", [(250, 3), (199, 4)]), ("2", [(220, 2), (95, 1)]),
                        ("3", [(75, 5), (240, 3)])]
        profiles.append(("10", [(50, 2)]))
        for c, blocks in profiles:
            i = 0
            for count, state in blocks:
                for _ in range(count):
                    x = state / (3.02 if second else 2.07) + ((i * 37 + 3) % 71 - 35) * .0027
                    if i in [44, 45]:
                        x = 1.8
                    writer.writerow(["synthetic", c, i*500000+1, (i+1)*500000, int(175*x), .48,
                                     .99, "NA" if second and i == 44 else format(x, ".8f"), 2*x, "TRUE", "FALSE" if i in [44,45] else "TRUE",
                                     1, .5, 1])
                    i += 1


def rows(path):
    with path.open(newline="", encoding="utf8") as stream:
        return list(csv.DictReader(stream, delimiter="\t" if path.suffix == ".tsv" else ","))


def run(args, file, name, expected=0):
    directory = args.work / name
    proc = subprocess.run([args.java, "-jar", args.jar, "hmmcopy", "fit", "--input", file,
                           "--out", directory, "--no-config", "--no-log"],
                          capture_output=True, text=True, timeout=180)
    assert proc.returncode == expected, (proc.returncode, proc.stderr)
    assert json.loads((directory / "analysis-status.json").read_text())["exit_code"] == expected
    if expected:
        mark = "SKIP3" if expected == 3 else "FAIL2"
        assert mark in proc.stderr and mark in (directory / "WARNINGS.md").read_text()
        assert not list(directory.glob("*.tsv"))
    return directory


def compare(args, index):
    file = args.work / f"input{index}.tsv"
    generate(file, index == 2)
    native = run(args, file, f"java{index}")
    ref = args.work / f"ref{index}"
    subprocess.run([args.rscript, "--vanilla", Path(__file__).with_name("reference.R"),
                    args.source, file, ref], check=True, timeout=240)
    errors = {}

    def match(key, x, y, atol=0):
        if x == "NA" or y == "NA":
            assert x == y, (key, x, y)
            return
        if float(x) == float(y) and math.isinf(float(x)):
            return
        delta = abs(float(x)-float(y))
        assert delta <= atol, (key, x, y)
        errors[key] = max(delta, errors.get(key, 0))

    def compare_rows(table, original, column):
        native_rows = rows(native / table)
        reference_rows = rows(ref / "0" / original)
        assert len(native_rows) == len(reference_rows) > 0
        for x, y in zip(native_rows, reference_rows, strict=True):
            for key in ("cell_id", "chr"):
                assert x[key] == y[key]
            for key in ("start", "end", "state"):
                match(key, x[key], y[key])
            match(column, x[column], y[column], 1e-10)
        return len(native_rows)

    n = compare_rows("bins.tsv", "reads.csv", "copy")
    ns = compare_rows("segments.tsv", "segs.csv", "median")
    summary = rows(native / "candidates.tsv")
    assert [x["multiplier"] for x in summary] == list("123456")
    pick, = [row for row in summary if row["selected"] == "true"]
    assert rows(ref / "0/reads.csv")[0]["multiplier"] == pick["multiplier"]
    for row in summary:
        folder = ref / row["multiplier"]
        metrics, = rows(folder / "metrics.csv")
        for key in ("true_multiplier", "log_likelihood", "scaled_halfiness"):
            match(key, row[key], metrics[key], 1e-7)
        assert len(rows(folder / "segs.csv")) == int(row["segments"])
    return dict(bins=n, segments=ns, multiplier=int(pick["multiplier"]),
                max_abs_errors=errors, fixture_sha256=sha(file))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so checks are active")
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "rscript", "source", "work", "receipt"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    for name, digest in PINS.items():
        assert sha(args.source / name) == digest, name
    args.work.mkdir()
    cases = [compare(args, index) for index in (1, 2)]
    run(args, args.work / "absent.tsv", "missing", 3)
    invalid = args.work / "duplicate.tsv"
    content = (args.work / "input1.tsv").read_bytes()
    invalid.write_bytes(content + content.splitlines()[1] + b"\n")
    run(args, invalid, "duplicate", 2)
    receipt = dict(jar_sha256=sha(args.jar), fixture="synthetic corrected human profiles",
                   cases=cases, source_sha256=PINS, exit_codes=[0, 2, 3])
    with args.receipt.open("x", encoding="utf8") as stream:
        json.dump(receipt, stream, indent=2)
        stream.write("\n")
    print(cases)
