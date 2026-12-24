# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare all Java scores and denominators with unmodified single-shot AoUPRS."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path
from fixture import MODES, TRAITS, generate


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as src:
        return list(csv.DictReader(src, delimiter="," if path.suffix == ".csv" else "\t"))


def run(cmd, root, mode, *options):
    path = root / mode
    proc = subprocess.run([*cmd, *options, "--out", str(path), "--no-config", "--no-log"],
                          capture_output=True, text=True, timeout=300)
    if proc.returncode != 0:
        raise ValueError(proc.stderr[-600:])
    assert json.loads((path / "analysis-status.json").read_text())["exit_code"] == 0
    return path


def scores(rows):
    assert len(rows) == 512
    assert [r["s"] for r in rows] == [f"{n:05}" for n in range(512)]
    return [(float(r["sum_weights"]), int(r["N_variants"])) for r in rows]


def local_calls(src, dest):
    # Duplicate the LGT/LA representation in reference.py to test the on-disk local input as well.
    with src.open() as f, dest.open("x", newline="\n") as g:
        for line in f:
            if line.startswith("##FORMAT="):
                g.write('##FORMAT=<ID=LGT,Number=1,Type=String,Description="Local genotype">\n')
                g.write('##FORMAT=<ID=LA,Number=.,Type=Integer,Description="Local allele map">\n')
            elif line.startswith("#"):
                g.write(line.rstrip("\n") + "\n")
            else:
                row = line.rstrip("\n").split("\t")
                selected = row[1] == "11"
                la = "0,2" if selected else "0,1,2" if "," in row[4] else "0,1"
                genotypes = ["./.:." if c == "./." else (c.replace("2", "1") if selected else c) + ":" + la
                             for c in row[9:]]
                g.write("\t".join(row[:8] + ["LGT:LA", *genotypes]) + "\n")


def compare(cmd, original, root):
    data = root / "data"
    generate(data)
    for p in data.iterdir():
        ref = original / "data" / p.name
        if p.name != "roster.tsv":
            assert digest(p) == digest(ref), p.name
            continue
        # PC generation can differ by a few ulps across libm implementations. The roster
        # is used only after scoring. Both calibration runs must use the same original file.
        left, right = read(p), read(ref)
        assert len(left) == len(right) == 512
        for a, b in zip(left, right):
            assert a.keys() == b.keys()
            for key in a:
                if key.startswith("PC"):
                    assert abs(float(a[key]) - float(b[key])) < 1e-14
                else:
                    assert a[key] == b[key]
        p.write_bytes(ref.read_bytes())
    local_calls(data / "calls.vcf", data / "local.vcf")
    results = {}
    for mode in MODES:
        opts = ["aouprs", "--mode", mode, "--assembly", "GRCh38", "--weights-dir", str(data)]
        current = run(cmd, root, mode, *opts, "--vcf", str(data / "calls.vcf"))
        report = read(current / "coverage.tsv")
        assert len(report) == len(TRAITS)
        exact = read(current / "full-precision.tsv")
        assert len(exact) == 512 * len(TRAITS)
        stats = {}
        for j, trait in enumerate(TRAITS):
            name = trait + "_scores.csv"
            ref = original / mode / trait
            raw = scores([r for r in exact if r["trait"] == trait])
            emitted = scores(read(current / name))
            truth = scores(read(ref / "exact.csv"))
            expected = scores(read(ref / "score" / name))
            found = read(ref / "score" / (trait + "_found_in_aou.csv"))
            assert len(found) == int(report[j]["joined_rows"]) == 71
            assert report[j]["trait"] == trait and report[j]["unmatched_loci"] == "1"
            assert report[j]["reused_rows"] == "1"
            assert emitted == expected, (mode, trait, next((i, a, b) for i, (a, b)
                                                         in enumerate(zip(emitted, expected)) if a != b))
            errors = []
            for i, ((x, n), (y, m)) in enumerate(zip(raw, truth)):
                assert n == m == expected[i][1] and math.isclose(x, y, rel_tol=1e-13, abs_tol=1e-13), (mode,trait,i,x,n,y,m)
                errors.append(abs(x-y))
            stats[trait] = dict(checked=len(truth), maximum_error=max(errors),
                                minimum_count=min(n for _, n in raw), maximum_count=max(n for _, n in raw),
                                matched_rows=len(found), score_csv_sha256=digest(current / name),
                                original_csv_sha256=digest(ref / "score" / name))
        if mode == "vds-local":
            local = run(cmd, root, "local-alleles", *opts, "--vcf", str(data / "local.vcf"))
            for f in [*current.glob("*.tsv"), *current.glob("*.csv")]:
                assert digest(f) == digest(local / f.name)
        calibrated = []
        for label, folder in (("native", current), ("original", root / (mode + "-scores"))):
            if label == "original":
                folder.mkdir()
                for t in TRAITS:
                    fn = t + "_scores.csv"
                    (folder / fn).write_bytes((original / mode / t / "score" / fn).read_bytes())
            outcome = run(cmd, root, mode + "-" + label, "calibrate", "--input", str(data / "roster.tsv"),
                          "--score-dir", str(folder))
            assert len(read(outcome / "calibrated.tsv")) == 512 and len(read(outcome / "deciles.tsv")) == 60
            calibrated.append({p.name: digest(p) for p in outcome.glob("*.tsv")})
        assert len(calibrated[0]) == 5 and calibrated[0] == calibrated[1]
        results[mode] = dict(scores=stats, calibration=calibrated[0], coverage=report)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir()
    results = compare([args.java, "-jar", str(args.jar), "prs-validation"], args.reference, args.out)
    summary = dict(jar_sha256=digest(args.jar), validation=results)
    (args.out / "checked.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf8")
    print("Verified", len(TRAITS)*len(MODES)*512, "scores and denominators across all three representations.")
