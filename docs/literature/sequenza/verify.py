# SPDX-License-Identifier: GPL-3.0-or-later
"""Validate Sequenza extraction, full BAF grids and calls against original R releases."""
import argparse
import csv
import io
import json
import math
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile
import zipfile

import fetch

HERE = Path(__file__).resolve().parent
CURRENT = "3.0.0"
LEGACY = "2.1.2"


def require(test, reason):
    if not test:
        raise ValueError(reason)


def rows(p):
    with p.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(a, b, columns, label, tolerance):
    require(len(a) == len(b) > 0, label + " row count")
    err = {}
    for col in columns:
        d = [abs(float(x[col]) - float(y[col])) for x, y in zip(a, b)]
        require(all(x <= tolerance for x in d), f"{label} {col} maximum absolute error {max(d)}")
        err[col] = max(d)
    return err


def check_fit(dest, oracle, version):
    p = rows(dest / "posterior.tsv")
    g = rows(oracle / (version + "-grid.tsv"))
    require(len(p) == 5551, "Expected the full default grid")
    grid = compare(p, g, ["cellularity", "ploidy", "probability"], version, 1e-10)
    require(abs(math.fsum(float(r["probability"]) for r in p) - 1) < 1e-10, "Normalization")
    fit = rows(dest / "fit.tsv")
    ref = rows(oracle / (version + "-fit.tsv"))
    compare(fit, ref, list(ref[0]), "Fit and intervals", 1e-12)
    require(len(fit) == 1 and fit[0]["maxima"] == "1" and fit[0]["segments"] == "127", "Eligibility")
    calls = rows(dest / "calls.tsv")
    truth = rows(oracle / (version + "-calls.tsv"))
    require(len(calls) == len(truth) == 197, "Loss of segments")
    require(sum(row["used"] == "true" for row in calls) == 127, "Fit count")
    for x, y, seg in zip(calls, truth, rows(oracle / "segments.tsv")):
        require(x["status"] == "CALLED", "Missing call")
        for key in ["chromosome", "start.pos", "end.pos", "CNt", "A", "B"]:
            require(x[key] == y[key], f"{version} disagreement at {x['chromosome']} {x['start.pos']} {key}")
        use = (int(seg["end.pos"]) - int(seg["start.pos"]) >= 3000000 and
               int(seg["N.ratio"]) > 10 and int(seg["N.BAF"]) > 1 and seg["chromosome"] != "Y")
        require(use == (x["used"] == "true"), "Eligibility mismatch")
    errors = compare(calls, truth, ["LPP"], version, 1e-9)
    return dict(points=len(p), grid_max_absolute_error=grid, fit=fit[0],
                segment_calls=len(calls), lpp_max_absolute_error=errors["LPP"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "inputs", "lib3", "lib2", "rscript", "out"):
        ap.add_argument("--" + name, type=Path, required=True)
    ap.add_argument("--java", default="java")
    ap.add_argument("--oracle", type=Path, help="Reuse both original reference.R results")
    args = ap.parse_args()
    if args.out.exists():
        ap.error("Supply an unused output name")
    fetch.verify(args.inputs)
    report = dict(jar_sha256=fetch.digest(args.jar), inputs={k: h for k, (_, h) in fetch.FILES.items()},
                  verifier_sha256={p.name: fetch.digest(p) for p in sorted(HERE.iterdir())
                                   if p.suffix in (".R", ".py")})
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        seqz = folder / "example.seqz.txt.gz"
        with tarfile.open(args.inputs / "sequenza_3.0.0.tar.gz") as a:
            for item in (seqz, Path(str(seqz) + ".tbi")):
                item.write_bytes(a.extractfile("sequenza/inst/extdata/" + item.name).read())
        oracle = args.oracle or folder / "reference"
        lib3 = str(args.lib3.resolve())
        env = dict(os.environ, R_LIBS_USER=lib3, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        if not args.oracle:
            oracle.mkdir()
            for version, libs in [(CURRENT, lib3), (LEGACY, str(args.lib2.resolve()) + os.pathsep + lib3)]:
                subprocess.run([args.rscript, "--vanilla", HERE / "reference.R", version, seqz, oracle],
                               env=dict(env, R_LIBS_USER=libs), check=True)
        report["reference_sha256"] = {p.name: fetch.digest(p) for p in sorted(oracle.glob("*.tsv"))}
        require(len(report["reference_sha256"]) == 7, "Expected seven R output tables")
        cli = [args.java, "-Xmx2g", "-jar", args.jar, "sequenza"]

        def run(name, *opts, expected=0):
            out = folder / name
            proc = subprocess.run(cli + list(opts) + ["--out", out], env=env)
            require(proc.returncode == expected, name + " exit code")
            status = json.loads((out / "analysis-status.json").read_text())
            require(status["exit_code"] == expected and (out / "WARNINGS.md").is_file(), name + " diagnostics")
            if expected:
                require(not any(out.glob("*.tsv")), name + " partial results")
            return out

        d = run("v3", "extract", "--seqz", seqz, "--sex", "female", "--assembly", "hg19",
                "--rscript", args.rscript.resolve())
        require(int((d / "repeated-positions.txt").read_text()) == 54, "Repeated positions")
        require(rows(d / "segments.tsv") == rows(oracle / "segments.tsv"), "R extraction changed")
        avg = (d / "average-depth-ratio.txt").read_text().strip()
        require(avg == (oracle / "average.txt").read_text().strip(), "Average depth ratio")
        report["average_depth_ratio"] = float(avg)
        report[CURRENT] = check_fit(d, oracle, CURRENT)
        v3 = run("segments", "fit", "--segments", d / "segments.tsv", "--version", CURRENT,
                 "--average-depth-ratio", avg, "--sex", "female")
        for f in ("calls.tsv", "posterior.tsv", "fit.tsv"):
            require(fetch.digest(v3 / f) == fetch.digest(d / f), "Different direct fit " + f)
        old = run("v2", "fit", "--segments", d / "segments.tsv", "--version", LEGACY, "--sex", "female")
        report[LEGACY] = check_fit(old, oracle, LEGACY)
        report["between_release_call_changes"] = sum(
            (a["CNt"], a["B"]) != (b["CNt"], b["B"])
            for a, b in zip(rows(d / "calls.tsv"), rows(old / "calls.tsv")))
        run("missing", "extract", "--seqz", seqz, "--sex", "female", "--assembly", "hg19",
            "--rscript", folder / "not-installed", expected=3)
        run("mismatch", "fit", "--segments", d / "segments.tsv", "--sex", "female",
            "--version", LEGACY, "--average-depth-ratio", avg, expected=2)

        # Withhold all five published result columns before invoking the research calculation.
        with zipfile.ZipFile(args.inputs / "P042.zip") as z:
            raw = z.read("breast_cancer-" + fetch.REV + "/Example_data/df_her2.tsv").decode()
        reader = csv.DictReader(io.StringIO(raw), delimiter="\t")
        data = list(reader)
        measurements = folder / "measurements.tsv"
        with measurements.open("w", encoding="utf8", newline="") as f:
            writer = csv.DictWriter(f, reader.fieldnames[:9], delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(data)
        actual = rows(run("study", "her2", "--input", measurements) / "her2.tsv")
        require(len(actual) == len(data) == 10, "Study example count")
        error = compare(actual, data, reader.fieldnames[9:13], "Study contrasts", 1e-12)
        for x, y in zip(actual, data):
            require(x["tumor_id"] == y["tumor_id"] and x["focal"] == y["focal"], "Study identifier or flag")
            category = ("focal" if y["focal"] == "TRUE" else
                        "broad" if float(y["delta_CN_padding_5mbp"]) >= 1 else "no amp")
            require(x["category"] == category, "Study category")
        report["p042"] = dict(examples=len(data), max_absolute_error=error,
                              focal=sum(x["focal"] == "TRUE" for x in actual),
                              broad=sum(x["category"] == "broad" for x in actual))
    report["status"] = "PASS"
    report["scope"] = "Both models use the same public 3.0.0 extraction. P042 examples are downstream only."
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")
    print("PASS. Extraction, both model grids and segment calls, P042 examples and failure handling.")


if __name__ == "__main__":
    main()
