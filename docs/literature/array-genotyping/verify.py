"""R040. Independent numerical checks of human array posterior scoring and contrast QC."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import statistics
import subprocess
import tempfile
import urllib.request

import numpy as np
import scipy
from scipy.special import softmax
from scipy.stats import multivariate_normal

COMMIT = "9ad9f1031af12ba93bb6c59fd336ffa30f19f21c"
FIXTURE = ("https://raw.githubusercontent.com/rcallahan/affymetrix-power-tools/" + COMMIT
           + "/sdk/chipstream/apt-convert-priors/test-posteriors.txt")
SHA = "610f8bf2d565fd6489883f190306e18d50a42f14400e873e5d6cce5bd89fb63c"
LABELS = ["AA", "AB", "BB"]
FIELDS = ["Mean", "Variance", "MeanStrength", "VarianceStrength", "YM", "YSS", "YXSS"]


def check(test, message):
    if not test:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, header, rows):
    with path.open("x", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(header)
        writer.writerows(rows)
    return path


def file_hash(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def execute(a, root, name, operation, source, *options, code=0):
    dest = root / name
    cmd = [a.java, "-jar", a.jar, "array-genotyping", operation, "--input", source, "--out", dest,
           "--no-config", "--no-log", *options]
    result = subprocess.run(cmd, cwd=root, capture_output=True, timeout=90)
    check(result.returncode == code, (name, result.returncode, result.stderr[-800:]))
    check(json.loads((dest / "analysis-status.json").read_bytes())["exit_code"] == code, name)
    if code:
        marker = "FAIL2" if code == 2 else "SKIP3"
        check(marker.encode() in result.stderr and marker in (dest / "WARNINGS.md").read_text(encoding="utf8")
              and not list(dest.glob("*.tsv")), name)
    return dest


def fixture(root):
    with urllib.request.urlopen(FIXTURE, timeout=60) as response:
        raw = response.read(100_000)
    check(hashlib.sha256(raw).hexdigest() == SHA, "Unexpected upstream posterior fixture")
    # Use the numeric cluster vectors as independent tests of the scoring kernel.
    # They are not study participants or Japonica NEO cluster estimates.
    records = csv.DictReader((x for x in io.StringIO(raw.decode()) if not x.startswith("#")), delimiter="\t")
    models = {r["id"]: np.array([r[g].split(",") for g in LABELS], dtype=np.float32).astype(float)
              for r in records}
    check(len(models) == 10, "Expected ten distinct APT example rows")
    compact = root / "compact.tsv"
    compact.write_bytes(raw)
    expanded = write(root / "expanded.tsv", ["id"]+[f"Cluster_{g}_{f}" for g in LABELS for f in FIELDS],
                     [[name, *params.ravel()] for name, params in models.items()])
    return models, compact, expanded


def synthetic(root, models):
    # Each block includes the same 10 numeric models. Evaluate cluster centers,
    # interpolated points, off-cluster signals, exact zeros and explicit missingness.
    rows = []
    for i in range(24):
        for key, matrix in models.items():
            if i == 23:
                pair = ["NA", "NA"]
            elif i == 22:
                pair = [0, 0]
            elif i < 3:
                x, y = matrix[i, [0, 4]]
                pair = [2**(y+x/2), 2**(y-x/2)]
            else:
                t = (i-3)/18
                x = t*matrix[0, 0]+(1-t)*matrix[2, 0]
                y = t*matrix[0, 4]+(1-t)*matrix[2, 4] + 0.2*math.cos(i)
                pair = [2**(y+x/2), 2**(y-x/2)]
            rows.append([f"simulation{i}", key, *pair])
    return write(root / "intensities.tsv", ["sample_id", "probeset_id", "a", "b"], rows)


def reference(row, models, weighted, inflate, ocean):
    if row["a"] == "NA":
        return None, "NA", "NC"
    la, lb = [math.log2(float(row[c]) or 0.001) for c in ("a", "b")]
    x, y = la-lb, (la+lb)/2
    scores = []
    matrix = models[row["probeset_id"]]
    for mx, vx, k, _, my, vy, cov in matrix:
        variance = np.array([[vx, cov], [cov, vy]]) * (1 + inflate/k)
        log = multivariate_normal.logpdf([x, y], mean=[mx, my], cov=variance)
        # Public APT uses a rounded two-pi constant. Retain its background scaling.
        log += math.log(2*math.pi/6.28318531)
        if weighted:
            log += math.log(k/sum(matrix[:, 2]))
        scores.append(log)
    probabilities = softmax([*scores, math.log(ocean) if ocean else -math.inf])
    best = max(range(3), key=lambda j: (probabilities[j], j))
    error = 1-probabilities[best]
    return [x, y, *probabilities, error], LABELS[best], LABELS[best] if error <= 0.15 else "NC"


def compare(a, root, data, models, path, weighted, inflate, ocean):
    name = "compact" if weighted else "expanded"
    options = [] if weighted else ["--weights", "equal", "--inflate", str(inflate), "--ocean", str(ocean)]
    dest = execute(a, root, name, "call", data, "--models", path, *options)
    actual = read(dest/"calls.tsv")
    fields = ["contrast", "size", "p_AA", "p_AB", "p_BB", "p_background", "error"]
    calls, samples, probes = Counter(), {}, {}
    deviation = 0.0
    for row, result in zip(read(data), actual, strict=True):
        sample, probe = row["sample_id"], row["probeset_id"]
        check(result["sample_id"] == sample and result["probeset_id"] == probe, row)
        numbers, forced, gt = reference(row, models, weighted, inflate, ocean)
        check(result["forced_call"] == forced and result["call"] == gt, (sample, probe, forced, gt, result))
        if numbers is None:
            check(all(result[k] == "NA" for k in fields), row)
        else:
            errors = [abs(float(result[k])-value) for k, value in zip(fields, numbers, strict=True)]
            check(max(errors) < 2e-11, errors)
            deviation = max(deviation, *errors)
        calls[gt] += 1
        samples.setdefault(sample, Counter())[gt] += 1
        probes.setdefault(probe, Counter())[gt] += 1
    for file, key, mapping in [("samples.tsv", "sample_id", samples), ("probesets.tsv", "probeset_id", probes)]:
        output = read(dest / file)
        check(len(output) == len(mapping), file)
        for row in output:
            tally = mapping[row[key]]
            check(all(int(row["n_"+g]) == tally[g] for g in LABELS + ["NC"]), row)
            called = sum(tally[g] for g in LABELS)
            rate = called/sum(tally.values())
            check(float(row["call_rate"]) == rate, row)
            if key == "sample_id":
                check(row["pass"] == str(rate >= 0.95).lower(), row)
                check(float(row["heterozygosity"]) == tally["AB"]/called if called else row["heterozygosity"] == "NA", row)
            else:
                maf = (min(tally["AA"], tally["BB"]) + tally["AB"]/2)/called
                check(float(row["maf"]) == maf, row)
    check(set(calls) == {"AA", "AB", "BB", "NC"}, calls)
    return {"comparisons": len(actual), "calls": calls, "max_abs_error": float(deviation)}


def qc(a, root):
    groups = [
        ([-0.6, -0.65, -0.67, -0.52, -0.7], [-0.9, -0.8, 0.11, 0.32, 0.29]),
        ([-0.5, -0.25, 0], [-0.1, 0.25, 0.251, 0.45, 0.8]),
        ([-0.8, -0.7, -0.85], [0.75, 0.7, 0.8, 0.82, 0.9]),
    ]
    data = [[i, channel, x] for i, pair in enumerate(groups)
            for channel, vals in zip(["GC", "AT"], pair) for x in vals]
    table = write(root / "contrasts.tsv", ["sample_id", "channel", "contrast"], data)
    dest = execute(a, root, "qc", "dqc", table, "--minimum", "0.8")
    output = read(dest / "dish.tsv")
    for (gc, at), result in zip(groups, output, strict=True):
        values = [float(np.float32(x)) for x in gc]
        center = np.float32(statistics.mean(values))
        sd = np.float32(statistics.stdev(values))
        threshold = float(center + np.float32(2)*sd)
        expected = sum(x >= threshold for x in at)/len(at)
        check(float(result["threshold"]) == threshold and math.isclose(float(result["dqc"]), expected), result)
        check(result["pass"] == str(expected>=0.8).lower(), result)
    return [float(x["dqc"]) for x in output]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for opt in ("jar", "java", "source", "out"):
        p.add_argument("--"+opt, type=lambda s: Path(s).absolute(), required=True)
    a = p.parse_args()
    check(not a.out.exists(), "Choose a new output file")
    result = {"jar_sha256": file_hash(a.jar), "upstream_fixture": FIXTURE, "fixture_sha256": SHA,
              "numpy": np.__version__, "scipy": scipy.__version__}
    with tempfile.TemporaryDirectory(dir=a.source) as tmp:
        root = Path(tmp)
        models, compact, expanded = fixture(root)
        data = synthetic(root, models)
        result["default"] = compare(a, root, data, models, compact, True, 0, 1e-5)
        result["equal_inflated"] = compare(a, root, data, models, expanded, False, 0.75, 0.)
        result["dqc"] = qc(a, root)
        execute(a, root, "skip", "call", root/"absent.tsv", code=3)
        execute(a, root, "fail", "dqc", data, "--minimum", "2", code=2)
        result["diagnostics"] = {"absent": 3, "invalid": 2}
    check(file_hash(a.jar) == result["jar_sha256"], "JAR changed")
    with a.out.open("x", encoding="utf8") as f:
        json.dump(result, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")
    print("PASS. Public posterior parameters, simulated allele intensities, contrast QC and diagnostics.")


if __name__ == "__main__":
    main()
