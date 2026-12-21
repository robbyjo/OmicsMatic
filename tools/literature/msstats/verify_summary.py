"""Check both native MSstats stages against summary_reference.R and saved spike-in results."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import subprocess
import tempfile
from pathlib import Path

DOCS = Path(__file__).resolve().parents[3] / "docs/literature/msstats"
INPUT_SHA = "f8faf009b3900fb1dc2dbb81f48e96ddfad7c42964a84e28d9b1fe1cd006a07e"
RUN = "LogIntensities MissingPercentage TotalGroupMeasurements NumMeasuredFeature NumImputedFeature"
STATS = "log2FC SE Tvalue DF pvalue adj.pvalue MissingPercentage ImputationPercentage ci95_lower ci95_upper"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def check(actual, expected, count, keys, names, exact):
    def index(rows):
        result = {tuple(row[k] for k in keys.split()): row for row in rows}
        if len(result) != count or len(rows) != count:
            raise ValueError(f"{keys} expected {count} unique rows, got {len(result)} of {len(rows)}")
        return result
    a, b = index(actual), index(expected)
    if a.keys() != b.keys():
        raise ValueError(f"Unexpected keys for {keys}: {sorted(a.keys() ^ b.keys())[:3]}")
    errors = dict.fromkeys(names.split(), 0.)
    for k, row in a.items():
        for column in exact.split():
            if row[column] != b[k][column]:
                raise ValueError(f"{k} {column} differs: {row[column]} vs {b[k][column]}")
        for column in errors:
            x, y = row[column], b[k][column]
            if x == y == "NA":
                continue
            delta = abs(float(x) - float(y))
            if not math.isfinite(delta) or delta > 1e-9:
                raise ValueError(f"{k} {column} differs: {x} vs {y}")
            errors[column] = max(errors[column], delta)
    return errors


def verify(args, work):
    def run(mode, name, *opts):
        dest = work / name
        subprocess.run([args.java, "-jar", args.jar, "msstats", mode, *opts, "--out", dest],
                       cwd=work, check=True)
        return dest / "results"

    features = args.reference / "features.tsv"
    if hashlib.sha256(features.read_text(encoding="utf-8").encode()).hexdigest() != INPUT_SHA:
        raise ValueError("Regenerate features.tsv with the pinned MSstats 4.8.7 spike-in dataset")
    contrasts = work / "contrasts.tsv"
    with contrasts.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        groups = [f"C{i}" for i in range(1, 7)]
        writer.writerow(["Label", *groups])
        for lo, hi in itertools.combinations(groups, 2):
            writer.writerow([hi + "-" + lo, *[(g == hi) - (g == lo) for g in groups]])
    cases = {}
    for mode in ("none", "equalizeMedians", "quantile"):
        summary = run("summarize-native", mode, "--features", features, "--normalization", mode)
        result = run("compare-native", mode + "-stats", "--runs", summary / "protein-runs.tsv",
                     "--contrasts", contrasts)
        cells = read(summary / "processed-features.tsv")
        runs = read(summary / "protein-runs.tsv")
        stats = read(result / "comparisons.tsv")
        ref = {name: read(args.reference / f"{mode}-{name}.tsv")
               for name in ("features", "runs", "contrasts")}
        errors = {
            "features": check(cells, ref["features"], 2070, "PROTEIN FEATURE originalRUN",
                              "INTENSITY ABUNDANCE newABUNDANCE predicted", "RUN censored"),
            "runs": check(runs, ref["runs"], 107, "Protein originalRUN", RUN, "RUN GROUP SUBJECT more50missing"),
            "contrasts": check(stats, ref["contrasts"], 90, "Protein Label", STATS, "issue"),
        }
        if mode != "quantile":
            def saved(name):
                return [row for row in read(DOCS / f"SPIKEIN-{name}.tsv") if row["normalization"] == mode]
            errors["saved_runs"] = check(runs, saved("RUNS"), 107, "Protein originalRUN",
                                         RUN, "RUN GROUP SUBJECT more50missing")
            errors["saved_stats"] = check(stats, saved("CONTRASTS"), 90, "Protein Label", STATS, "issue")
        cases[mode] = dict(features=len(cells), runs=len(runs), contrasts=len(stats),
                           imputed=sum(row["predicted"] != "NA" for row in cells),
                           omitted=sum(row["newABUNDANCE"] == "NA" for row in cells),
                           max_abs_error=errors)
    return dict(status="PASS", jar_sha256=sha(args.jar), input_sha256=INPUT_SHA,
                reference_sha256={p.name: sha(p) for p in sorted(args.reference.glob("*.tsv"))},
                comparisons=sum(r["contrasts"] for r in cases.values()), cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    options.jar = options.jar.resolve(strict=True)
    options.reference = options.reference.resolve(strict=True)
    with tempfile.TemporaryDirectory() as folder:
        report = verify(options, Path(folder))
    with options.out.open("x", encoding="utf-8") as output:
        json.dump(report, output, indent=2)
        output.write("\n")
