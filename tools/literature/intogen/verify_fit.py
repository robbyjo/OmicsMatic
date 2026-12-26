# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native IntOGen fitting and optional refinement to the pinned v2023 release.
All tables are synthetic. Run this file with the compiled release environment on PYTHONPATH.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import zipfile

from original_combination import METHODS, WORKFLOW_ORDER, make

SOURCE_SHA256 = "2d0fa9ba7447f56b1580bb89c22e62a08d6d1e5df4c4313b965522b9ce89f2b9"
CASES = {"seven": 12, "five": 40, "control": 40, "deep": 100}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def fixture(folder, label):
    make(folder)
    if label in ("deep", "control"):
        return
    if label == "seven":
        census = folder / "datasets/cgc/cancer_gene_census_parsed.tsv"
        census.write_text("Gene Symbol\tcancer_type\n" + "".join(
            f"CTL{i:03}\tCONTROL\n" for i in range(1, 5)))
    rng = random.Random(803)
    for method, fields in METHODS.items():
        if label == "five" and method != "smregions":
            continue
        path = folder / (method + ".tsv.gz")
        with gzip.open(path, "rt", newline="") as stream:
            head, *data = list(csv.reader(stream, delimiter="\t"))
        if label == "seven":
            data = data[:12]
        order = list(range(1, len(data) + 1))
        rng.shuffle(order)
        if label == "five":
            order[:15] = list(range(15, 0, -1))
            order[15:] = list(range(16, 101))
        for row, pos in zip(data, order):
            row[1] = str(pos / (len(data) + 2))
            row[2] = str(pos / (len(data) + 1))
        with gzip.open(path, "wt", newline="") as stream:
            csv.writer(stream, delimiter="\t", lineterminator="\n").writerows([head, *data])


def paths(folder):
    return {m: str(folder / (m + ".tsv.gz")) for m in WORKFLOW_ORDER}


def reference(folder, label):
    import numpy as np
    import pandas as pd
    fixture(folder, label)
    os.environ["INTOGEN_DATASETS"] = str(folder / "datasets")
    from intogen_combination import parser, grid_optimizer as go, schulze, stouffer_script as st
    from intogen_combination import schulze_strongest_path_cython as extension
    from intogen_combination.config import METHODS as config_methods
    from intogen_combination.evaluation.enrichment import Evaluation_Enrichment
    from intogen_combination import __file__ as installed

    archive = Path(__file__).resolve().parents[3] / "src/main/resources/org/jlinalg/omics/intogen/v2023.zip"
    check(sha(archive) == SOURCE_SHA256 and list(METHODS) == config_methods, "wrong IntOGen release")
    with zipfile.ZipFile(archive) as z:
        base = "combination/intogen_combination/"
        for entry in z.namelist():
            if entry.startswith(base) and entry.endswith((".py", ".cfg")):
                check((Path(installed).parent / entry[len(base):]).read_bytes() == z.read(entry), entry)
    files = paths(folder)
    votes, values = parser.parse(number_top=CASES[label], strict=True, **files)
    table = pd.DataFrame([(m, g, r) for m, ranks in votes.items() for g, r in ranks.items()],
                         columns=["METHOD", "SYMBOL", "RANK"])
    table.to_csv(folder / "ballots.tsv", index=False, sep="\t")
    matrix = pd.DataFrame.from_records([
        [gene, *(row[m][i] for i in (0, 1) for m in METHODS)] for gene, row in values.items()],
        columns=["SYMBOL", *[kind + "_" + m for kind in ("PVALUE", "QVALUE") for m in METHODS]])
    matrix.to_csv(folder / "pvalues.tsv", index=False, sep="\t")
    qc = go.Filter(**files)
    excluded = qc.filters()
    print(label, "discarded", sorted(excluded), flush=True)
    check(len(excluded) == {"seven": 0, "five": 2, "deep": 3, "control": 3}[label], "QC fixture changed")
    qc.data.index.name = "METHOD"
    qc.data.to_csv(folder / "qc.tsv", sep="\t")
    filtered = {m: {} if m in excluded else v for m, v in votes.items()}
    evaluator = Evaluation_Enrichment(1.0)
    tried = 0

    def objective(w):
        nonlocal tried
        tried += 1
        return -go.calculate_objective_function(filtered, evaluator, dict(zip(METHODS, w)))

    initial = go.grid_optimize(objective, low_quality=excluded)
    grid = pd.DataFrame([initial])
    grid.to_csv(folder / "grid.tsv", index=False, sep="\t")
    print(label, "grid", tried, initial, flush=True)
    random.seed(1)
    np.random.seed(1)
    fitted = go.full_optimizer(votes.copy(), None, 1.0, True, **files)
    fitted.to_csv(folder / "weights.tsv", index=False, sep="\t")
    for name, weights in [("grid", grid), ("refined", fitted)]:
        result, _ = schulze.optimal_ranking(weights, votes.copy(), borda=True)
        result.to_csv(folder / (name + "-ranking.tsv"), index=False, sep="\t")
        combined = st.combine_pvals(matrix.copy(), weights.copy(), list(METHODS))
        combined["QVALUE_before_fml"] = combined["QVALUE_stouffer_w"]
        final = st.partial_correction(combined, pd.read_csv(files["oncodrivefml"], sep="\t"))
        final.to_csv(folder / (name + "-stouffer.tsv"), index=False, sep="\t")
    info = dict(grid_points=tried, rejected=sorted(excluded), extension=sha(Path(extension.__file__)))
    (folder / "reference.json").write_text(json.dumps(info, indent=2))



def compare(jar, java, folder, target, label, refined):
    import numpy as np
    import pandas as pd
    import re
    from original_native import compare_frames

    def read(path):
        return pd.read_csv(path, sep="\t", float_precision="round_trip")

    def weights(path, expected):
        actual = read(target / path)
        check(list(actual) == [*METHODS, "Objective_Function"] and len(actual) == 1, "weight schema")
        np.testing.assert_allclose(actual, read(folder / expected), rtol=2e-11, atol=2e-14)
        return actual.iloc[0].to_dict()

    prefix = "refined" if refined else "grid"
    params = [str(java), "-jar", str(jar), "intogen", "fit", "--top", str(CASES[label]),
              "--stouffer", "yes", "--cgc", str(folder / "datasets/cgc/cancer_gene_census_parsed.tsv")]
    for method, path in paths(folder).items():
        params.extend(["--" + method, path])
    if refined:
        params.extend(["--refine-python", sys.executable, "--rng-seed", "1"])
    subprocess.run(params + ["--out", str(target)], check=True)
    info = json.loads((folder / "reference.json").read_text())
    manifest = (target / "manifest.yaml").read_text()
    count = int(re.search(r"grid_candidates: (\d+)", manifest)[1])
    ties = int(re.search(r"grid_optima: (\d+)", manifest)[1])
    check(count == info["grid_points"] and 1 <= ties <= count, "unexpected grid size")
    report = dict(depth=CASES[label], candidates=count, optima=ties, rejected=info["rejected"],
                  grid=weights("grid.tsv", "grid.tsv"),
                  final=weights("weights.tsv", "weights.tsv" if refined else "grid.tsv"))
    qc = read(target / "method-qc.tsv")
    check(sorted(qc.loc[qc.EXCLUDED, "METHOD"]) == info["rejected"], "wrong exclusions")
    cols = ["METHOD", "ABSOLUTE", "RELATIVE"]
    report["qc"] = compare_frames(qc[cols], read(folder / "qc.tsv").rename(
        columns=lambda col: col.removeprefix("AREA_RANKING_")), ["METHOD"])
    for name, keys in [("ballots", ["METHOD", "SYMBOL"]), ("pvalues", ["SYMBOL"]),
                       ("ranking", ["SYMBOL"]), ("stouffer", ["SYMBOL"])]:
        fname = name + ".tsv"
        ref = read(folder / (prefix + "-" + fname if name in ("ranking", "stouffer") else fname))
        actual = read(target / fname)
        if name == "stouffer":
            ref = ref[["SYMBOL", "PVALUE_stouffer_w", "QVALUE_stouffer_w", "QVALUE_CGC_stouffer_w",
                       "QVALUE_before_fml", "SAMPLES", "MUTS", "MUTS_RECURRENCE"]]
        report[name] = compare_frames(actual, ref, keys)
    if refined:
        meta = json.loads((target / "refinement.json").read_text())
        check(meta["schulze_binary_sha256"] == info["extension"] and meta["seed"] == 1, "different runtime")
        report["refinement"] = meta
    if label == "seven" and not refined:
        missing = target.parent / "no-python"
        result = subprocess.run(params + ["--out", str(missing), "--refine-python", str(missing / "absent")],
                                capture_output=True, text=True)
        check(result.returncode == 3 and "SKIP" in result.stderr and not list(missing.rglob("*.tsv")),
              "missing runtime must skip cleanly")
        report["missing_runtime_exit"] = result.returncode
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    single = commands.add_parser("one")
    single.add_argument("case", choices=CASES)
    single.add_argument("folder", type=Path)
    generate = commands.add_parser("reference")
    generate.add_argument("--reference", type=Path, required=True)
    run = commands.add_parser("check")
    for key in ("reference", "jar", "work", "out"):
        run.add_argument("--" + key, type=Path, required=True)
    run.add_argument("--java", default="java")
    args = parser.parse_args()
    if args.mode == "one":
        reference(args.folder.resolve(), args.case)
    elif args.mode == "reference":
        args.reference.mkdir(parents=True, exist_ok=False)
        for label in CASES:
            subprocess.run([sys.executable, "-B", __file__, "one", label, str(args.reference / label)],
                           env=dict(os.environ, PYTHONHASHSEED="1"), check=True)
    else:
        args.work.mkdir(parents=True, exist_ok=False)
        os.environ["PYTHONHASHSEED"] = "1"
        cases = {}
        for label in CASES:
            for refine in (False, True):
                key = label + ("-refined" if refine else "-grid")
                print("Checking", key, flush=True)
                cases[key] = compare(args.jar, args.java, args.reference.resolve() / label,
                                     args.work.resolve() / key, label, refine)
        summary = dict(jar=sha(args.jar), verifier=sha(Path(__file__)), cases=cases)
        with args.out.open("x", encoding="utf-8") as out:
            json.dump(summary, out, indent=2, allow_nan=False)


if __name__ == "__main__":
    main()
