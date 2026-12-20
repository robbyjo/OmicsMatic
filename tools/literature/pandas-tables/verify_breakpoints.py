#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify both P011 tables against the released pandas functions.

PyRanges is not required. For the TA-repeat annotation only, a chromosome-wise
coverage sweep replaces the authors' PyRanges intersection, preserving overlap
multiplicity. No plotting code, aligner or structural-variant caller runs.
"""
import argparse
import ast
import csv
import hashlib
import io
import itertools
import json
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
DOCS = HERE.parents[3] / "docs/literature/destruct"
URL = "https://zenodo.org/api/records/21725678/files/mmej-ecdna.tar.gz/content"
ARCHIVE_SHA = "dcf08127ed4a124988d8fd6a78da53bd8ecacdc5f524926f2e8a03030bf2ebcd"
SCRIPT_SHA = "abb9ab0af233a5090410f224a9416932f6c569ab3f85ba656e73f5a3ce3d5566"
SCRIPT = "scripts/make_figures.py"
PREFIX = "mmej-ecdna-paper-repo/"
DATA = {"breakpoints": "COLO320DM__destruct_breakpoints.tsv",
        "read-cells": "COLO320DM-destruct-reads-cells.csv.gz",
        "bins": "10kb_bin_info.csv", "ta-repeats": "TA_repeats_hg19.bed"}
FUNCTIONS = {"load_ta_repeats", "_annotate_amplicon_membership", "_compute_span",
             "load_destruct_reads", "assign_condition_labels"}
CONSTANTS = {"ORDER", "SHORT_ORDER", "CHROMOSOMES"}
SUPPORT = "library prediction_id n_reads n_cells type span in_amplicon ta_repeats num_reads brief_condition".split()
PREDICTIONS = ["prediction_id", "samples", "n_samples", "label"]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def source(directory):
    inputs = json.loads((DOCS / "STUDY-INPUTS.json").read_bytes())
    archive, = (r for r in inputs if r["name"] == "mmej-ecdna.tar.gz")
    pins = json.loads((DOCS / "STUDY-AUTHOR-REPLAY.json").read_bytes())["input_sha256"]
    require(archive["source"] == URL and archive["bytes"] == 13856886 and
            archive["sha256"] == ARCHIVE_SHA and pins[SCRIPT] == SCRIPT_SHA, "Unexpected P011 source pins")
    with urllib.request.urlopen(URL, timeout=180) as response:
        raw = response.read(archive["bytes"] + 1)
    require(len(raw) == archive["bytes"] and hashlib.sha256(raw).hexdigest() == ARCHIVE_SHA,
            "Zenodo archive changed. Check the P011 release.")
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as bundle:
        members = [SCRIPT] + ["data/" + name for name in DATA.values()]
        for name in members:
            member = bundle.getmember(PREFIX + name)
            require(member.isfile(), f"Expected regular member {name}")
            with bundle.extractfile(member) as stream:
                payload = stream.read()
            require(hashlib.sha256(payload).hexdigest() == pins[name], f"Unexpected bytes for {name}")
            if name == SCRIPT:
                script = payload
            else:
                with (directory / Path(name).name).open("xb") as handle:
                    handle.write(payload)
    return script, {name: pins[name] for name in members}


def original_functions(script, directory):
    """Compile only named definitions from the verified member, with no top-level imports or main."""
    require(hashlib.sha256(script).hexdigest() == SCRIPT_SHA, "Unexpected make_figures.py")
    selected, spans = [], {}
    for node in ast.parse(script, filename=SCRIPT).body:
        if isinstance(node, ast.FunctionDef) and node.name in FUNCTIONS:
            name = node.name
        elif (isinstance(node, ast.Assign) and len(node.targets) == 1
              and isinstance(node.targets[0], ast.Name) and node.targets[0].id in CONSTANTS):
            name = node.targets[0].id
        else:
            continue
        require(name not in spans, f"Repeated source definition {name}")
        selected.append(node)
        spans[name] = [node.lineno, node.end_lineno]
    require(set(spans) == FUNCTIONS | CONSTANTS, "Required P011 definitions missing")
    scope = {"np": np, "pd": pd, "DATADIR": str(directory)}
    module = ast.Module(body=selected, type_ignores=[])
    exec(compile(module, SCRIPT, "exec"), scope)
    return scope, spans


def repeat_lengths(calls, bed):
    """Integrate the depth of all repeat intervals across each intrachromosomal span."""
    answer = np.zeros(len(calls), dtype=np.int64)
    same = calls["chromosome_1"] == calls["chromosome_2"]
    for chrom, intervals in bed.groupby("chr"):
        chosen = np.flatnonzero(same & (calls["chromosome_1"] == chrom))
        if not chosen.size:
            continue
        events = intervals[["start", "end"]].to_numpy(dtype=np.int64)
        positions = calls.iloc[chosen][["position_1", "position_2"]].to_numpy(dtype=np.int64)
        # Insert both query endpoints into the sweep, so interval boundaries need no interpolation.
        axis = np.unique(np.concatenate([events.ravel(), positions.ravel()]))
        delta = np.zeros(len(axis), dtype=np.int64)
        np.add.at(delta, np.searchsorted(axis, events[:, 0]), 1)
        np.add.at(delta, np.searchsorted(axis, events[:, 1]), -1)
        depth = np.cumsum(delta)
        require(depth.min() >= 0 and depth[-1] == 0, f"Inconsistent BED events on {chrom}")
        integral = np.concatenate(([0], np.cumsum(depth[:-1] * np.diff(axis))))
        endpoints = integral[np.searchsorted(axis, positions)]
        answer[chosen] = np.abs(endpoints[:, 1] - endpoints[:, 0])
    return answer


def reference(scope, folder):
    raw = pd.read_table(folder / DATA["breakpoints"])
    canonical = scope["CHROMOSOMES"]
    calls = raw.loc[raw.chromosome_1.isin(canonical) & raw.chromosome_2.isin(canonical)].copy()
    calls = calls.set_index("prediction_id", verify_integrity=True)
    calls["ta_repeats"] = repeat_lengths(calls, scope["load_ta_repeats"]())
    bins = pd.read_csv(folder / DATA["bins"], dtype={"chr": str})
    calls = scope["_annotate_amplicon_membership"](calls, bins)
    calls = scope["_compute_span"](calls)
    grouped = scope["load_destruct_reads"](calls)
    predictions, support = scope["assign_condition_labels"](calls, grouped)
    distribution = {int(k): int(v) for k, v in predictions.n_samples.value_counts().items()}
    expected = json.loads((DOCS / "STUDY-RESULTS.json").read_bytes())["joint"]
    require(len(raw) == expected["source_predictions"] and len(calls) == expected["canonical_predictions"],
            "P011 breakpoint population changed")
    require(distribution == {int(k): v for k, v in expected["canonical_predictions_by_condition_count"].items()},
            "P011 condition distribution differs from the prior independent count")
    require(int(support.n_reads.sum()) == expected["support"]["canonical_support_rows"] and
            len(support) == sum(k * n for k, n in distribution.items()), "Unexpected support population")
    counts = {"source_predictions": len(raw), "canonical_predictions": len(calls),
              "support_rows": len(support), "deduplicated_reads": int(support.n_reads.sum()),
              "predictions_by_condition_count": distribution,
              "predictions_in_amplicon": int(predictions.in_amplicon.sum()),
              "predictions_with_ta_overlap": int((predictions.ta_repeats > 0).sum()),
              "by_library": {str(lib): {"rows": len(g), "reads": int(g.n_reads.sum()),
                                       "sum_of_per_prediction_cell_counts": int(g.n_cells.sum())}
                             for lib, g in support.groupby("library")}}
    predictions = predictions.reset_index()[PREDICTIONS]
    predictions["samples"] = predictions["samples"].map(",".join)
    return support[SUPPORT], predictions, counts


def compare(path, expected):
    """Require the same row order, schema and all values, including shared predictions."""
    columns = list(expected.columns)
    differences, examples = Counter(), []
    mismatched, observed = 0, 0
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        require(next(reader, None) == columns, f"Unexpected columns in {path.name}")
        pairs = itertools.zip_longest(expected.itertuples(index=False, name=None), reader)
        for line, (values, row) in enumerate(pairs, 2):
            observed += row is not None
            if values is None or row is None or len(row) != len(columns):
                mismatched += 1
                differences["extra_or_missing_row_or_field"] += 1
                if len(examples) < 10:
                    examples.append({"line": line, "issue": "extra or missing row or field"})
                continue
            changed = False
            for field, value, actual in zip(columns, values, row):
                if field == "span":
                    reference_value = "NA" if pd.isna(value) else str(int(value))
                else:
                    reference_value = str(value)
                if reference_value != actual:
                    changed = True
                    differences[field] += 1
                    if len(examples) < 10:
                        examples.append({"line": line, "field": field, "expected": reference_value, "actual": actual})
            mismatched += changed
    return {"expected_rows": len(expected), "observed_rows": observed, "columns": len(columns),
            "mismatched_rows": mismatched, "differences_by_column": dict(differences),
            "examples": examples, "sha256": digest(path)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists() or args.out.is_symlink():
        parser.error("--out must be a new directory")
    executable = shutil.which(args.java)
    if executable is None:
        parser.error("--java must identify a Java executable")
    require(sys.version_info[:2] == (3, 9) and pd.__version__ == "2.1.4" and np.__version__ == "1.26.4",
            "Use the P011 Python 3.9 environment with pandas 2.1.4 and NumPy 1.26.4.")
    jar = args.jar.resolve(strict=True)
    jar_sha, verifier_sha = digest(jar), digest(HERE)
    with tempfile.TemporaryDirectory(prefix="p011-pandas-") as temporary:
        folder = Path(temporary).resolve()
        script, pins = source(folder)
        scope, spans = original_functions(script, folder)
        out = folder / "java-results"
        command = [str(Path(executable).resolve()), "-Xmx2g", "-jar", str(jar), "pandas-tables", "breakpoints"]
        for name, filename in DATA.items():
            command.extend(["--" + name, str(folder / filename)])
        command.extend(["--out", str(out), "--no-config", "--no-log"])
        subprocess.run(command, cwd=folder, stdin=subprocess.DEVNULL, check=True, timeout=600)
        for filename in DATA.values():
            require(digest(folder / filename) == pins["data/" + filename], f"Input changed: {filename}")
        support, predictions, counts = reference(scope, folder)
        comparisons = {"support.tsv": compare(out / "support.tsv", support),
                       "predictions.tsv": compare(out / "predictions.tsv", predictions)}
    require(digest(jar) == jar_sha and digest(HERE) == verifier_sha, "JAR or verifier changed during comparison")
    passed = all(c["mismatched_rows"] == 0 for c in comparisons.values())
    report = {"status": "PASS" if passed else "FAIL", "paper": "P011", "jar_sha256": jar_sha,
              "verifier_sha256": verifier_sha, "archive_url": URL, "archive_sha256": ARCHIVE_SHA,
              "input_sha256": pins, "source_lines": spans, "counts": counts, "comparisons": comparisons,
              "python": platform.python_version(), "pandas": pd.__version__, "numpy": np.__version__,
              "scope": "Published pandas read grouping, condition labels and amplicon annotations. "
                       "Independent chromosome coverage sweep for TA overlap. PyRanges was not run."}
    args.out.mkdir()
    with (args.out / "summary.json").open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    require(passed, "P011 discrepancy. Inspect summary.json for the affected columns and rows.")
    print(f"PASS: {len(support)} support rows and {len(predictions)} prediction rows.")


if __name__ == "__main__":
    main()
