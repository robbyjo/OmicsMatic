# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the packaged decoder and native posterior caller against the pinned PoSTcode source."""

import argparse
from collections import Counter
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


REV = "0f2a4f7f1e463c06984e7eeee4df901f0dc636c9"
SHA = "58afae7b8954cd62aa7ac126e31b95b438ca3fcc5e65eb4e1a979362dc9dce48"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def tsv(path, header, rows):
    with path.open("w", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def compare(args, directory, runtime, source):
    import numpy as np
    spec = importlib.util.spec_from_file_location("original", source)
    original = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)

    def command(mode, output, *options, expected=0):
        dest = directory / output
        result = subprocess.run([args.java, "-jar", args.jar, "postcode", mode, *options,
                                 "--out", dest, "--no-config", "--no-log"],
                                cwd=directory, text=True, capture_output=True, timeout=600)
        require(result.returncode == expected, result.stdout + result.stderr)
        state = json.loads((dest / "analysis-status.json").read_text())
        require(state["exit_code"] == expected, f"{output} exit code disagrees with analysis status")
        if expected:
            marker = {2: "FAIL2", 3: "SKIP3"}[expected]
            require(marker in result.stderr and marker in (dest / "WARNINGS.md").read_text(),
                    f"{output} missing warning")
            require(not any((dest / name).exists() for name in ("calls.tsv", "posterior.tsv", "fit.tsv")),
                    f"{output} published partial output")
        return dest

    # Abstract color patterns, background and an unlisted color combination.
    labels = ["amber", "blue", "cyan", "dawn"]
    codes = np.array([[1, 1, 1], [2, 1, 3], [3, 2, 1], [1, 3, 2]])
    colors = original.barcodes_01_from_channels(codes, 3, 3)
    other = original.barcodes_01_from_channels(np.array([[2, 2, 2]]), 3, 3)
    signal = np.concatenate([np.repeat(colors, 70, axis=0), np.zeros((90, 3, 3)), np.repeat(other, 14, axis=0)])
    spots = np.random.default_rng(43221).lognormal(2 + .96 * signal, .36)
    fields = [f"r{r}c{c}" for r in range(1, 4) for c in range(1, 4)]
    keys = [[f"s{i}", str(i + .5), str(-i)] for i in range(len(spots))]
    measurements = directory / "measurements.tsv"
    targets = directory / "targets.tsv"
    tsv(measurements, ["spot", "x", "y"] + fields,
        [key + list(row) for key, row in zip(keys, spots.transpose(0, 2, 1).reshape(len(spots), -1))])
    tsv(targets, ["name", "r1", "r2", "r3"],
        [[label, *row] for label, row in zip(labels, codes)])
    result = original.decoding_function(spots, colors, print_training_progress=False)
    decoder = ["--python", runtime, "--decoder", source, "--spots", measurements, "--codebook", targets]
    dest = command("decode", "decoded", *decoder)
    table = read(dest / "posterior.tsv")
    require(table[0] == ["spot", "x", "y", *labels, "background", "infeasible"], "posterior order")
    require([row[:3] for row in table[1:]] == keys, "posterior coordinates")
    actual = np.array([row[3:] for row in table[1:]], dtype=np.float32)
    np.testing.assert_array_equal(actual, result["class_probs"])
    curve = read(dest / "fit.tsv")[1:]
    require([int(row[0]) for row in curve] == list(range(1, 61)), "iteration order")
    np.testing.assert_array_equal([float(row[1]) for row in curve], result["params"]["losses"])
    constants = read(dest / "normalization.tsv")[1:]
    require([row[0] for row in constants] == fields, "normalization order")
    direct = np.stack([result["norm_const"][k].detach().numpy().ravel()
                       for k in ("log_add", "data_log_mean", "data_log_std")], axis=1)
    np.testing.assert_array_equal(np.array([row[1:] for row in constants], dtype=np.float32), direct)
    # The upstream display helper takes special class names in a different order.
    names = np.array([*labels, "infeasible", "background", "nan"])
    reference = original.decoding_output_to_dataframe(result, names, np.arange(len(names)))

    def check_calls(root, threshold):
        calls = read(root / "calls.tsv")[1:]
        require([row[:3] for row in calls] == keys, "call coordinates")
        require([row[3] for row in calls] == list(reference.Name), "class assignment")
        np.testing.assert_array_equal(np.array([row[4] for row in calls], dtype=np.float32),
                                      reference.Probability.to_numpy())
        statuses = Counter()
        for row, name, score in zip(calls, reference.Name, reference.Probability):
            passed = name in labels and score > threshold
            status = name if name not in labels else ("accepted" if passed else "below_or_equal")
            require(row[5:] == [status, str(passed).lower()], f"call {row[0]}")
            statuses[status] += 1
        return statuses

    counts = check_calls(dest, .6)
    require(counts["accepted"] and counts["below_or_equal"] and counts["infeasible"] and counts["background"],
            "inadequate fixture coverage")
    recalled = command("call", "recalled", "--posterior", dest / "posterior.tsv", "--threshold", "0.9")
    stricter = check_calls(recalled, .9)
    require(stricter["accepted"] < counts["accepted"], "threshold has no effect")
    command("decode", "missing", "--python", directory / "missing", *decoder[2:], expected=3)
    tsv(targets, ["name", "r1", "r2", "r3"], [["a", 1, 2, 3], ["b", 1, 2, 3]])
    command("decode", "duplicate", *decoder, expected=2)
    require("one-based channel pattern" in (directory / "duplicate" / "WARNINGS.md").read_text(),
            "duplicate pattern reason")
    return {
        "command": "postcode", "source_commit": REV, "decoder_sha256": SHA,
        "jar_sha256": digest(args.jar), "runtime": dict(read(dest / "runtime.tsv")[1:]),
        "posterior_values_equal": actual.size, "normalization_values_equal": direct.size,
        "loss_values_equal": len(curve), "posterior_max_abs_error": 0,
        "threshold_0.6": counts, "threshold_0.9": stricter,
        "missing_python": 3, "duplicate_pattern": 2, "status": "PASS",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "java", "jar", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--python", type=Path, help="Python in a dedicated PoSTcode environment")
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    args.java = args.java.absolute()
    args.jar = args.jar.absolute()
    runtime = (args.python or args.source / ("runtime/Scripts/python.exe" if os.name == "nt"
                                            else "runtime/bin/python")).absolute()
    source = (args.source / "decoding_functions.py").absolute()
    require(digest(source) == SHA, "Restore the pinned decoding_functions.py")
    require(not args.out.exists(), "Choose a new report path")
    if not args.worker:
        return subprocess.run([runtime, "-I", "-B", "-X", "utf8", Path(__file__).absolute(),
                               *sys.argv[1:], "--worker"], check=False).returncode

    os.environ.update(CUDA_VISIBLE_DEVICES="-1", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                      MKL_NUM_THREADS="1", MKL_THREADING_LAYER="SEQUENTIAL")
    with TemporaryDirectory(dir=args.source.absolute()) as temp:
        report = compare(args, Path(temp), runtime, source)
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print(json.dumps(report, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
