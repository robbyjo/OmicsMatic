"""Validate the privately supplied 2016 ARACNe-AP release on analytic rank controls."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path

from partition_controls import partition_inputs


RELEASE_SHA256 = "7fefa7ff7b908decfba46a0c1517f709cb1a7494b287afab85d7da758f2da5d1"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def profile(n, scratch, executable, jar):
    folder = scratch / f"n{n}"
    checksum, levels, groups, draws, _ = partition_inputs(folder, n)
    output = folder / "output"
    output.mkdir()
    base = [str(executable), "-XX:ActiveProcessorCount=1", "-Xmx768m", "-jar", str(jar),
            "-e", str(folder / "expression.tsv"), "-o", str(output),
            "--tfs", str(folder / "regulators.txt"), "--pvalue", "1E-8", "--seed", "21"]
    for label, options in (("threshold", ["--calculateThreshold"]),
                           ("inference", ["--threads","1","--nobootstrap","--nodpi"])):
        with (folder / (label + ".log")).open("wb") as log:
            subprocess.run(base + options, stdout=log, stderr=subprocess.STDOUT, check=True,
                           timeout=1800)
    threshold_file = output / f"miThreshold_p1E-8_samples{n}.txt"
    threshold = float(threshold_file.read_text().strip())
    if not 0 < threshold < math.log(2):
        raise ValueError(f"Unexpected calibration threshold {threshold}")
    table = output / "nobootstrap_network.txt"
    with table.open(encoding="utf8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != ["Regulator", "Target", "MI"]:
            raise ValueError(f"Unexpected original header {reader.fieldnames}")
        observed = {}
        for row in reader:
            gene = row["Target"]
            if row["Regulator"] != "Reference" or gene in observed:
                raise ValueError("Duplicate target or unexpected regulator")
            score = float(row["MI"])
            if not math.isfinite(score) or score < threshold:
                raise ValueError("Invalid retained MI score")
            observed[gene] = score
    positives = {}
    for level in levels[1:]:
        key = f"Block{level}"
        positives[key] = observed[key]
        if abs(positives[key] - math.log(level)) > 1e-10:
            raise ValueError(f"{key}: observed {positives[key]}, expected {math.log(level)}")
    if "Block1" in observed:
        raise ValueError("Retained the exactly independent partition")
    null_keys = {f"{label}{k}" for label in groups for k in range(draws)}
    if set(observed) - set(positives) - null_keys:
        raise ValueError("Original engine returned an unexpected pair")
    return {"samples":n, "input_sha256":checksum, "calibration_seed":21, "requested_p_value":1e-8,
            "fitted_threshold_nats":threshold, "threshold_file_sha256":sha(threshold_file),
            "positive_partition_scores_nats":positives, "null_permutations":len(null_keys),
            "null_permutations_retained":len(null_keys.intersection(observed)),
            "original_table_sha256":sha(table)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original-jar", type=Path, required=True)
    parser.add_argument("--java8", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    args = parser.parse_args()
    executable = args.java8.resolve(strict=True)
    jar = args.original_jar.resolve(strict=True)
    if sha(jar) != RELEASE_SHA256:
        raise ValueError("This comparison requires the original 2016-04-01 SourceForge JAR")
    version = subprocess.run([str(executable), "-version"], capture_output=True, text=True, check=True)
    if '"1.8.' not in version.stderr:
        raise ValueError("The 2016 release requires a compatible Java 8 launcher")
    root = args.scratch.resolve()
    root.mkdir()
    print(json.dumps({"status":"PASS", "original_release_sha256":RELEASE_SHA256,
                      "java":version.stderr.splitlines()[0], "generator_sha256":sha(Path(__file__)),
                      "input_generator_sha256":sha(Path(__file__).with_name("partition_controls.py")),
                      "profiles":[profile(n, root, executable, jar) for n in (128,256,512)]}, indent=2))


if __name__ == "__main__":
    main()
