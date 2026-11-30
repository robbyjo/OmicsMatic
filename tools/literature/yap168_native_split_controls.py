#!/usr/bin/env python3
"""Compare the actual project JAR with every complete original YAP split case."""
import argparse
import copy
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import traceback


def write(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def pin(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            digest.update(block)
    return {"bytes": path.stat().st_size, "sha256": digest.hexdigest()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--controls", type=Path, required=True)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--java", default="java")
    args = p.parse_args()
    root = None
    try:
        candidate = args.out.absolute()
        candidate.mkdir()
        root = candidate
        controls = args.controls.resolve(strict=True)
        completion = json.loads((controls / "COMPLETED.json").read_text())
        if completion["status"] != "ORIGINAL_COMPLETE_YAP168_SPLIT_CONTROLS":
            raise ValueError("Require complete original source controls")
        if completion["input_subset_or_original_source_patch"] or completion["whole_public_reads_per_mate"] != 10000:
            raise ValueError("Whole original public data/source condition differs")
        cases = json.loads((controls / "CASES.json").read_text())
        if len(cases) != completion["cases"]:
            raise ValueError("Incomplete original case population")
        jar = args.jar.resolve(strict=True)
        jar_pin = pin(jar)
        source_pins = {str(path): pin(path) for path in (controls / "inputs").iterdir()}
        base = [args.java, "-Xmx1024m", "-cp", str(jar), "org.jlinalg.cli.Yap168ReadSplitCli"]

        def request(selected):
            return {"schema_version": 1, "profile": completion["profile"],
                    "inputs": [dict(id=c["id"], path=str(controls / c["input"]),
                                    gzip_output=c["gzip_output"], **c["parameters"]) for c in selected],
                    "limits": {"cohort_wall_ms": 1200000, "input_files": 10000,
                               "reads_per_input": 100000, "records_per_output": 300000,
                               "file_bytes": 100000000, "decoded_input_bytes": 100000000,
                               "decoded_output_bytes": 100000000, "total_input_bytes": 1000000000,
                               "total_decoded_output_bytes": 2000000000, "record_characters": 1000000}}

        def run(name, value, expected):
            req = root / (name + "-request.json")
            write(req, value)
            output = root / name
            with (root / (name + ".stdout")).open("xb") as stdout, (root / (name + ".stderr")).open("xb") as stderr:
                code = subprocess.run(base + ["--request", str(req), "--out", str(output)],
                                      stdout=stdout, stderr=stderr, timeout=1500, check=False).returncode
            if code != expected:
                raise ValueError("Packaged " + name + " returned " + str(code) + "; inspect its complete stdout/stderr")
            if expected and ((output / "COMPLETED.json").exists() or not (output / "FAILURE.json").is_file()):
                raise ValueError("Failed native cohort admitted a completed prefix")
            return output

        positive = [c for c in cases if c["status"] == "ORIGINAL_COMPLETE"]
        negative = [c for c in cases if c["status"] == "ORIGINAL_FAILURE"]
        if len(positive) < 1000 or sum(c["whole_original_input_reads"] is not None for c in positive) != 6:
            raise ValueError("Insufficient complete source case population or missing whole public cohorts")
        output = run("all-source-successes", request(positive), 0)
        result = json.loads((output / "RESULTS.json").read_text())
        if [r["id"] for r in result] != [c["id"] for c in positive]:
            raise ValueError("A source case was dropped, reordered or renamed")
        witnesses = []
        for expected, actual in zip(positive, result):
            original_path, actual_path = controls / expected["output"], output / actual["output"]
            if pin(original_path) != expected["output_pin"]:
                raise ValueError("Original expected output changed")
            opener = gzip.open if expected["gzip_output"] else open
            with opener(original_path, "rb") as reference, opener(actual_path, "rb") as produced:
                digest = hashlib.sha256()
                count = 0
                while True:
                    source_bytes, actual_bytes = reference.read(65536), produced.read(65536)
                    if source_bytes != actual_bytes:
                        raise ValueError("Whole original split output differs: " + expected["id"])
                    if not source_bytes:
                        break
                    digest.update(source_bytes)
                    count += len(source_bytes)
            if count != expected["decoded_output_bytes"]:
                raise ValueError("Incomplete source output comparison")
            if expected["whole_original_input_reads"] is not None and actual["summary"]["input_reads"] != 10000:
                raise ValueError("Native comparison used a shorter public input")
            witnesses.append({"case": expected["id"], "decoded_bytes": count, "sha256": digest.hexdigest()})
        for i, case in enumerate(negative):
            run("source-failure-%04d" % i, request([case]), 2)
        # The final input is deliberately invalid: never admit the preceding
        # complete output as a complete cohort, and retain both partial objects.
        bad = root / "deliberately-incomplete-final.fq"
        bad.write_bytes(b"@deliberately-incomplete\nACGT\n+\n")
        late = request(positive[:1])
        late["inputs"].append(dict(late["inputs"][0], id="incomplete-last-input", path=str(bad)))
        run("late-invalid-input", late, 2)
        capacity = request([next(c for c in positive if c["whole_original_input_reads"] is not None)])
        capacity["limits"]["records_per_output"] = 1
        run("late-output-capacity", capacity, 2)
        if pin(jar) != jar_pin or any(pin(Path(path)) != value for path, value in source_pins.items()):
            raise ValueError("Actual producer or original complete inputs changed")
        write(root / "COMPARISONS.json", witnesses)
        write(root / "COMPLETED.json", {"status": "PACKAGED_NATIVE_YAP168_SPLIT_ALL_SOURCE_CASES_PASS",
              "profile": completion["profile"], "actual_producing_jar": jar_pin,
              "whole_source_success_cases_compared": len(positive), "source_failures_refused": len(negative),
              "all_decoded_source_fastq_bytes_compared": True, "whole_original_public_fastq_cases": 6,
              "whole_public_reads_per_mate": 10000, "late_invalid_and_capacity_cohorts_refused": 2,
              "input_subset_or_source_patch": False, "upstream_process_invoked_by_native_engine": False,
              "full_YAP_pipeline_qualified": False, "whole_goal_complete": False})
        print("PASS: every complete source case and whole public output byte agreed; all failure cohorts refused")
        return 0
    except Exception as failure:
        if root is not None:
            write(root / "FAILURE.json", {"status": "FAIL2", "cause": str(failure)})
            (root / "failure.stacktrace").write_text(traceback.format_exc())
        print("FAIL2 - NO COMPLETE SOURCE COMPARISON: " + str(failure), file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
