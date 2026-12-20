#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the Java adapter offline with synthetic Isabl records and public P011 inputs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("runs", "runinfo", "cell-support", "jar", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new JSON file for --out.")
    record = Path(__file__).resolve().parents[1] / "mondrian" / "STUDY-VALIDATION.json"
    expected = json.loads(record.read_text(encoding="utf-8"))
    sources = {"runs": args.runs.resolve(), "runinfo": args.runinfo.resolve(),
               "cell-support": args.cell_support.resolve()}
    hashes = {key: sha(path) for key, path in sources.items()}
    if expected["status"] != "PASS" or hashes != expected["source_sha256"]:
        parser.error("Restore all three P011 inputs pinned in mondrian/STUDY-VALIDATION.json.")
    published = expected["output_sha256"]
    if set(published) != {"four-library-inputs.tsv", "cell-support.tsv", "summary.json"}:
        parser.error("Unexpected Mondrian study output list.")
    env = {k: v for k, v in os.environ.items() if not k.upper().startswith("ISABL_")}
    exits = {}
    with tempfile.TemporaryDirectory(prefix="isabl-check-") as tmp:
        root = Path(tmp)

        def invoke(label, code, *command):
            dest = root / label
            result = subprocess.run([args.java, "-jar", args.jar, *command, "--out", dest,
                                     "--no-config", "--no-log"], env=env, capture_output=True, timeout=300)
            exits[label] = result.returncode
            if result.returncode != code:
                raise ValueError(f"{label} expected exit {code}, got {result.returncode}. "
                                 + result.stderr.decode(errors="replace")[-600:])
            return dest

        extra = ["--runinfo", sources["runinfo"], "--cell-support", sources["cell-support"]]
        direct = invoke("direct", 0, "mondrian", "study", "--runs", sources["runs"], *extra)
        targets = [{"pk": i, "system_id": f"synthetic-{i}"} for i in range(1, 5)]
        child = {"pk": 123, "status": "CREATED", "targets": targets, "analyses": [{"pk": 111}],
                 "application": {"name": "MONDRIAN-QC", "version": "1.0"}}

        def run(label, code, parent_status, digest):
            analyses = root / (label + ".json")
            parent = {"pk": 111, "status": parent_status, "application": {"name": "SYNTHETIC-INPUT"}}
            analyses.write_text(json.dumps({"count": 2, "next": None, "results": [parent, child]}), encoding="utf-8")
            jobs = root / (label + ".tsv")
            jobs.write_text("analysis_id\tapplication\tversion\ttarget_ids\treference_ids\toperation\tinput\tsha256\n"
                            f"123\tMONDRIAN-QC\t1.0\t1,2,3,4\t-\tstudy\t{sources['runs']}\t{digest}\n", encoding="utf-8")
            dest = invoke(label, code, "isabl", "run", "--analyses", analyses, "--jobs", jobs, *extra)
            job = dest / "jobs" / "123"
            if code and job.exists():
                raise ValueError(f"{label} unexpectedly produced a job directory.")
            return job

        job = run("routed", 0, "FINISHED", hashes["runs"])
        status = json.loads((root / "routed" / "analysis-status.json").read_text(encoding="utf-8"))
        if status["status"] != "completed" or status["exit_code"] != 0:
            raise ValueError("Expected the adapter to report successful completion.")
        checks = {name: {"published": value, "direct": sha(direct / name), "routed": sha(job / name)}
                  for name, value in published.items()}
        if any(len(set(item.values())) != 1 for item in checks.values()):
            raise ValueError("Study output differs from the published P011 checksums.")
        run("failed_dependency", 3, "FAILED", hashes["runs"])
        run("wrong_input_hash", 2, "FINISHED", "0" * 64)
        invoke("missing_credentials", 3, "isabl", "fetch", "--application", "MONDRIAN-QC",
               "--project", "P", "--individual", "I")
    report = {"status": "PASS", "project": expected["project"], "jar_sha256": sha(args.jar),
              "scope": "Synthetic Isabl analyses 111 and 123 with public P011 inputs. No Isabl server or study platform ran.",
              "source_sha256": hashes, "output_sha256": checks, "exit_codes": exits}
    with args.out.open("x", encoding="utf-8") as output:
        json.dump(report, output, indent=2)
        output.write("\n")


if __name__ == "__main__":
    main()
