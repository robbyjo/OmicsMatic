#!/usr/bin/env python3
"""Compare a repeated original ChIP DESeq2 post-fit audit, including its original sources, inputs and every worker product."""
import argparse
import hashlib
import json
from pathlib import Path


def pin(path):
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return {"bytes": path.stat().st_size, "sha256": digest}


def outputs(directory):
    folder = directory / "antibody-000001"
    products = [folder / "original.RData", folder / "featureCounts.txt", directory / "inspect.R"]
    products.extend(path for path in (folder / "worker").rglob("*") if path.is_file())
    return {p.relative_to(directory).as_posix(): pin(p) for p in products}


def terminal(directory):
    complete = json.loads((directory / "COMPONENT_AUDIT_COMPLETED.json").read_bytes())
    if complete["status"] != "COMPLETE_ORIGINAL_POSTFIT_COMPONENT_ONLY" or complete["audit"] != pin(directory / "audit.json"):
        raise ValueError("The original component audit failed its terminal integrity check")
    process = json.loads((directory / "antibody-000001/process/process.json").read_bytes())
    if process["exit_code"] != 0 or process["owned_live_after_cleanup"]:
        raise ValueError("The original R worker did not complete and clean up")
    return {"status": complete["status"], "audit": complete["audit"], "r_worker_exit": process["exit_code"],
            "remaining_owned_processes": len(process["owned_live_after_cleanup"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("first", "repeat", "first-jar", "repeat-jar", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    a, b = outputs(args.first), outputs(args.repeat)
    first, repeat = terminal(args.first), terminal(args.repeat)
    repeat_code = int(Path(str(args.repeat) + ".exit").read_text())
    required = {"antibody-000001/worker/" + name for name in ("WORKER_COMPLETED.txt",
                "comparison-000001.results.tsv", "effective-fit-counts.tsv", "normalized-counts.tsv", "model-matrix.tsv")}
    passed = bool(a) and a == b and required.issubset(a) and repeat_code == 0
    report = {"scope": "Original DESeq2 1.26 post-fit inspection of synthetic single-end ChIP data.",
              "first_jar": pin(args.first_jar), "repeat_jar": pin(args.repeat_jar),
              "first": first, "repeat": repeat, "repeat_command_exit": repeat_code,
              "source_and_input_files": 3, "worker_files": len([name for name in a if "/worker/" in name]),
              "complete_artifact_bytes_identical": a == b, "passed": passed,
              "artifacts": [{"path": k, "first": a.get(k), "repeat": b.get(k)} for k in sorted(set(a) | set(b))]}
    with args.out.open("x") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")
    raise SystemExit(0 if passed else 2)


if __name__ == "__main__":
    main()
