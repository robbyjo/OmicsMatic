"""Compare the complete nf-core/hic 2.1.0 Conda Arima control with the archived container control.

Run on Linux with an installed engine, original workflow source and declared Conda
environments. --references selects an already restored bundle. --restore-gcs instead
downloads the five generation-pinned control files. The two samples intentionally reuse
one complete yeast library. The separate verify command can check a copied session.
"""
import argparse
from collections import Counter
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys

from validate_original import command, pin, read, require, Unavailable, write


HERE = Path(__file__).resolve().parent
BASELINE = HERE.parents[2] / "docs/literature/nfcore-hic210-current-validation/QUALIFICATION.json"
CASE = "arima-paper-settings"
FAMILY = "nfcore-hic210-tools"


def baseline():
    evidence = read(BASELINE)
    require(evidence["status"] == "PASS_TWO_COMPLETE_ORIGINAL_HIC_CONTROLS_AND_NATIVE_SAVED_REPLAY",
            "A completed original container control is required")
    case = evidence["cases"][CASE]
    require(case["result"]["original_tasks"] == 77 and case["all_trace_rows_exit_zero"],
            "The historical Arima control is incomplete")
    return case


def reference_bundle(args, out):
    locked = read(HERE / "CONTROL-INPUTS.json")
    mirror = read(HERE / "REFERENCE-GCS.json")
    require(set(locked["files"]) == set(mirror["files"]) and len(mirror["files"]) == 5,
            "The complete five-file control bundle is required")
    root = out / "reference-inputs" if args.restore_gcs else args.references.resolve()
    if args.restore_gcs:
        if not shutil.which("gcloud"):
            raise Unavailable("Install the Google Cloud CLI or supply a restored bundle with --references")
        root.mkdir()
    for name, spec in locked["files"].items():
        record = mirror["files"][name]
        expected = {key: spec[key] for key in ("bytes", "sha256")}
        require(all(record[key] == value for key, value in expected.items())
                and record["uri"] == locked["gcs_bundle_prefix"] + name
                and record["full_generation_readback_verified"] and str(record["generation"]).isdigit(),
                "Reference lock and archive record disagree for " + name)
        target = root / name
        if args.restore_gcs:
            target.parent.mkdir(parents=True, exist_ok=True)
            archived = record["uri"] + "#" + str(record["generation"])
            proc = subprocess.run(["gcloud", "storage", "cp", archived, str(target)], check=False)
            if proc.returncode:
                raise Unavailable("Restore " + archived + " with an authorized account or supply --references")
        if not target.is_file():
            raise Unavailable("Restore missing reference " + name + " or pass --restore-gcs")
        require(pin(target) == expected, "Reference bytes disagree with the pinned generation for " + name)
    return root


def diagnostic(out, session, cause):
    """Retain measurable discrepancies and file locations for a failed or differing graph."""
    case = baseline()
    result = dict(cause=cause, session=str(session), expected_processes=case["task_process_counts"],
                  expected_trace_statuses=case["result"]["trace_statuses"],
                  expected_trace_attempts=case["trace_attempt_counts"], status_pointers={}, files={},
                  actual_scientific_audit_available=False, historical_raw_arrays_available=False)
    for name, root in (("adapter", session), ("engine", session / "engine")):
        latest = root / "latest.json"
        if not latest.is_file():
            continue
        state = read(latest)
        result["status_pointers"][name] = state
        attempt_id = str(state.get("attempt", ""))
        if not (len(attempt_id) == 6 and attempt_id.isascii() and attempt_id.isdigit()):
            continue
        attempt = root / "attempts" / attempt_id
        for filename in ("FAILURE.json", "failure.stacktrace", "WARNINGS.md", "COMPLETED.json",
                         "audit.json", "report.json", "process.stderr", "process.json", "trace.tsv"):
            file = attempt / filename
            if file.is_file():
                result["files"][str(file.relative_to(session))] = pin(file)
        failure = attempt / "FAILURE.json"
        if failure.is_file():
            details = read(failure)
            result[name + "_failure"] = {key: details[key] for key in ("phase", "error", "cause", "exit_code",
                                         "required_action") if key in details}
        if name == "adapter":
            if (attempt / "audit.json").is_file():
                actual = read(attempt / "audit.json")["scientific"]
                expected = case["result"]["audit"]["scientific"]
                result["actual_scientific_audit_available"] = True
                # The two recorded tables are small. Retain both complete tables,
                # including missing-weight bins and both samples at both resolutions.
                result["expected_scientific"] = expected
                result["observed_scientific"] = actual
                report = []
                def compare(path, expected_value, observed_value):
                    if isinstance(expected_value, dict) and isinstance(observed_value, dict):
                        for key in sorted(expected_value.keys() | observed_value.keys()):
                            compare(path+[key], expected_value.get(key, "<absent>"), observed_value.get(key, "<absent>"))
                    elif isinstance(expected_value, list) and isinstance(observed_value, list):
                        key = "sample" if path[-1] == "samples" else "bin_size" if path[-1] == "matrices" else None
                        if key and all(isinstance(row, dict) and key in row for row in expected_value+observed_value):
                            compare(path, {str(row[key]):row for row in expected_value}, {str(row[key]):row for row in observed_value})
                        elif expected_value != observed_value:
                            report.append(dict(field=path, expected=expected_value, observed=observed_value))
                    elif expected_value != observed_value:
                        report.append(dict(field=path, expected=expected_value, observed=observed_value))
                compare([], expected, actual)
                result["scientific_differences"] = report
            exported = attempt / "native-export"
            if exported.is_dir():
                result["native_export_files"] = [str(f.relative_to(session)) for f in sorted(exported.rglob("*")) if f.is_file()]
        trace = attempt / "trace.tsv"
        if name == "engine" and trace.is_file():
            with trace.open(encoding="utf8", newline="") as stream:
                tasks = list(csv.DictReader(stream, delimiter="\t"))
            observed = Counter(row.get("process") for row in tasks)
            expected = case["task_process_counts"]
            result.update(observed_trace_statuses=dict(Counter(row.get("status") for row in tasks)),
                          observed_trace_attempts=dict(Counter(row.get("attempt") for row in tasks)),
                          observed_processes=dict(observed),
                          process_count_differences={p:dict(expected=expected.get(p,0), observed=observed[p])
                              for p in (observed.keys() | expected.keys()) if expected.get(p,0) != observed[p]},
                          unsuccessful_tasks=[{k:row.get(k) for k in ("task_id", "process", "name", "status", "exit", "attempt",
                                                "workdir")} for row in tasks if row.get("status") != "COMPLETED" or row.get("exit") != "0"])
    result["recovery"] = ("Read the named failure and task work directory. Check the environment package builds and "
                          "complete reference hashes. Retain observations that disagree with the historical control. "
                          "Use a fresh run path for any changed manifest or inputs.")
    write(out / "DISCREPANCIES.json", result)


def scientific_comparison(session, jar):
    case = baseline()
    require(pin(session / "adapter.jar") == pin(jar), "Supply the original session's producing OmicsMatic JAR")
    req = read(session / "request.json")
    reference_request = case["result"]["request"]
    require(req.get("schema_version") == 2 and req.get("execution_backend") == "conda"
            and req["science"] == reference_request["science"]
            and req["reference_assembly_label"] == reference_request["reference_assembly_label"],
            "The saved run must use the Conda backend and the original complete Arima control settings")
    latest = read(session / "latest.json")
    require(latest["status"] == "COMPLETED", "The original workflow wrapper has no completed result")
    attempt = session / "attempts" / latest["attempt"]
    actual = read(attempt / "audit.json")["scientific"]
    expected = case["result"]["audit"]["scientific"]
    # Preserve numeric, missing-weight, sample and fit-boundary comparisons independently
    # of the serialization order. The Java verifier checks all underlying native arrays.
    for doc in (actual, expected):
        doc["samples"].sort(key=lambda sample: sample["sample"])
        for sample in doc["samples"]:
            sample["matrices"].sort(key=lambda matrix: matrix["bin_size"])
    require(actual == expected, "Scientific audit differs from the historical Arima run. Compare the two audit records")
    engine = session / "engine"
    engine_latest = read(engine / "latest.json")
    require(engine_latest["status"] == "COMPLETED", "The original Nextflow engine session did not complete")
    trace = engine / "attempts" / engine_latest["attempt"] / "trace.tsv"
    with trace.open(encoding="utf8", newline="") as stream:
        tasks = list(csv.DictReader(stream, delimiter="\t"))
    require(len(tasks) == case["result"]["original_tasks"]
            and all(row["status"] == "COMPLETED" and row["exit"] == "0" for row in tasks),
            "The 77 original tasks must complete with exit zero")
    aliases = Counter(row["process"] for row in tasks)
    require(aliases == case["task_process_counts"], "Original process names or multiplicities differ")
    require(Counter(row["attempt"] for row in tasks) == case["trace_attempt_counts"], "Original attempt counts differ")
    return dict(tasks=len(tasks), process_counts=dict(aliases), trace=pin(trace), scientific=actual,
                historical_container_baseline=pin(BASELINE), compared_every_saved_scientific_field=True,
                original_container_raw_files_compared=False, human_study_executed=False)


def run(args, out, cli):
    for path, label in ((args.source / "main.nf", "nf-core/hic 2.1.0 workflow source"),
                        (args.engine_home / "nextflow", "managed Nextflow 22.10.6"),
                        (args.engine_report / "COMPLETED.json", "completed engine health report"),
                        (args.conda_home / "bin/conda", "Conda installation"),
                        (args.environment_set, "installed module-environment manifest")):
        if not path.is_file():
            raise Unavailable("Supply the required " + label + " at " + str(path))
    refs = reference_bundle(args, out)
    req = baseline()["result"]["request"]
    del req["container_home"], req["image_set"]
    duplicate = out / "technical-library-copy"
    duplicate.mkdir()
    pair, second_pair = {}, {}
    for i in (1, 2):
        original = refs / f"data/SRR4292758_00_R{i}.fastq.gz"
        copy = duplicate / original.name
        shutil.copyfile(original, copy)
        require(pin(copy) == pin(original), "Complete technical-library copy differs")
        pair[f"fastq_{i}"] = str(original)
        second_pair[f"fastq_{i}"] = str(copy)
    req.update(schema_version=2, execution_backend="conda", conda_home=str(args.conda_home.resolve()),
               conda_environment_set=str(args.environment_set.resolve()), source_directory=str(args.source.resolve()),
               fasta=str(refs / "reference/W303_SGD_2015_JRIU00000000.fsa"),
               samples=[dict(id="control_dup", libraries=[pair, second_pair]),
                        dict(id="control_single", libraries=[pair])])
    write(out / "request.json", req)
    session = out / "session"
    command(out, "execute-conda-arima", [*cli, "--request", out / "request.json", "--home", args.engine_home.resolve(),
            "--setup-report", args.engine_report.resolve(), "--out", session], timeout=req["limits"]["wall_seconds"]+600)
    # Move only this completed, newly created session. The original path is absent
    # while the ordinary saved-result verifier runs. Always restore its reusable path.
    require(read(session / "latest.json")["status"] == "COMPLETED"
            and session.parent == out and session.resolve() == session, "Completed owned session required")
    moved = out / "relocated-session"
    require(not moved.exists(), "Portable replay requires a new session location")
    session.rename(moved)
    try:
        command(out, "verify-relocated-arima", [*cli, "--verify", moved], timeout=3600)
        result = scientific_comparison(moved, args.jar)
    finally:
        moved.rename(session)
    return dict(**result, verified_at_new_path=True, completed_session=str(session),
                conda_environment_set=pin(args.environment_set), engine_setup_report=pin(args.engine_report / "COMPLETED.json"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    fit = commands.add_parser("run")
    for name in ("engine-home", "engine-report", "source", "conda-home", "environment-set"):
        fit.add_argument("--"+name, type=Path, required=True)
    group = fit.add_mutually_exclusive_group(required=True)
    group.add_argument("--references", type=Path)
    group.add_argument("--restore-gcs", action="store_true")
    replay = commands.add_parser("verify")
    replay.add_argument("--session", type=Path, required=True)
    for cmd in (fit, replay):
        cmd.add_argument("--java", type=Path, required=True)
        cmd.add_argument("--jar", type=Path, required=True)
        cmd.add_argument("--out", type=Path, required=True, help="New private directory for results and diagnostics")
    args = parser.parse_args()
    out = args.out.resolve()
    try:
        out.mkdir(parents=True, exist_ok=False)
    except OSError as error:
        print("FAIL2. Choose a new writable output directory. " + str(error), file=sys.stderr)
        return 2
    try:
        if args.action == "run" and sys.platform != "linux":
            raise Unavailable("Use the authorized x86_64 Linux host for the original workflow")
        if not args.java.is_file() or not os.access(args.java, os.X_OK) or not args.jar.is_file():
            raise Unavailable("Supply an executable Java runtime and the integrated OmicsMatic JAR")
        producer = pin(args.jar)
        cli = [args.java.resolve(), "-Xmx2g", "-jar", args.jar.resolve(), FAMILY]
        if args.action == "run":
            result = run(args, out, cli)
        else:
            session = args.session.resolve()
            command(out, "verify-arima-session", [*cli, "--verify", session], timeout=3600)
            result = scientific_comparison(session, args.jar)
        require(pin(args.jar) == producer, "The integrated JAR changed during qualification")
        write(out / "COMPARISON.json", dict(status="PASS", jar=producer, **result))
        return 0
    except Exception as error:
        skipped = isinstance(error, Unavailable)
        status = "SKIP3" if skipped else "FAIL2"
        action = ("Supply the named prerequisite and run in a new directory." if skipped else
                  "Inspect the commands under metadata/commands and the captured session diagnostics before retrying.")
        if not skipped:
            session = out / "session" if args.action == "run" else args.session.resolve()
            try:
                diagnostic(out, session, str(error))
                action += " See DISCREPANCIES.json for the historical benchmark and available observed results."
            except Exception as detail:
                action += " Additional discrepancy collection failed: " + str(detail)
        message = f"{status}. {error}\n{action}\n"
        (out / "WARNINGS.md").write_text(message, encoding="utf8")
        print(message, file=sys.stderr)
        return 3 if skipped else 2


if __name__ == "__main__":
    sys.exit(main())
