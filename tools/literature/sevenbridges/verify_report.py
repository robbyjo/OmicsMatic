# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare offline RHEO audit rows with the published tutorial and generated controls."""
import argparse
import csv
from datetime import datetime, timedelta
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3] / "docs/literature/catalog-20261220"))
from verify_sb_rheo import EXAMPLE_SHA256, READ, example, require, sha

COLUMNS = "ordinal status queue_ms runtime_ms declared present nulls absent unexpected review".split()
ACTIVE = ("CREATED", "QUEUED_FOR_EXECUTION", "SENT_TO_EXECUTION", "RUNNING", "QUEUED_FOR_TERMINATION")
NA = "NA"


def mixed(run):
    # Each input is matched by UUID. Reverse the exports and omit one in the middle.
    expected, exports, rows = [], [], []

    def add(status, review, counts=(NA,) * 5, schema=None, outputs=None):
        index = len(expected) + 1
        request = dict(READ, run=f"00000021-0022-4023-8024-{index:012d}",
                       package=f"00000011-0012-4013-8014-{index:012d}")
        expected.append(request)
        rows.append([index, status, NA, NA, *counts, review])
        if status != "MISSING":
            package = dict(run["package"], id=request["package"], schema=schema)
            exports.append(dict(id=request["run"], name="test-private-run", automation=run["automation"],
                                package=package, outputs=outputs, status=status))

    for status in ACTIVE:
        add(status, "WAIT")
    add("FAILED", "STOP")
    add("MISSING", "MISSING")
    add("ABORTED", "STOP")
    add("FINISHED", "CHECK_SCHEMA", outputs={"test-private-key": "test-private-result"})
    schema = {"outputs": {f"test-private-{i}": {} for i in range(4)}}
    add("FINISHED", "CHECK_OUTPUTS", (4, 2, 1, 1, 1), schema,
        {"test-private-0": False, "test-private-1": 0, "test-private-2": None, "test-private-extra": 1})
    add("FINISHED", "VERIFY", (4, 4, 0, 0, 0), schema,
        {k: "test-private-output" for k in schema["outputs"]})
    return expected, exports[::-1], rows


def batch():
    """Reorder a cohort, deliberately dropping every 16th detail and failing every other 8th."""
    requests, exports, rows = [], [], []
    for i in range(1, 2049):
        key = f"00000021-0022-4023-8024-{i:012d}"
        package = f"00000011-0012-4013-8014-{i % 3:012d}"
        requests.append(dict(READ, run=key, package=package))
        if i % 16 == 0:
            rows.append([i, "MISSING", *([NA] * 7), "MISSING"])
            continue
        failed = i % 8 == 0
        status = "FAILED" if failed else "FINISHED"
        fields = {f"test-private-{j}": {} for j in range(1 + i % 3)}
        code = dict(id=package, automation=READ["automation"], version=READ["version"],
                    schema={"outputs": fields})
        exports.append(dict(id=key, status=status, automation={"id": READ["automation"]}, package=code,
                            outputs=None if failed else {k: 0 for k in fields}))
        n = len(fields)
        rows.append([i, status, NA, NA, n, 0 if failed else n, 0, n if failed else 0, 0,
                     "STOP" if failed else "VERIFY"])
    return requests, exports[1::2] + exports[::2], rows


def compare(root, java, jar, label, request, export, code, rows):
    folder = root / label
    folder.mkdir()
    src, snapshot, dest = (folder / n for n in ("test-private-request", "test-private-export", "report"))
    src.write_bytes(json.dumps(request).encode())
    if export is not None:
        snapshot.write_bytes(json.dumps(export).encode())
    inputs = [src] if export is None else [src, snapshot]
    before = [sha(p) for p in inputs]
    env = {k: v for k, v in os.environ.items() if k.upper() in {"SYSTEMROOT", "WINDIR", "SYSTEMDRIVE"}}
    env.update(HOME=str(folder), USERPROFILE=str(folder), TMP=str(folder), TEMP=str(folder), TMPDIR=str(folder))
    result = subprocess.run([java, "-jar", jar, "sb-task", "rheo-report", "--input", src, "--runs", snapshot,
                             "--out", dest, "--no-log", "--no-config"], cwd=folder, env=env,
                            capture_output=True, timeout=90)
    require(result.returncode == code and before == [sha(p) for p in inputs], label + " exit or input changed")
    outcome = {0: "completed", 2: "failed", 3: "skipped"}[code]
    require(json.loads((dest / "analysis-status.json").read_bytes()) == dict(status=outcome, exit_code=code),
            label + " analysis status")
    streams = [result.stdout, result.stderr, *(p.read_bytes() for p in dest.rglob("*") if p.is_file())]
    bindings = request if isinstance(request, list) else [request]
    private = ("test-private-", "project_name", "external-demos", "fastqc", *READ.values(),
               *(value for row in bindings for value in row.values()))
    require(all(key.encode() not in stream for stream in streams for key in private), label + " redaction")
    table = dest / "run-report.tsv"
    warning = (dest / "WARNINGS.md").read_bytes()
    if code:
        marker = b"SKIP3" if code == 3 else b"FAIL2"
        require(not table.exists() and marker in result.stderr and marker in warning, label + " stop or skip")
    else:
        with table.open(encoding="utf8", newline="") as f:
            observed = list(csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
        require(observed == [COLUMNS, *[list(map(str, row)) for row in rows]], label + " audit rows")
        for row in rows:
            if row[1] in ("MISSING", "ABORTED", "FAILED"):
                require(row[1].encode() in warning, label + " missing review warning")
    return outcome


def verify(root, java, jar, tutorial):
    run = example(tutorial)
    require(run["package"]["schema"]["outputs"] == {} and run["outputs"] is None, "Tutorial outputs")
    created, start, end = (datetime.fromisoformat(run[key]) for key in ("created_on", "start_time", "end_time"))
    unit = timedelta(milliseconds=1)
    official = [1, "FINISHED", (start - created) // unit, (end - start) // unit, 0, 0, 0, 0, 0, "NO_OUTPUTS"]
    checks = {}

    def check(label, request, export, code=2, rows=()):
        checks[label] = compare(root, java, jar, label, request, export, code, rows)

    check("tutorial", READ, run, 0, [official])
    requests, exports, rows = mixed(run)
    check("mixed", requests, exports, 0, rows)
    cohort, details, expected_rows = batch()
    check("cohort", cohort, details, 0, expected_rows)
    check("empty_export", READ, [], 0, [[1, "MISSING", *([NA] * 7), "MISSING"]])
    check("duplicate_request", [READ, READ], run)
    check("duplicate_export", READ, [run, run])
    check("unexpected_run", READ, [run, exports[0]])
    check("parent_mismatch", READ, dict(run, package=dict(run["package"], automation=READ["run"])))
    check("version_mismatch", READ, dict(run, package=dict(run["package"], version="test-private-version")))
    check("unknown_status", READ, dict(run, status="test-private-status"))
    check("backwards_time", READ, dict(run, end_time=run["created_on"]))
    check("missing_file", READ, None, 3)
    return dict(status="verified", hosted_execution=False, tutorial_response_sha256=EXAMPLE_SHA256,
                tutorial_row=dict(zip(COLUMNS, official)), checks=checks, check_count=len(checks),
                cohort_rows=len(cohort), cohort_exports=len(details),
                cohort_reviews={v: sum(row[-1] == v for row in expected_rows) for v in ("MISSING", "STOP", "VERIFY")},
                mixed_rows=len(rows), mixed_states=sorted({row[1] for row in rows} - {"MISSING"}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "tutorial", "out"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.exit(2, "FAIL2. Select a new report path.\n")
    java = shutil.which(str(args.java))
    if not java or not args.jar.is_file() or not args.tutorial.is_file():
        parser.exit(3, "SKIP3. Supply Java, the executable JAR and the saved deployment tutorial.\n")
    files = (Path(java).resolve(), args.jar.resolve(), args.tutorial.resolve())
    before = [sha(p) for p in files]
    with tempfile.TemporaryDirectory() as folder:
        report = verify(Path(folder), *files)
    require(before == [sha(p) for p in files], "Verification input changed")
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
