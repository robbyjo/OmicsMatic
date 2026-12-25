# SPDX-License-Identifier: GPL-3.0-or-later
"""Cross-check effective RHEO inputs in Java and the original SDK on HTTPS loopback."""
import argparse
import csv
import html
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3] / "docs/literature/catalog-20261220"))
from verify_sb_rheo import (EXAMPLE_SHA256, GET_PACKAGE, IDENTITY, MODEL_SHA256, POST,
                            SUBMIT, example, fingerprint, loopback_tls, observe, require, sha)
from verify_sb_task import FILE

FOLDER = "5f12345678000000abcd0124"
PROJECT = "test-private-owner/study"
VOLUME = "test-private-owner/volume:run 1"
QUEUE = "QUEUED_FOR_EXECUTION"
COLUMNS = ["fields", "supplied", "defaulted", "absent", "nulls", "unchecked"]


def tutorial_schema(path, package):
    # This is the tutorial's separate local export, not the package returned by runs get.
    page = html.unescape(path.read_text(encoding="utf8"))
    start = page.index("cat .schema")
    schema, _ = json.JSONDecoder().raw_decode(page[page.index("{", start):])
    nested = package["schema"]
    require(schema["inputs"] == nested["inputs"] and schema["outputs"] == nested["outputs"],
            "Review the tutorial's independent schema export")
    require(schema["settings"] != nested["settings"], "Check vendor tutorial settings revision")
    return schema


def cases():
    # Expected counts follow COLUMNS. None means failure after package lookup.
    # Only a malformed request must stop before both GET and POST.
    valid = {
        "File": FILE, "Folder": FOLDER, "Project": PROJECT,
        "VolumeFile": VOLUME + "/test-private-reads 1.cram", "VolumeFolder": VOLUME,
        "List[File]": [FILE], "List[Folder]": [FOLDER], "List[Project]": [PROJECT],
        "List[VolumeFile]": [VOLUME + "/test-private-reads 2.cram"], "List[VolumeFolder]": [VOLUME],
        "List[str]": ["test-private-text", ""], "List[bool]": [False, True],
        "List[int]": [-(2**63), 0, 2**63 - 1], "List[float]": [-1, 0.25], "List[Int]": [3, -4]
    }
    fields = {f"test-private-port-{i}": dict(type=kind, required=True)
              for i, kind in enumerate(valid)}
    values = dict(zip(fields, valid.values()))
    n = len(fields)
    yield "typed_inputs", fields, values, [n, n, 0, 0, 0, 0]
    defaults = {k: dict(f, default=values[k]) for k, f in fields.items()}
    yield "typed_defaults", defaults, {}, [n, 0, n, 0, 0, 0]

    key = "test-private-port"

    def field(kind, **kw):
        return {key: dict(type=kind, **kw)}

    yield "override", field("File", default="../invalid"), {key: FILE}, [1, 1, 0, 0, 0, 0]
    nullable = field("List[File]", default=[FILE])
    nullable["test-private-optional"] = {"type": "Folder"}
    yield "optional_null", nullable, {key: None}, [2, 0, 0, 1, 1, 0]
    for label, kind, value in (
            ("empty_file", "File", ""), ("invalid_folder", "Folder", "test-private-path/name"),
            ("cwl_as_file", "File", {"class": "File", "path": FILE}),
            ("invalid_project", "Project", PROJECT + "/extra"),
            ("volume_parent", "VolumeFile", VOLUME + "/../item"),
            ("volume_dot", "VolumeFolder", VOLUME + "/."),
            ("volume_backslash", "VolumeFile", VOLUME + "\\item"),
            ("volume_empty", "VolumeFolder", VOLUME + "//child"),
            ("volume_missing_path", "VolumeFile", "test-private-owner/volume:"),
            ("file_list", "List[File]", [FILE, "../item"]),
            ("folder_list", "List[Folder]", [FOLDER, None]),
            ("project_list", "List[Project]", [PROJECT, "test-private-slug"]),
            ("int_list", "List[int]", [1, True]),
            ("bool_list", "List[bool]", [False, 0]),
            ("float_list", "List[float]", [1, "0.25"]),
            ("untyped_scalar", "List", "test-private-text"),
            ("oversized_integer", "List[Int]", [2**63])):
        yield label, field(kind), {key: value}, None
    nested = "test-private-leaf"
    for _ in range(78):
        nested = [nested]
    yield "excessive_depth", field("Other"), {key: nested}, None
    yield "oversized_default", field("Int", default=2**63), {}, None
    yield "empty_typed", field("List[File]", required=True), {key: []}, [1, 1, 0, 0, 0, 0]
    yield "unknown_item", field("List[Custom]"), {key: ["test-private-label"]}, [1, 1, 0, 0, 0, 1]
    yield "private_default", field("Enum", default=[{"api_key": "test-private-key"}]), {}, None
    yield "cwl_default", field("Enum", default={"class": "File", "path": "../unsafe"}), {}, None
    yield "untyped_list", field("List"), {key: ["test-private-item"]}, [1, 1, 0, 0, 0, 1]
    yield "enum_default", field("Enum", default="test-private-item"), {}, [1, 0, 1, 0, 0, 1]


def local(paths, root, label, request, scope, export, expected, counts):
    folder = root / (label + "_local")
    folder.mkdir()
    src, snapshot, dest = (folder / n for n in ("test-private-request", "test-private-export", "report"))
    src.write_bytes(json.dumps(request).encode())
    snapshot.write_bytes(json.dumps(export).encode())
    before = sha(src), sha(snapshot)
    env = {k: v for k, v in os.environ.items() if k.upper() in {"SYSTEMROOT", "WINDIR", "SYSTEMDRIVE"}}
    env.update(HOME=str(folder), USERPROFILE=str(folder), TMP=str(folder), TEMP=str(folder), TMPDIR=str(folder))
    result = subprocess.run([paths["java"], "-jar", paths["jar"], "sb-task", "rheo-validate",
                             "--input", src, "--" + scope, snapshot, "--out", dest, "--no-config", "--no-log"],
                            cwd=folder, env=env, capture_output=True, timeout=90)
    require(result.returncode == expected and before == (sha(src), sha(snapshot)), label + " local exit or input")
    require(json.loads((dest / "analysis-status.json").read_bytes())["exit_code"] == expected, label + " status")
    require(not any((dest / p).exists() for p in ("task.py", "automation.tsv", "task.tsv")), label + " API files")
    streams = [result.stdout, result.stderr, *(p.read_bytes() for p in dest.rglob("*") if p.is_file())]
    for stream in streams:
        require(all(s.encode() not in stream for s in ("test-private-", "project_name", FILE, FOLDER,
                                                        *IDENTITY.values())), label + " local redaction")
    table = dest / "validation.tsv"
    warning = (dest / "WARNINGS.md").read_bytes()
    if expected:
        require(not table.exists() and b"FAIL2" in result.stderr and b"FAIL2" in warning, label + " failure report")
        return "FAIL2"
    status = "LOCAL_PARTIAL" if counts[-1] else "LOCAL_CHECKED"
    with table.open(encoding="utf8", newline="") as f:
        require(list(csv.reader(f, delimiter="\t")) == [["scope", "status", *COLUMNS],
                                                      [scope, status, *map(str, counts)]], label + " counts")
    require(status.encode() in warning, label + " local warning")
    return status


def verify(paths, root):
    run = example(paths["tutorial"])
    package = run["package"]
    schema = tutorial_schema(paths["tutorial"], package)
    tls = loopback_tls(root, paths["openssl"])
    results = {}

    def compare(label, deployed, values, counts, standalone=None):
        require(label not in results, "Duplicate verification case")
        req = dict(SUBMIT, inputs=values)
        code = 2 if counts is None else 0
        partial = bool(counts and counts[-1])
        export = ("package", deployed) if standalone is None else ("schema", standalone)
        decision = local(paths, root, label, req, *export, code, counts)
        replies = {} if label in ("oversized_integer", "excessive_depth") else {GET_PACKAGE: (200, deployed)}
        args = root, tls, paths["java"], paths["jar"], paths["python"]
        check = observe(*args, label + "_check", "rheo-check", dict(IDENTITY, inputs=values), replies,
                        expected=code, status="PARTIAL" if partial else "READY", partial=partial)
        # observe verifies method order, request body, report contents and output redaction.
        if not code:
            response = dict(run, package=deployed, name=req["name"], inputs=values, status=QUEUE)
            replies = {**replies, POST: (201, response)}
        start = observe(*args, label + "_run", "rheo-run", req, replies,
                        expected=code, status=QUEUE, partial=partial)
        require(check["exit"] == start["exit"] == code, label + " SDK disagreement")
        results[label] = dict(local=decision, check=check.get("status", "FAIL2"),
                              run=start.get("status", "FAIL2"), counts=dict(zip(COLUMNS, counts or [])),
                              get_requests=2 * check["requests"], post_requests=start["requests"] - check["requests"])

    compare("tutorial_schema", package, SUBMIT["inputs"], [1, 1, 0, 0, 0, 0], schema)
    compare("tutorial_package", package, SUBMIT["inputs"], [1, 1, 0, 0, 0, 0])
    for label, fields, inputs, counts in cases():
        compare(label, dict(package, schema={"inputs": fields}), inputs, counts)
    totals = dict(cases=len(results), local_checks=len(results), sdk_checks=len(results), sdk_runs=len(results))
    for key in ("get_requests", "post_requests"):
        totals[key] = sum(case[key] for case in results.values())
    for value in ("LOCAL_CHECKED", "LOCAL_PARTIAL", "FAIL2"):
        totals[value] = sum(case["local"] == value for case in results.values())
    return dict(status="verified", hosted_execution=False, sdk="sevenbridges-python 2.11.2",
                sdk_model_sha256=MODEL_SHA256, tutorial_response_sha256=EXAMPLE_SHA256,
                tutorial_schema_sha256=fingerprint(schema), counts=totals, checks=results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "openssl", "python", "jar", "tutorial", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.exit(2, "FAIL2. Select a new report path.\n")
    if not all(shutil.which(str(p)) for p in (args.java, args.openssl)) or not all(
            p.is_file() for p in (args.jar, args.python, args.tutorial)):
        parser.exit(3, "SKIP3. Supply Java, OpenSSL, the JAR, isolated SDK interpreter and public tutorial.\n")
    paths = dict(java=Path(shutil.which(str(args.java))).resolve(), openssl=Path(shutil.which(str(args.openssl))).resolve(),
                 python=args.python.absolute(), jar=args.jar.resolve(), tutorial=args.tutorial.resolve())
    probe = subprocess.run([paths["python"], "-I", "-B", "-c",
                            "import hashlib,importlib.metadata as m; from pathlib import Path; "
                            "from sevenbridges.models import automation as a; "
                            "print(m.version('sevenbridges-python'),hashlib.sha256(Path(a.__file__).read_bytes()).hexdigest())"],
                           capture_output=True, timeout=60)
    if probe.returncode or probe.stdout.decode().strip().split() != ["2.11.2", MODEL_SHA256]:
        parser.exit(3, "SKIP3. Supply the original sevenbridges-python 2.11.2 wheel and dependencies.\n")
    hashes = {k: sha(p) for k, p in paths.items()}
    with tempfile.TemporaryDirectory() as folder:
        report = verify(paths, Path(folder))
    require(hashes == {k: sha(p) for k, p in paths.items()}, "Verification input changed")
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
