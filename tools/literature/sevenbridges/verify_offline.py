# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise the Java-only validator using the vendor tutorial and compare results with a local SDK run."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parents[3] / "docs/literature/catalog-20261220"))
from verify_sb_rheo import IDENTITY, SUBMIT, EXAMPLE_SHA256, example, require, sha


def cases(package):
    yield "input_check", "package", SUBMIT, package, "LOCAL_CHECKED", [1, 1, 0, 0, 0, 0]
    yield "exported_schema", "schema", dict(IDENTITY, inputs=SUBMIT["inputs"]), package["schema"], \
        "LOCAL_CHECKED", [1, 1, 0, 0, 0, 0]
    yield "archived", "package", SUBMIT, dict(package, archived=True), None, []
    for label, default, required, inputs, status, counts in [
            ("string_default", "test-private-default", True, {}, "LOCAL_CHECKED", [1, 0, 1, 0, 0, 0]),
            ("explicit_null_required", "valid", True, {"project_name": None}, None, []),
            ("bad_string_default_number", 42, True, {}, None, []),
            ("bad_string_default_boolean", False, True, {}, None, []),
            ("bad_string_default_object", {}, True, {}, None, []),
            ("bad_string_default_null", None, True, {}, None, []),
            ("override_bad_default", 42, True, SUBMIT["inputs"], "LOCAL_CHECKED", [1, 1, 0, 0, 0, 0]),
            ("optional_bad_default", 42, False, {}, None, []),
            ("explicit_null_optional", 42, False, {"project_name": None}, "LOCAL_CHECKED", [1, 0, 0, 0, 1, 0]),
            ("invalid_required_flag", "valid", 1, {}, None, [])]:
        field = dict(type="String", required=required, default=default)
        snapshot = dict(package, schema={"inputs": {"project_name": field}})
        yield label, "package", dict(SUBMIT, inputs=inputs), snapshot, status, counts
    fields = dict(count=dict(type="Int", required=True, default=0),
                  enabled=dict(type="Boolean", required=True, default=False),
                  fraction=dict(type="Float", required=True, default=0.5))
    for label, inputs in [("scalar_defaults", {}), ("boolean_for_int", {"count": True}),
                          ("text_for_float", {"fraction": "0.5"}), ("number_for_boolean", {"enabled": 1})]:
        yield label, "package", dict(SUBMIT, inputs=inputs), dict(package, schema=dict(inputs=fields)), \
            None if inputs else "LOCAL_CHECKED", [] if inputs else [3, 0, 3, 0, 0, 0]
    yield "other_type", "schema", dict(IDENTITY, inputs={"data": ["test-private-item"]}), \
        {"inputs": {"data": {"type": "List"}, "optional": {}}}, "LOCAL_PARTIAL", [2, 1, 0, 1, 0, 1]


def verify(args, root, sdk):
    package = example(args.tutorial)["package"]
    report = {}
    for label, scope, request, snapshot, status, counts in cases(package):
        folder = root / label
        folder.mkdir()
        src, schema, dest = [folder / name for name in ("test-private-request", "test-private-export", "report")]
        src.write_text(json.dumps(request), encoding="utf-8")
        schema.write_text(json.dumps(snapshot), encoding="utf-8")
        original = sha(src), sha(schema)
        env = {k: v for k, v in os.environ.items() if k.upper() in {"SYSTEMROOT", "WINDIR", "SYSTEMDRIVE"}}
        env.update(HOME=str(folder), USERPROFILE=str(folder), TMP=str(folder), TEMP=str(folder), TMPDIR=str(folder))
        # No client, interpreter path, live flags or credentials.
        p = subprocess.run([args.java.resolve(), "-jar", args.jar.resolve(), "sb-task", "rheo-validate",
                            "--input", src, "--" + scope, schema, "--out", dest, "--no-config", "--no-log"],
                           cwd=folder, env=env, capture_output=True, timeout=90)
        expected = 0 if status else 2
        require(p.returncode == expected and original == (sha(src), sha(schema)), label + " exit or input change")
        require(json.loads((dest / "analysis-status.json").read_bytes())["exit_code"] == expected, label + " status")
        require(not any((dest / f).exists() for f in ("task.py", "automation.tsv", "task.tsv")), label + " API files")
        streams = [p.stdout, p.stderr, *(f.read_bytes() for f in dest.rglob("*") if f.is_file())]
        for text in streams:
            require(all(s.encode() not in text for s in ("test-private-", "project_name", *IDENTITY.values())),
                    label + " private value")
        table = dest / "validation.tsv"
        if status:
            with table.open(encoding="utf-8", newline="") as f:
                records = list(csv.reader(f, delimiter="\t"))
            require(records == [["scope", "status", "fields", "supplied", "defaulted", "absent", "nulls", "unchecked"],
                                [scope, status, *map(str, counts)]], label + " aggregate")
        else:
            require(not table.exists() and b"FAIL2" in p.stderr, label + " failure report")
        if label not in {"input_check", "exported_schema", "archived", "other_type"}:
            for action in ("check", "run"):
                observed = sdk[label + "_" + action]
                require(observed["exit"] == expected and observed["requests"] == (2 if status and action == "run" else 1),
                        label + " " + action + " disagreement")
        report[label] = dict(exit=expected, status=status, counts=counts)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "tutorial", "loopback", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    receipt = json.loads(args.loopback.read_bytes())
    jar = sha(args.jar)
    require(receipt["inputs"]["jar"] == jar and receipt["hosted_execution"] is False
            and receipt["tutorial_response_sha256"] == EXAMPLE_SHA256, "Use the same JAR and tutorial for both checks")
    with tempfile.TemporaryDirectory() as tmp:
        result = verify(args, Path(tmp), receipt["cases"])
    require(sha(args.jar) == jar, "JAR changed")
    with args.out.open("x", encoding="utf-8") as out:
        json.dump(dict(jar_sha256=jar, example_sha256=EXAMPLE_SHA256, verifier_sha256=sha(HERE),
                       hosted_execution=False, cases=result), out, indent=2, sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
