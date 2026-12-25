# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise the real sevenbridges-python client against isolated HTTPS, with no live account."""
import argparse
import hashlib
import html
from http.server import ThreadingHTTPServer
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from threading import Thread
from zipfile import ZipFile

from verify_sb_task import Handler, loopback_tls, sha, DECOY, FAKE_TOKEN, PRIVATE_ERROR


MODEL_SHA256 = "e1d0fe4d08dec03353e51049ab64ed45eebc403e6f67da89ba2b78b9a581f6cd"
EXAMPLE_SHA256 = "5d353340eb5db2c548af8b1730d3642e31eef8c77fb062ed09b506fff6a2c330"
AUTOMATION = "00000001-0002-4003-8004-000000000005"
PACKAGE = "00000011-0012-4013-8014-000000000015"
RUN = "00000021-0022-4023-8024-000000000025"
VERSION = "0.0.1"
GET_PACKAGE = "GET", "/v2/automation/packages/" + PACKAGE
POST = "POST", "/v2/automation/runs"
GET = "GET", "/v2/automation/runs/" + RUN
STATE = "GET", GET[1] + "/state"
IDENTITY = dict(automation=AUTOMATION, package=PACKAGE, version=VERSION)
READ = dict(IDENTITY, run=RUN)
SUBMIT = dict(IDENTITY, name="test-private-name", inputs={"project_name": "test-private-project"}, memory_limit=2000)
STATE_BODY = {"main": {"substeps": {}, "inputs": {"id": "test-private-state"},
                       "error": {"trace": PRIVATE_ERROR, "message": "test-private-message"}}}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode("ascii")).hexdigest()


def example(path):
    # Read the public tutorial as data, never as HTML or executable code.
    content = html.unescape(path.read_text(encoding="utf8"))
    start = content.index("sb --output json automations runs get")
    offset = content.index(" | python -m json.tool\n{", start)
    payload, _ = json.JSONDecoder().raw_decode(content[offset:].split("\n", 1)[1])
    require(fingerprint(payload) == EXAMPLE_SHA256, "Check the official run example revision")
    # Both relation identifiers have masked groups. Use distinct synthetic IDs and a test run ID.
    text = json.dumps(payload)
    for src, dest in [(payload["automation"]["id"], AUTOMATION),
                      (payload["package"]["id"], PACKAGE), (payload["id"], RUN)]:
        text = text.replace(src, dest)
    run = json.loads(text)
    require(run["package"]["automation"] == AUTOMATION and run["package"]["version"] == VERSION
            and run["status"] == "FINISHED", "Tutorial response structure")
    return run


def observe(root, tls, java, jar, python, label, action, request, replies, *, expected=0,
            status=None, consent=True, missing=False, partial=False):
    case = root / label
    case.mkdir()
    dest, source = case / "out", case / "request.json"
    payload = request if isinstance(request, bytes) else json.dumps(request).encode()
    source.write_bytes(payload)
    env = {k: v for k, v in os.environ.items() if k.upper() in
           {"SYSTEMROOT", "WINDIR", "LANG", "LC_ALL", "PATH", "PATHEXT", "SYSTEMDRIVE", "COMSPEC"}}
    env.update(HOME=str(case), USERPROFILE=str(case), SB_AUTH_TOKEN=DECOY,
               TEMP=str(case), TMP=str(case), TMPDIR=str(case), NO_PROXY="127.0.0.1")
    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as server:
        server.socket = tls.wrap_socket(server.socket, server_side=True)
        server.events = []
        server.replies = replies
        worker = Thread(target=server.serve_forever, args=(0.03,), daemon=True)
        worker.start()
        try:
            args = [java, "-jar", jar, "sb-task", action, "--python", case / "absent" if missing else python,
                    "--input", source, "--out", dest, "--test-port", str(server.server_port),
                    "--test-ca", root / "cert.pem", "--no-log", "--no-config"]
            if action == "rheo-run" and consent:
                args.extend(["--allow", "start-automation"])
            process = subprocess.run(args, cwd=case, env=env, capture_output=True, timeout=125)
        finally:
            server.shutdown()
            worker.join()
    require(source.read_bytes() == payload, label + " input changed")
    require([k for k, _, _ in server.events] == list(replies), label + " request order, count or method")
    for key, data, authenticated in server.events:
        require(authenticated, label + " unexpected authentication")
        if key == POST:
            want = {k: request[k] for k in ("package", "inputs", "name", "memory_limit") if k in request}
            require(fingerprint(data) == fingerprint(want), label + " request body")
        else:
            require(data is None, label + " unexpected body")
    require(process.returncode == expected, f"{label} exit {process.returncode}, expected {expected}")
    info = json.loads((dest / "analysis-status.json").read_bytes())
    require(info == {"status": {0: "completed", 2: "failed", 3: "skipped"}[expected],
                     "exit_code": expected}, label + " analysis status")
    warnings = (dest / "WARNINGS.md").read_bytes()
    require(b"RHEO" in warnings or expected != 0, label + " missing RHEO warning")
    for path in ("reply.tmp", "task.py", "task.tsv"):
        require(not (dest / path).exists(), label + " residual output")
    leaks = [FAKE_TOKEN, DECOY, PRIVATE_ERROR, "test-private-", "automation.log", "fastqc-testrun-on-platform"]
    for stream in [process.stdout, process.stderr, *(p.read_bytes() for p in dest.rglob("*") if p.is_file())]:
        require(all(v.encode() not in stream for v in leaks), label + " private data in output")
    table = dest / "automation.tsv"
    result = {"exit": expected, "requests": len(server.events)}
    if expected:
        require(not table.exists(), label + " partial report")
        require((b"FAIL2" if expected == 2 else b"SKIP3") in warnings, label + " diagnostics")
        if POST in replies:
            require(b"before any retry" in warnings, label + " ambiguous run warning")
        return result
    digest = fingerprint(STATE_BODY) if action == "rheo-state" else "-"
    fields = [action, AUTOMATION, PACKAGE, VERSION, "-" if action == "rheo-check" else RUN, status, digest]
    require(table.read_text(encoding="utf8").splitlines() == [
        "action\tautomation\tpackage\tversion\trun\tstatus\tstate_sha256", "\t".join(fields)
    ], label + " automation report")
    require((b"PARTIAL" in warnings) == partial, label + " partial warning")
    if status in {"FAILED", "ABORTED"}:
        require(("RHEO RUN " + status).encode() in warnings, label + " remote error warning")
    elif status not in {"READY", "PARTIAL", "FINISHED"}:
        require(b"TRANSITION IN PROGRESS" in warnings, label + " transition warning")
    result.update(status=status, table_sha256=sha(table))
    return result


def verify(paths, root):
    run = example(paths["tutorial"])
    package = run["package"]
    get = {GET_PACKAGE: (200, package)}
    details = {**get, GET: (200, run)}
    tls = loopback_tls(root, paths["openssl"])
    cases = {}

    def check(label, action, request, replies, **options):
        require(label not in cases, "Duplicate case")
        cases[label] = observe(root, tls, paths["java"], paths["jar"], paths["python"], label,
                               "rheo-" + action, request, replies, **options)

    check("package", "check", IDENTITY, get, status="READY")
    check("input_check", "check", dict(IDENTITY, inputs=SUBMIT["inputs"]), get, status="READY")
    check("tutorial", "status", READ, details, status="FINISHED")
    for status in ["CREATED", "SENT_TO_EXECUTION", "QUEUED_FOR_EXECUTION", "RUNNING",
                   "FINISHED", "QUEUED_FOR_TERMINATION", "ABORTED", "FAILED"]:
        scalar = dict(run, package=PACKAGE, automation=AUTOMATION, status=status)
        check("status_" + status, "status", READ, {**get, GET: (200, scalar)}, status=status)
    submitted = dict(run, name=SUBMIT["name"], status="QUEUED_FOR_EXECUTION", inputs=SUBMIT["inputs"])
    check("start", "run", SUBMIT, {**get, POST: (201, submitted)}, status=submitted["status"])
    check("default_memory", "run", {k: v for k, v in SUBMIT.items() if k != "memory_limit"},
          {**get, POST: (200, submitted)}, status=submitted["status"])
    for key, value in [("object", STATE_BODY), ("encoded", json.dumps(STATE_BODY))]:
        check("state_" + key, "state", READ, {**details, STATE: (200, value)}, status="FINISHED")
    check("bad_state", "state", READ, {**details, STATE: (200, "<error>")}, expected=2)
    check("no_permission", "run", SUBMIT, {}, consent=False, expected=2)
    check("missing_python", "check", IDENTITY, {}, missing=True, expected=3)
    check("duplicate_input", "check", b'{"version": "v2", "version": "v1"}', {}, expected=2)
    for key, changes in [
            ("wrong_id", {"automation": "noncanonical"}), ("secret", {"secret_settings": {}}),
            ("nested_token", {"inputs": {"field": [{"authorization": "test-private-code"}]}}),
            ("bad_memory", {"memory_limit": 4001}), ("bool_memory", {"memory_limit": True}),
            ("missing_version", {"version": ""}), ("bad_file", {"inputs": {"class": "File", "path": "../local"}})]:
        check(key, "run", dict(SUBMIT, **changes), {}, expected=2)
    for key, changes in [
            ("wrong_package", {"id": RUN}), ("wrong_parent", {"automation": RUN}),
            ("wrong_version", {"version": "2"}), ("archived", {"archived": True}),
            ("archive_unknown", {"archived": None}), ("missing_schema", {"schema": None})]:
        check(key, "run", SUBMIT, {GET_PACKAGE: (200, dict(package, **changes))}, expected=2)
    for key, values in [("missing_required", {}), ("unrecognized_port", {"unknown": "test-private-project"}),
                        ("wrong_type", {"project_name": 42})]:
        check(key, "run", dict(SUBMIT, inputs=values), get, expected=2)
    # The same supplied input must pass or fail before either action can proceed.
    # A successful run submits only the caller's inputs, including an explicit {}.
    def schema_case(label, fields, inputs, valid=False):
        deployed = dict(package, schema={"inputs": fields})
        only_package = {GET_PACKAGE: (200, deployed)}
        response = dict(submitted, package=deployed, inputs=inputs)
        check(label + "_check", "check", dict(IDENTITY, inputs=inputs), only_package,
              expected=0 if valid else 2, status="READY")
        check(label + "_run", "run", dict(SUBMIT, inputs=inputs),
              {**only_package, POST: (201, response)} if valid else only_package,
              expected=0 if valid else 2, status=submitted["status"])

    def string_field(value, required=True):
        return {"project_name": {"type": "String", "required": required, "default": value}}

    fallback = string_field("test-private-default")
    null_input = {"project_name": None}
    schema_case("string_default", fallback, {}, valid=True)
    schema_case("explicit_null_required", fallback, null_input)
    for kind, value in [("number", 42), ("boolean", False), ("object", {}), ("null", None)]:
        schema_case("bad_string_default_" + kind, string_field(value), {})
    schema_case("override_bad_default", string_field(42), SUBMIT["inputs"], valid=True)
    optional = string_field(42, required=False)
    schema_case("optional_bad_default", optional, {})
    schema_case("explicit_null_optional", optional, null_input, valid=True)
    schema_case("invalid_required_flag", string_field("test-private-default", required=1), {})
    # Metadata-only checks do not resolve inputs, even if a default would fail.
    check("metadata_only_bad_default", "check", IDENTITY,
          {GET_PACKAGE: (200, dict(package, schema={"inputs": string_field(False)}))}, status="READY")

    scalars = {
        "count": {"type": "Int", "required": True, "default": 0},
        "enabled": {"type": "Boolean", "required": True, "default": False},
        "fraction": {"type": "Float", "required": True, "default": 0.5},
    }
    schema_case("scalar_defaults", scalars, {}, valid=True)
    schema_case("boolean_for_int", scalars, {"count": True})
    schema_case("text_for_float", scalars, {"fraction": "0.5"})
    schema_case("number_for_boolean", scalars, {"enabled": 1})

    for key, changes in [
            ("run_parent", {"automation": PACKAGE}), ("run_package", {"package": {"id": AUTOMATION}}),
            ("run_id", {"id": AUTOMATION}), ("run_version", {"package": dict(package, version="2")}),
            ("run_status", {"status": "UNKNOWN"})]:
        check(key, "state", READ, {**get, GET: (200, dict(run, **changes))}, expected=2)
    check("post_no_id", "run", SUBMIT, {**get, POST: (201, {k: v for k, v in submitted.items() if k != "id"})},
          expected=2)
    for code in [307, 401, 503]:
        check("post_" + str(code), "run", SUBMIT, {**get, POST: (code, {"code": code, "message": PRIVATE_ERROR})},
              expected=2)
    return cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "python", "tutorial", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--openssl", default="openssl")
    args = parser.parse_args()
    if args.out.exists():
        parser.exit(2, "FAIL2. Select a new report path.\n")
    if not all(shutil.which(binary) for binary in (args.java, args.openssl)) or not all(
            p.is_file() for p in (args.jar, args.python, args.tutorial)):
        parser.exit(3, "SKIP3. Supply Java, OpenSSL, the JAR, SDK interpreter and public tutorial HTML.\n")
    paths = dict(java=Path(shutil.which(args.java)).resolve(), openssl=Path(shutil.which(args.openssl)).resolve(),
                 jar=args.jar.resolve(), python=args.python.absolute(), tutorial=args.tutorial.resolve(),
                 verifier=Path(__file__), harness=Path(__file__).with_name("verify_sb_task.py"))
    probe = subprocess.run([paths["python"], "-I", "-B", "-c",
                            "import hashlib,importlib.metadata as m; from pathlib import Path; "
                            "from sevenbridges.models import automation as a; "
                            "print(m.version('sevenbridges-python'),hashlib.sha256(Path(a.__file__).read_bytes()).hexdigest())"],
                           capture_output=True, timeout=60)
    if probe.returncode or probe.stdout.decode().strip().split() != ["2.11.2", MODEL_SHA256]:
        parser.exit(3, "SKIP3. Supply the original sevenbridges-python 2.11.2 wheel and dependencies.\n")
    hashes = {k: sha(p) for k, p in paths.items()}
    with ZipFile(paths["jar"]) as z:
        driver = hashlib.sha256(z.read("org/jlinalg/sevenbridges/task.py")).hexdigest()
    with tempfile.TemporaryDirectory() as folder:
        cases = verify(paths, Path(folder))
    require(hashes == {k: sha(p) for k, p in paths.items()}, "Verification input changed")
    report = dict(status="verified", hosted_execution=False, tutorial_response_sha256=EXAMPLE_SHA256,
                  sdk="sevenbridges-python 2.11.2", sdk_model_sha256=MODEL_SHA256, driver_sha256=driver,
                  inputs=hashes, cases=cases)
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
