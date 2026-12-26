# SPDX-License-Identifier: GPL-3.0-or-later
"""Exercise reviewed sb-task submissions against synthetic loopback HTTPS responses.

Use Python 3.11+, OpenSSL, Java, the executable JAR and a separate --python
with sevenbridges-python 2.11.2. No platform account or hosted request is used.
"""
import argparse
import hashlib
from http.server import ThreadingHTTPServer
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from threading import Thread

HERE = Path(__file__).resolve()
FIXTURES = HERE.parents[3] / "docs/literature/catalog-20261220"
sys.path.insert(0, str(FIXTURES))
from verify_sb_task import (APP, DECOY, DRAFT, FAKE_TOKEN, FILE, Handler, NAME,
                            PRIVATE_ERROR, PROJECT, READ, START, TASK, loopback_tls, sha, task)
from verify_sb_rheo import AUTOMATION, GET_PACKAGE, PACKAGE, POST, RUN, SUBMIT, VERSION, example

REQUEST = dict(DRAFT, task=TASK)
DRAFT_DATA = task("DRAFT", inputs=DRAFT["inputs"], batch=False,
                  execution_settings={"instance": "test-private-instance", "count": 1})[1]
FIELDS = {"project_name": {"type": "String", "required": True},
          "copies": {"type": "Int", "default": 3}}
DEPLOYED = dict(automation=AUTOMATION, id=PACKAGE, version=VERSION, archived=False,
                schema={"inputs": FIELDS, "settings": {"mode": "test-private-setting"}})
QUEUED = "QUEUED_FOR_EXECUTION"
SUBMITTED = dict(id=RUN, automation=AUTOMATION, package=PACKAGE, status=QUEUED,
                 name=SUBMIT["name"], inputs=SUBMIT["inputs"])
PRIVATE = [DECOY, FAKE_TOKEN, NAME, FILE, PRIVATE_ERROR, "test-private-", "5f12345678000000abcd0124"]


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def canonical(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=True, separators=(",", ":"),
                      allow_nan=False).encode("ascii")


def proof(action, request_sha, detail, endpoint="loopback"):
    record = ["omicsmatic-sb-review-v1", endpoint, action, request_sha, detail]
    return hashlib.sha256(canonical(record)).hexdigest()


def reordered(obj):
    if isinstance(obj, list):
        return [reordered(x) for x in obj]
    if isinstance(obj, dict):
        return {k: reordered(v) for k, v in reversed(obj.items())}
    return obj


def invoke(paths, root, tls, label, action, request, detail, *, digest=None, allow=True,
           error=0, lookup=True, absent=False):
    rheo = action.startswith("rheo-")
    review = action in ("review", "rheo-review")
    get, post = (GET_PACKAGE, POST) if rheo else (READ, START)
    replies = {get: (200, detail)} if lookup else {}
    if not review and not error:
        replies[post] = (201, SUBMITTED) if rheo else task("QUEUED")
    case = root / label
    case.mkdir()
    src, out = case / "request.json", case / "result"
    payload = request if isinstance(request, bytes) else json.dumps(request).encode()
    src.write_bytes(payload)
    request_sha = hashlib.sha256(payload).hexdigest()
    env = {k: v for k, v in os.environ.items()
           if k.upper() in {"SYSTEMROOT", "WINDIR", "SYSTEMDRIVE", "LANG", "LC_ALL",
                            "PATH", "PATHEXT", "COMSPEC"}}
    env.update(HOME=str(case), USERPROFILE=str(case), SB_AUTH_TOKEN=DECOY,
               TEMP=str(case), TMP=str(case), TMPDIR=str(case), NO_PROXY="127.0.0.1")
    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as server:
        server.socket = tls.wrap_socket(server.socket, server_side=True)
        server.events, server.replies = [], replies
        worker = Thread(target=server.serve_forever, args=(0.03,), daemon=True)
        worker.start()
        try:
            cmd = [paths["java"], "-jar", paths["jar"], "sb-task", action,
                   "--python", case / "missing" if absent else paths["python"],
                   "--input", src, "--out", out, "--test-port", str(server.server_port),
                   "--test-ca", root / "cert.pem", "--no-log", "--no-config"]
            if not review and allow:
                cmd.extend(["--allow", "start-automation" if rheo else "start-task"])
            if digest is not None:
                cmd.extend(["--reviewed-sha256", digest])
            proc = subprocess.run(cmd, cwd=case, env=env, capture_output=True, timeout=120)
        finally:
            server.shutdown()
            worker.join()

    require(src.read_bytes() == payload, "modified input")
    events = [key for key, _, _ in server.events]
    require(events == list(replies), "wrong request sequence or count")
    for key, body, auth in server.events:
        require(auth, "unexpected authentication")
        if key == POST:
            expected = {k: request[k] for k in ("package", "name", "memory_limit", "inputs")}
            require(canonical(body) == canonical(expected), "unexpected automation inputs")
        else:
            require(body is None, "unexpected request payload")
    require(proc.returncode == error, f"expected exit {error}, observed {proc.returncode}")
    status = {0: "completed", 2: "failed", 3: "skipped"}[error]
    info = json.loads((out / "analysis-status.json").read_bytes())
    require((info["status"], info["exit_code"]) == (status, error), "incorrect status")
    note = (out / "WARNINGS.md").read_bytes()
    require(note.strip(), "empty warnings")
    files = [p for p in out.rglob("*") if p.is_file()]
    for data in [proc.stdout, proc.stderr, *(p.read_bytes() for p in files)]:
        require(all(marker.encode() not in data for marker in PRIVATE), "private values exposed")
    manifest = (out / "manifest.yaml").read_text(encoding="utf8")
    tables = [p.relative_to(out).as_posix() for p in files if p.suffix == ".tsv"]
    require({p.relative_to(out).as_posix() for p in files} ==
            {"manifest.yaml", "analysis-status.json", "WARNINGS.md", *tables}, "extra files")
    result = dict(status=status, exit_code=error, wire_count=len(events),
                  gets=events.count(get), posts=events.count(post))
    if error:
        require(not tables and not result["posts"], "rejection produced a table or a POST")
        require((b"FAIL2" if error == 2 else b"SKIP3") in note, "missing error guidance")
    else:
        if review:
            name = "review.tsv"
            expected_digest = proof(action, request_sha, detail)
            expected = ["action\tendpoint\trequest_sha256\treview_sha256",
                        "\t".join([action, "loopback", request_sha, expected_digest])]
        elif rheo:
            name = "automation.tsv"
            expected = ["action\tautomation\tpackage\tversion\trun\tstatus\tstate_sha256",
                        "\t".join([action, AUTOMATION, PACKAGE, VERSION, RUN, QUEUED, "-"])]
        else:
            name = "task.tsv"
            expected = ["action\tproject\tapp\ttask\tstatus",
                        "\t".join([action, PROJECT, APP, TASK, "QUEUED"])]
        require(tables == [name], "wrong result tables")
        require(sha(out / name) in manifest, "table missing from manifest")
        rows = (out / name).read_text(encoding="utf8").splitlines()
        require(rows == expected, "incorrect receipt or submitted result")
        if review:
            result["review_sha256"] = rows[1].split("\t")[-1]
    return result


def run_cases(paths, root, cases):
    tls = loopback_tls(root, paths["openssl"])

    def check(label, action, request, detail, **kw):
        require(label not in cases, "duplicate test")
        cases[label] = {"pass": False}
        result = invoke(paths, root, tls, label, action, request, detail, **kw)
        cases[label] = {"pass": True, **result}
        return result.get("review_sha256")

    for action, start, request, detail in [
            ("review", "start", REQUEST, DRAFT_DATA),
            ("rheo-review", "rheo-run", SUBMIT, DEPLOYED)]:
        # Each invocation uses a fresh server. Only the endpoint family is bound.
        digest = check(action, action, request, detail)
        check(start, start, request, reordered(detail), digest=digest)
        check(action + "_missing_sdk", action, request, detail, error=3, absent=True, lookup=False)
        check(start + "_permission", start, request, detail, error=2,
              digest=digest, allow=False, lookup=False)
        check(start + "_modified_bytes", start, json.dumps(request).encode() + b"\n",
              detail, error=2, digest=digest)
        request_sha = hashlib.sha256(json.dumps(request).encode()).hexdigest()
        check(start + "_other_endpoint", start, request, detail, error=2,
              digest=proof(action, request_sha, detail, endpoint="eu"))
        check(start + "_wrong_proof", start, request, detail, error=2, digest="f" * 64)

    if "tutorial" in paths:
        package = example(paths["tutorial"])["package"]
        approved = check("vendor_package", "rheo-review", SUBMIT, package)
        check("vendor_package_submit", "rheo-run", SUBMIT, package, digest=approved)
        check("vendor_package_changed", "rheo-run", SUBMIT, dict(package, memory_limit=1234),
              digest=approved, error=2)
    raw = json.dumps(REQUEST).encode()
    for label, literal in [("nonfinite", b"NaN"), ("underflow", b"1e-700"),
                           ("lost_precision", b"2.0000000000000000001")]:
        probe = raw.replace(b'"threads": 2', b'"threads": ' + literal)
        require(probe != raw, "number replacement")
        check(label, "review", probe, DRAFT_DATA, error=2, lookup=False)
    check("ambiguous", "review", b'{"inputs": {}, ' + raw[1:], DRAFT_DATA, error=2, lookup=False)
    for name, errors in [("list", []), ("null", None)]:
        check("empty_errors_" + name, "review", REQUEST, dict(DRAFT_DATA, errors=errors))

    inputs = DRAFT["inputs"]
    for name, changes in [
            ("changed_name", {"name": "test-private-new-name"}),
            ("changed_file", {"inputs": dict(inputs, cram=inputs["indexes"][0])}),
            ("changed_order", {"inputs": dict(inputs, labels=["second", "first"])}),
            ("bool_as_number", {"inputs": dict(inputs, check=1)}),
            ("integer_as_real", {"inputs": dict(inputs, threads=2.0)}),
            ("extra_port", {"inputs": dict(inputs, extra=None)}),
            ("batch", {"batch": True}),
            ("batch_numeric", {"batch": 0}),
            ("wrong_errors_type", {"errors": False}),
            ("draft_errors", {"errors": {"message": PRIVATE_ERROR}}),
            ("wrong_state", {"status": "RUNNING"})]:
        check("review_" + name, "review", REQUEST, dict(DRAFT_DATA, **changes), error=2)
    check("missing_batch", "review", REQUEST,
          {k: v for k, v in DRAFT_DATA.items() if k != "batch"}, error=2)
    draft_proof = cases["review"]["review_sha256"]
    for change, fields in [
            ("name", {"name": "test-private-new-name"}),
            ("batch", {"batch": True}),
            ("inputs", {"inputs": dict(inputs, threads=3)}),
            ("metadata", {"execution_settings": {"instance": "test-private-other", "count": 1}}),
            ("metadata_type", {"execution_settings": dict(DRAFT_DATA["execution_settings"], count=True)})]:
        check("start_changed_" + change, "start", REQUEST, dict(DRAFT_DATA, **fields),
              error=2, digest=draft_proof)
    # A matching replacement request and draft still need a new review.
    changed = dict(inputs, threads=4)
    check("simultaneous_change", "start", dict(REQUEST, inputs=changed),
          dict(DRAFT_DATA, inputs=changed), error=2, digest=draft_proof)

    rheo_proof = cases["rheo-review"]["review_sha256"]
    for name, changes in [
            ("memory", {"memory_limit": 2048}),
            ("name", {"name": "test-private-name-2"}),
            ("inputs", {"inputs": {"project_name": "test-private-project-2"}})]:
        check("rheo_changed_" + name, "rheo-run", dict(SUBMIT, **changes), DEPLOYED,
              error=2, digest=rheo_proof)

    schema = DEPLOYED["schema"]
    partial = dict(DEPLOYED, schema=dict(schema, inputs=dict(
        FIELDS, project_name={"type": "Custom", "required": True})))
    check("partial_review", "rheo-review", SUBMIT, partial, error=2)
    # Even a matching hand-computed receipt cannot approve an unsupported field.
    submit_sha = hashlib.sha256(json.dumps(SUBMIT).encode()).hexdigest()
    check("partial_run", "rheo-run", SUBMIT, partial, error=2,
          digest=proof("rheo-review", submit_sha, partial))
    defaults = dict(FIELDS, copies={"type": "Int", "default": 4})
    for name, changes in [
            ("default", {"schema": dict(schema, inputs=defaults)}),
            ("settings", {"schema": dict(schema, settings={"mode": "test-private-other"})}),
            ("package", {"id": RUN}), ("archived", {"archived": True})]:
        check("rheo_changed_" + name, "rheo-run", SUBMIT, dict(DEPLOYED, **changes),
              error=2, digest=rheo_proof)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--openssl", default="openssl")
    for key in ("jar", "python", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--tutorial", type=Path, help="Optional official RHEO deployment tutorial HTML")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Choose a new output JSON.")
    java, openssl = shutil.which(args.java), shutil.which(args.openssl)
    if not java or not openssl or not args.jar.is_file() or not (
            args.python.is_absolute() and args.python.is_file()):
        parser.error("Supply Java, OpenSSL, the JAR and an absolute SDK Python path.")
    paths = dict(java=Path(java).resolve(), jar=args.jar.resolve(), python=args.python,
                 openssl=Path(openssl).resolve(), verifier=HERE,
                 task_fixture=FIXTURES / "verify_sb_task.py", rheo_fixture=FIXTURES / "verify_sb_rheo.py")
    if args.tutorial:
        paths["tutorial"] = args.tutorial.resolve(strict=True)
    hashes = {k: sha(v) for k, v in paths.items()}
    cases = {}
    report = dict(status="failed", hosted_execution=False, sha256=hashes, cases=cases)
    try:
        with tempfile.TemporaryDirectory(prefix="sb-reviewed-") as tmp:
            run_cases(paths, Path(tmp), cases)
        require(hashes == {k: sha(v) for k, v in paths.items()}, "verification inputs changed")
        report["status"] = "verified"
    except Exception as error:
        # Do not copy exception text containing file paths or submitted inputs into the report.
        report["failure"] = type(error).__name__
        if cases:
            report["last_case"] = next(reversed(cases))
        raise
    finally:
        with args.out.open("x", encoding="utf8", newline="\n") as stream:
            json.dump(report, stream, sort_keys=True, indent=2)
            stream.write("\n")


if __name__ == "__main__":
    main()
