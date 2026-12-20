# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the packaged Seven Bridges Python adapter using synthetic requests on loopback.

Requires OpenSSL, Python 3.11+, Java, the OmicsMatic JAR and an isolated interpreter with
sevenbridges-python 2.11.2. No user profile, platform token or hosted task is used.
"""
import argparse
import hashlib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import shutil
import ssl
import subprocess
import tempfile
from threading import Thread


PROJECT = "test/study"
APP = "admin/sbg-public-data/functional-equivalence-wgs-cwl1-0/17"
TASK = "12cbe17b-0efe-44ef-a130-9ff3fa72643a"
NAME = "private-example"
FILE = "5f12345678000000abcd0123"
FAKE_TOKEN = "omicsmatic-loopback"
DECOY = "ignored-synthetic-credential"
PRIVATE_ERROR = "synthetic-private-error"
DRAFT = dict(project=PROJECT, app=APP, name=NAME, inputs={
    "cram": {"class": "File", "path": FILE},
    "indexes": [{"class": "File", "path": "5f12345678000000abcd0124"}],
    "labels": ["first", "second"],
    "check": True,
    "threads": 2,
})
EXISTING = dict(project=PROJECT, app=APP, task=TASK)
CREATE = ("POST", "/v2/tasks")
READ = ("GET", "/v2/tasks/" + TASK)
START = ("POST", READ[1] + "/actions/run?batch=False")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def respond(self):
        key = (self.command, self.path.partition("?")[0] if self.command == "GET" else self.path)
        raw = self.rfile.read(int(self.headers.get("Content-Length", "0")))
        try:
            body = json.loads(raw) if raw else None
        except (ValueError, UnicodeError):
            body = "invalid"
        auth = self.headers.get_all("X-SBG-Auth-Token") == [FAKE_TOKEN]
        auth = auth and "Authorization" not in self.headers and "Cookie" not in self.headers
        self.server.events.append((key, body, auth))
        code, payload = self.server.replies.get(key, (400, {"message": PRIVATE_ERROR}))
        data = json.dumps(payload).encode()
        self.send_response(code)
        if code == 307:
            # Staying on loopback also lets us detect an unexpected follow-up request.
            self.send_header("Location", "/unexpected-redirect")
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    do_GET = do_POST = do_DELETE = do_PUT = do_PATCH = respond


def task(status, **changes):
    obj = dict(id=TASK, project=PROJECT, app=APP, name=NAME, status=status, errors={})
    obj.update(changes)
    return 200, obj


def loopback_tls(root, openssl):
    # A one-day certificate restricted to the test IP, trusted only for this test.
    cert, key = root / "cert.pem", root / "key.pem"
    subprocess.run([openssl, "req", "-x509", "-newkey", "rsa:2048", "-nodes",
                    "-subj", "/CN=127.0.0.1", "-keyout", key, "-out", cert, "-days", "1",
                    "-addext", "subjectAltName=IP:127.0.0.1"], cwd=root, check=True,
                   capture_output=True, timeout=90)
    tls = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
    tls.load_cert_chain(cert, key)
    return tls


def verify(root, tls, command, python, name, action, replies, *, code=2, state=None,
           data=None, approved=True):
    case = root / name
    case.mkdir()
    src, output = case / "input.json", case / "result"
    if data is None:
        data = DRAFT if action == "draft" else EXISTING
    encoded = data if isinstance(data, bytes) else json.dumps(data).encode()
    src.write_bytes(encoded)
    env = {key: value for key, value in os.environ.items()
           if key.upper() in {"PATH", "PATHEXT", "SYSTEMROOT", "WINDIR", "COMSPEC",
                              "LANG", "LC_ALL", "SYSTEMDRIVE"}}
    env.update(SB_AUTH_TOKEN=DECOY, HOME=str(case), USERPROFILE=str(case),
               TMPDIR=str(case), TEMP=str(case), TMP=str(case), NO_PROXY="127.0.0.1")
    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as server:
        server.socket = tls.wrap_socket(server.socket, server_side=True)
        server.events = []
        server.replies = replies
        worker = Thread(target=server.serve_forever, args=(0.05,), daemon=True)
        worker.start()
        try:
            args = [*command, action, "--python", python, "--input", src, "--out", output,
                    "--test-port", str(server.server_port), "--test-ca", root / "cert.pem",
                    "--no-log", "--no-config"]
            if approved and action != "status":
                args += ["--allow", "create-draft" if action == "draft" else "start-task"]
            proc = subprocess.run(args, capture_output=True, cwd=case, env=env, timeout=120)
        finally:
            server.shutdown()
            worker.join()
    assert proc.returncode == code, (name, "expected exit", code, "got", proc.returncode)
    assert src.read_bytes() == encoded, (name, "input changed")
    assert [event[0] for event in server.events] == list(replies), (name, "wrong request count, verb, query or order")
    for key, body, auth in server.events:
        assert auth, (name, "unexpected authentication")
        if key == CREATE:
            assert body == dict(DRAFT, description=None), (name, "draft request body")
        else:
            assert body is None, (name, "unexpected request body")
    status = {0: "completed", 2: "failed", 3: "skipped"}[code]
    info = json.loads((output / "analysis-status.json").read_bytes())
    assert (info["status"], info["exit_code"]) == (status, code), (name, "analysis status")
    note = (output / "WARNINGS.md").read_bytes()
    assert note.strip(), (name, "empty warnings")
    for stream in (proc.stdout, proc.stderr, *(p.read_bytes() for p in output.rglob("*") if p.is_file())):
        for marker in (DECOY, FAKE_TOKEN, NAME, FILE, PRIVATE_ERROR):
            assert marker.encode() not in stream, (name, "private data in output")
    table = output / "task.tsv"
    result = dict(status=status, exit_code=code, wire_count=len(server.events))
    if code:
        assert not table.exists(), (name, "unexpected task table")
        assert (b"FAIL2" if code == 2 else b"SKIP3") in note, (name, "missing warning")
    else:
        assert table.read_text(encoding="utf8").splitlines() == [
            "action\tproject\tapp\ttask\tstatus", "\t".join([action, PROJECT, APP, TASK, state])
        ], (name, "task details")
        if state in ("CREATING", "ABORTING"):
            assert b"Do not repeat the start request" in note, (name, "missing transition warning")
        result.update(task_status=state, task_sha256=sha(table))
    return result


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--openssl", default="openssl")
    for key in ("jar", "python", "out"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a new output JSON.")
    java = shutil.which(args.java)
    openssl = shutil.which(args.openssl)
    if not openssl:
        raise SystemExit("Supply OpenSSL with --openssl to create the temporary loopback certificate.")
    if not java or not args.python.is_absolute() or not args.python.is_file():
        raise SystemExit("Supply Java and the absolute path to the SDK environment's Python executable.")
    # Keep the venv Python's invocation path even when it is a symlink.
    paths = dict(java=Path(java).resolve(), jar=args.jar.resolve(strict=True),
                 python=args.python, verifier=Path(__file__), openssl=Path(openssl).resolve())
    hashes = {key + "_sha256": sha(path) for key, path in paths.items()}
    command = [paths["java"], "-jar", paths["jar"], "sb-task"]
    cases = {}
    with tempfile.TemporaryDirectory(prefix="sb-task-") as tmp:
        root = Path(tmp)
        tls = loopback_tls(root, paths["openssl"])

        def check(name, action, replies, *, python=paths["python"], **options):
            cases[name] = verify(root, tls, command, python, name, action, replies, **options)

        check("draft", "draft", {CREATE: task("DRAFT")}, code=0, state="DRAFT")
        check("start", "start", {READ: task("DRAFT"), START: task("QUEUED")}, code=0, state="QUEUED")
        check("status", "status", {READ: task("COMPLETED")}, code=0, state="COMPLETED")
        check("start_creating", "start", {READ: task("DRAFT"), START: task("CREATING")},
              code=0, state="CREATING")
        for state in ("CREATING", "ABORTING"):
            check("status_" + state.lower(), "status", {READ: task(state)}, code=0, state=state)
            check("already_" + state.lower(), "start", {READ: task(state)})
        check("unknown_state", "status", {READ: task("UNKNOWN")})
        check("missing_python", "status", {}, code=3, python=root / "absent")
        check("no_create_approval", "draft", {}, approved=False)
        check("no_start_approval", "start", {}, approved=False)
        check("invalid_json", "draft", {}, data=b'{"project":')
        check("missing_revision", "draft", {}, data=dict(DRAFT, app=APP.rsplit("/", 1)[0]))
        check("wrong_project", "start", {READ: task("DRAFT", project="test/other")})
        check("wrong_app", "start", {READ: task("DRAFT", app=APP[:-2] + "18")})
        check("wrong_task", "start", {READ: task("DRAFT", id=TASK[:-1] + "b")})
        check("draft_errors", "start", {READ: task("DRAFT", errors={"message": PRIVATE_ERROR})})
        check("already_running", "start", {READ: task("RUNNING")})
        for name, code in (("unauthorized", 401), ("unavailable", 503), ("redirect", 307)):
            check(name, "draft", {CREATE: (code, {"message": PRIVATE_ERROR, "code": code})})
    assert hashes == {key + "_sha256": sha(path) for key, path in paths.items()}, "Verification input changed"
    report = dict(status="verified", method="Local HTTPS task API with synthetic credentials and inputs",
                  hosted_execution=False, cases=cases, **hashes)
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
