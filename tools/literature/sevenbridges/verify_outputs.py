# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare sb-task outputs on local task exports and a loopback HTTPS Seven Bridges SDK.

Use Python 3.11+, OpenSSL, Java and a separate --python with sevenbridges-python
2.11.2. Optional --projection accepts the public Quickstart outputs object
(with or without its 'outputs' wrapper). Only the task envelope is synthesized
for that check. No account, hosted requests or downloads are needed.
"""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from http.server import ThreadingHTTPServer
from threading import Thread

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "docs/literature/catalog-20261220"))
from verify_sb_task import (APP, DECOY, EXISTING, FAKE_TOKEN, Handler, NAME, PRIVATE_ERROR,
                            READ, TASK, loopback_tls, sha, task)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def reference(outputs):
    """Produce the expected request and table from a known-good output map."""
    ports = {}
    lines = ["port\tindex\trole\tsecondary_index\tclass\tfile_id"]
    for key, value in outputs.items():
        many = isinstance(value, list)
        items = value if many else [value]
        secondary = len(items[0].get("secondaryFiles", []))
        ports[key] = {"type": "File[]", "count": len(items)} if many else {"type": "File"}
        if secondary:
            ports[key]["secondary"] = secondary
        for i, item in enumerate(items, 1):
            linked = item.get("secondaryFiles", [])
            require(len(linked) == secondary, "Inconsistent control grouping")
            for j, entry in enumerate([item, *linked]):
                require(entry["class"] == "File", "Unexpected control class")
                role = "SECONDARY" if j else "PRIMARY"
                lines.append(f"{key}\t{i}\t{role}\t{j}\tFile\t{entry['path']}")
    return dict(EXISTING, ports=ports), ("\n".join(lines) + "\n").encode()


def check(root, tls, cmd, python, name, request, reply, *, expected=None, reads=1):
    directory = root / name
    directory.mkdir()
    src, export = directory / "request.json", directory / "task.json"
    src.write_bytes(json.dumps(request).encode())
    export.write_bytes(json.dumps(reply).encode())
    before = sha(src), sha(export)
    env = {k: v for k, v in os.environ.items() if k.upper() in {
        "PATH", "PATHEXT", "SYSTEMROOT", "WINDIR", "COMSPEC", "LANG", "LC_ALL", "SYSTEMDRIVE"}}
    env.update(HOME=str(directory), USERPROFILE=str(directory), TMPDIR=str(directory),
               TEMP=str(directory), TMP=str(directory), NO_PROXY="127.0.0.1", SB_AUTH_TOKEN=DECOY)
    code = 0 if expected else 2
    result = dict(exit_code=code)
    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as server:
        server.socket = tls.wrap_socket(server.socket, server_side=True)
        server.events = []
        server.replies = {READ: (200, reply)}
        worker = Thread(target=server.serve_forever, args=(0.05,), daemon=True)
        worker.start()
        try:
            modes = dict(offline=["--task", export],
                         sdk=["--python", python, "--test-port", str(server.server_port),
                              "--test-ca", root / "cert.pem"])
            for mode, options in modes.items():
                label = f"{name} {mode}"
                dest = directory / mode
                proc = subprocess.run([*cmd, "--input", src, *options, "--out", dest, "--no-log", "--no-config"],
                                      cwd=directory, env=env, timeout=120, capture_output=True)
                require(proc.returncode == code, f"{label} expected {code}, got {proc.returncode}")
                require(before == (sha(src), sha(export)), label + " changed input")
                require(server.events == ([] if mode == "offline" else [(READ, None, True)] * reads),
                        label + " unexpected API request or authentication")
                result[mode + "_requests"] = len(server.events)
                status = "failed" if code else "completed"
                require(json.loads((dest / "analysis-status.json").read_bytes()) ==
                        dict(status=status, exit_code=code), label + " analysis status")
                streams = [proc.stdout, proc.stderr, *(p.read_bytes() for p in dest.rglob("*") if p.is_file())]
                markers = (DECOY, FAKE_TOKEN, NAME, PRIVATE_ERROR, "private-meta", "unrequested-private")
                require(all(m.encode() not in s for m in markers for s in streams), label + " private data leak")
                require(not any((dest / f).exists() for f in ("task.py", "reply.tmp")), label + " bridge residue")
                table = dest / "outputs.tsv"
                warning = (dest / "WARNINGS.md").read_bytes()
                require(warning.strip(), label + " missing warnings")
                if code:
                    require(not table.exists() and b"FAIL2" in warning and b"FAIL2" in proc.stderr,
                            label + " unexpected result or missing failure warning")
                else:
                    require(table.read_bytes() == expected, label + " unexpected output rows")
                    result.update(ports=len(request["ports"]), primary=expected.count(b"\tPRIMARY\t"),
                                  secondary=expected.count(b"\tSECONDARY\t"), table_sha256=sha(table))
        finally:
            server.shutdown()
            worker.join()
    return result


def verify(root, openssl, java, jar, python, projection):
    tls = loopback_tls(root, openssl)
    command = [java, "-jar", jar, "sb-task", "outputs"]
    cases = {}

    def compare(name, request, reply, **options):
        cases[name] = check(root, tls, command, python, name, request, reply, **options)

    def file(i, *linked):
        item = {"path": f"{i:024x}", "class": "File", "name": "private-meta"}
        if linked:
            item["secondaryFiles"] = [file(j) for j in linked]
        return item

    def snapshot(outputs, **changes):
        return task("COMPLETED", outputs=outputs, **changes)[1]

    values = {"reports": [file(4, 5, 6), file(1, 2, 3)], "counts": file(7)}
    request, table = reference(values)
    reply = snapshot(dict(counts=file(7), ignored=file(8) | {"path": "unrequested-private"},
                          reports=values["reports"]))
    compare("ordered_subset", request, reply, expected=table)
    large = {"many": [file(i) for i in range(1, 513)]}
    big_request, big_table = reference(large)
    compare("large_array", big_request, snapshot(large), expected=big_table)

    for name, changes in [
        ("different_task", dict(id=TASK[:-1] + "b")),
        ("different_project", dict(project="test/other")),
        ("different_revision", dict(app=APP[:-2] + "18")),
        ("draft_with_outputs", dict(status="DRAFT")),
        ("validation_errors", dict(errors={"message": PRIVATE_ERROR})),
        ("batch_parent", dict(batch=True)),
        ("missing_port", dict(outputs={"counts": file(7)})),
        ("null_port", dict(outputs=dict(values, counts=None))),
        ("duplicate_id", dict(outputs=dict(values, reports=[file(1, 2, 3), file(4, 5, 1)]))),
        ("short_array", dict(outputs=dict(values, reports=[file(1, 2, 3)]))),
        ("missing_secondary", dict(outputs=dict(values, reports=[file(4, 5), file(1, 2, 3)]))),
        ("invalid_path", dict(outputs=dict(values, counts=file(7) | {"path": "/private-meta"}))),
    ]:
        compare(name, request, dict(reply, **changes))
    compare("unversioned_app", dict(request, app=APP.rsplit("/", 1)[0]), reply, reads=0)
    compare("bad_count", dict(request, ports={"reports": {"type": "File[]", "count": True}}), reply, reads=0)
    if projection:
        doc = json.loads(projection.read_bytes())
        example = doc.get("outputs", doc)
        control, expected = reference(example)
        require(len(example) == 8 and expected.count(b"\tPRIMARY\t") == 9 and
                expected.count(b"\tSECONDARY\t") == 2, "Check the public Quickstart outputs example")
        compare("quickstart", control, snapshot(example), expected=expected)

    return dict(status="verified", hosted_execution=False, sdk="sevenbridges-python 2.11.2",
                cases=cases, case_count=len(cases), invocations=2 * len(cases),
                sdk_gets=sum(c["sdk_requests"] for c in cases.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--openssl", default="openssl")
    for flag in ("jar", "python", "out", "projection"):
        parser.add_argument("--" + flag, type=Path, required=flag != "projection")
    args = parser.parse_args()
    if args.out.exists():
        parser.exit(2, "FAIL2. Choose a new output directory.\n")
    java, openssl = shutil.which(args.java), shutil.which(args.openssl)
    if not java or not openssl or not args.jar.is_file() or not args.python.is_absolute() or not args.python.is_file():
        parser.exit(3, "SKIP3. Supply Java, OpenSSL, the JAR and an absolute path to the SDK interpreter.\n")
    if args.projection and not args.projection.is_file():
        parser.exit(3, "SKIP3. Supply the Quickstart outputs JSON or omit --projection for synthetic checks only.\n")
    # Preserve the invocation path of the isolated interpreter, which can be a symlink.
    files = [Path(openssl).resolve(), Path(java).resolve(), args.jar.resolve(), args.python]
    inputs = [*files, *([args.projection] if args.projection else [])]
    before = [sha(p) for p in inputs]
    with tempfile.TemporaryDirectory(prefix="sb-outputs-") as directory:
        result = verify(Path(directory), *files, args.projection)
    require(before == [sha(p) for p in inputs], "Verification input changed")
    args.out.mkdir(parents=True)
    with (args.out / "comparison.json").open("x", encoding="utf8", newline="\n") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
