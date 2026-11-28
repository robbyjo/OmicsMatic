#!/usr/bin/env python3
"""Copyright 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later.

Delegate genuine Conda queries; permit only one source-bound explicit setup.
Analysis configurations must set allow_create=false. No result is fabricated.
The caller binds this script, the selected Python and complete manager payload.
"""
from pathlib import Path
import hashlib
import json
import os
import re
import subprocess
import sys
import uuid


def pin(path):
    data = Path(path).read_bytes()
    return {"bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()}


def write(path, value):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(value, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


record = None
code = 2
reason = None
try:
    config = json.loads(Path(os.environ["OMICS_CADD_CONDA_GUARD"]).read_bytes())
    expected_keys = {"schema_version", "manager", "manager_pin", "journal", "allow_create",
                     "allowed_conda_root", "pin_file_pin", "expected_environment"}
    if set(config) != expected_keys or config["schema_version"] != 1 or type(config["allow_create"]) is not bool:
        raise ValueError("Invalid closed CADD Conda guard configuration")
    journal = Path(config["journal"])
    if not journal.is_dir() or journal.resolve() != journal:
        raise ValueError("Require an existing canonical owned journal")
    record = journal / uuid.uuid4().hex
    record.mkdir()
    argv = sys.argv[1:]
    write(record / "REQUEST.json", {"argv": argv, "manager": config["manager"],
                                   "allow_exact_create": config["allow_create"]})
    manager = Path(config["manager"])
    if not manager.is_absolute() or not manager.is_file() or manager.resolve() != manager or pin(manager) != config["manager_pin"]:
        raise ValueError("Original manager entry point is missing or changed")
    if argv and argv[0] == "create":
        if not config["allow_create"]:
            raise PermissionError("Analysis cannot install an environment; complete the exact permitted setup separately")
        # Reject alternate --prefix=, extra packages, clone/name flags and any other mutation options.
        options = {}
        index = 1
        while index < len(argv):
            key = argv[index]
            if key not in {"--quiet", "--yes", "--no-default-packages", "--file", "--prefix"} or key in options:
                raise ValueError("Unexpected or repeated explicit-create argument")
            if key in {"--file", "--prefix"}:
                index += 1
                if index >= len(argv):
                    raise ValueError("Missing explicit-create argument value")
                options[key] = argv[index]
            else:
                options[key] = True
            index += 1
        if not {"--yes", "--no-default-packages", "--file", "--prefix"}.issubset(options):
            raise ValueError("Original complete explicit-create flags are missing")
        source = Path(options["--file"])
        target = Path(options["--prefix"])
        if not source.name.endswith(".pin.txt") or source.resolve() != source or pin(source) != config["pin_file_pin"]:
            raise ValueError("Changed or unpinned explicit environment specification")
        if (not target.is_absolute() or target.parent != Path(config["allowed_conda_root"])
                or re.fullmatch(r"[0-9a-f]{32}_?", target.name) is None
                or target != Path(config["expected_environment"])):
            raise ValueError("Create prefix differs from the exact declared source environment")
    elif argv and argv[0] in {"--version", "info", "list"}:
        pass
    elif argv[:2] == ["env", "list"]:
        pass
    elif argv and argv[0] == "config" and all(
            value in {"--get", "--show", "--show-sources", "--json"} or not value.startswith("-")
            for value in argv[1:]):
        pass
    else:
        raise PermissionError("YAML fallback or undeclared manager mutation blocked; restore the exact permitted setup")
    child = subprocess.Popen([str(manager), *argv], stdin=sys.stdin, stdout=sys.stdout, stderr=sys.stderr)
    write(record / "PROCESS.json", {"pid": child.pid})
    code = child.wait()
except PermissionError as error:
    code, reason = 3, str(error)
except Exception as error:
    code, reason = 2, str(error)
if reason:
    print(("SKIP3_DEPENDENT_ANALYSIS_SKIPPED: " if code == 3 else "FAIL2_NO_COMPLETE_RESULT: ") + reason,
          file=sys.stderr)
if record is not None:
    write(record / "RESULT.json", {"exit_code": code, "blocked": reason is not None, "cause": reason})
raise SystemExit(code)
