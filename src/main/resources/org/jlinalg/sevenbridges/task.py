# SPDX-License-Identifier: GPL-3.0-or-later
"""One Seven Bridges task or RHEO API operation. No config lookup, automatic retries or file transfer."""
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
import logging
import math
import os
from pathlib import Path
import re
import sys
import uuid

CLIENT = "2.11.2"
ID = r"[A-Za-z0-9_][A-Za-z0-9._-]*"
STATES = {"DRAFT", "CREATING", "QUEUED", "RUNNING", "COMPLETED", "ABORTING", "ABORTED", "FAILED"}


class Stop(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Stop(reason)


def unique(pairs):
    data = dict(pairs)
    require(len(pairs) == len(data), "INPUT")
    return data


def check_inputs(obj):
    if isinstance(obj, dict):
        if obj.get("class") in ("File", "Folder"):
            require(isinstance(obj.get("path"), str) and re.fullmatch(ID, obj["path"]), "FILE")
        for key, value in obj.items():
            key_id = re.sub(r"[^a-z0-9]", "", key.lower())
            require(key_id not in {"sbauthtoken", "authtoken", "xsbgauthtoken", "authorization",
                                   "token", "secretsettings", "password", "accesstoken", "apikey"}, "INPUT")
            check_inputs(value)
    elif isinstance(obj, list):
        for value in obj:
            check_inputs(value)
    elif isinstance(obj, float):
        require(math.isfinite(obj), "INPUT")


def task_id(value):
    return isinstance(value, str) and str(uuid.UUID(value)) == value


RHEO = {"rheo-check", "rheo-run", "rheo-status", "rheo-state"}
RUN_STATES = {"CREATED", "RUNNING", "ABORTED", "FINISHED", "FAILED", "QUEUED_FOR_EXECUTION",
              "SENT_TO_EXECUTION", "QUEUED_FOR_TERMINATION"}


def validate_automation(doc, action):
    required = {"automation", "package", "version"}
    if action == "rheo-run":
        required.update(("name", "inputs"))
        if "memory_limit" in doc:
            required.add("memory_limit")
            require(type(doc["memory_limit"]) is int and 1 <= doc["memory_limit"] <= 4000, "MEMORY")
        require(isinstance(doc.get("name"), str) and doc["name"].strip() and doc["name"].isprintable()
                and isinstance(doc.get("inputs"), dict), "INPUT")
        check_inputs(doc["inputs"])
    elif action == "rheo-check":
        if "inputs" in doc:
            required.add("inputs")
            require(isinstance(doc["inputs"], dict), "INPUT")
            check_inputs(doc["inputs"])
    else:
        required.add("run")
        require(task_id(doc.get("run")), "INPUT")
    require(doc.keys() == required and task_id(doc["automation"]) and task_id(doc["package"]), "INPUT")
    require(isinstance(doc["version"], str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._+-]{0,127}",
                                                          doc["version"]), "INPUT")


def check_schema(package, inputs):
    """Check effective inputs without changing the request sent to the client."""
    schema = package.get("schema")
    require(isinstance(schema, dict), "SCHEMA")
    fields = schema.get("inputs")
    require(isinstance(fields, dict) and inputs.keys() <= fields.keys(), "SCHEMA")
    for key, field in fields.items():
        require(isinstance(field, dict), "SCHEMA")
        required = field.get("required", False)
        require(type(required) is bool, "SCHEMA")
        value = inputs.get(key, field.get("default"))
        if value is None:
            require(not required, "SCHEMA")
            continue
        kind = field.get("type")
        if kind == "String":
            require(isinstance(value, str), "SCHEMA")
        elif kind in ("Bool", "Boolean"):
            require(type(value) is bool, "SCHEMA")
        elif kind == "Int":
            require(type(value) is int, "SCHEMA")
        elif kind == "Float":
            require(type(value) in (float, int) and math.isfinite(value), "SCHEMA")


def state_digest(value):
    # The client may return an object or a JSON-encoded state string. Never save step data or logs.
    if isinstance(value, str):
        try:
            value = json.loads(value, object_pairs_hook=unique)
        except ValueError:
            raise Stop("STATE") from None
    require(isinstance(value, dict), "STATE")
    canonical = json.dumps(value, sort_keys=True, ensure_ascii=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(canonical.encode("ascii")).hexdigest()


def automation(api, action, doc):
    # Binding to a package UUID alone is insufficient. Check the parent and the version as well.
    package = api.automations.get_package(package=doc["package"])._data.data
    require(package.get("id") == doc["package"] and package.get("automation") == doc["automation"]
            and package.get("version") == doc["version"], "PACKAGE")
    require(type(package.get("archived")) is bool, "PACKAGE")
    if action in ("rheo-check", "rheo-run"):
        require(not package["archived"], "ARCHIVED")
    if "inputs" in doc:
        check_schema(package, doc["inputs"])
    identifier, status, digest = "-", "READY", "-"
    if action != "rheo-check":
        if action == "rheo-run":
            run = api.automation_runs.create(package=doc["package"], inputs=doc["inputs"],
                                             name=doc["name"], memory_limit=doc.get("memory_limit"))
        else:
            run = api.automation_runs.get(id=doc["run"])
        data = run._data.data
        # Use only the returned fields. Never follow an ID or URL supplied by an unverified response.
        parent, code = data.get("automation"), data.get("package")
        if isinstance(parent, str):
            parent = {"id": parent}
        if isinstance(code, str):
            code = {"id": code}
        require(isinstance(parent, dict) and parent.get("id") == doc["automation"]
                and isinstance(code, dict) and code.get("id") == doc["package"]
                and code.get("version", doc["version"]) == doc["version"]
                and code.get("automation", doc["automation"]) == doc["automation"], "RUN")
        identifier = data.get("id")
        require(task_id(identifier) and identifier == doc.get("run", identifier), "RUN")
        status = data.get("status")
        require(status in RUN_STATES, "STATE")
        if action == "rheo-state":
            digest = state_digest(run.get_state())
    print("\t".join((action, doc["automation"], doc["package"], doc["version"], identifier, status, digest)))


def validate(doc, action):
    require(isinstance(doc, dict), "INPUT")
    if action in RHEO:
        return validate_automation(doc, action)
    required = {"project", "app", "name", "inputs"} if action == "draft" else {"project", "app", "task"}
    require(doc.keys() == required, "INPUT")
    require(re.fullmatch(f"{ID}/{ID}", doc["project"]), "PROJECT")
    require(re.fullmatch(f"{ID}/{ID}/{ID}/(?:0|[1-9][0-9]*)", doc["app"]), "APP")
    if action == "draft":
        require(isinstance(doc["name"], str) and doc["name"].strip()
                and doc["name"].isprintable() and isinstance(doc["inputs"], dict), "INPUT")
        check_inputs(doc["inputs"])
    else:
        require(task_id(doc["task"]), "TASK")


def snapshot(task, doc):
    # Inspect only the response. Don't trigger lazy lookups while validating task identity.
    data = task._data.data
    require(data.get("project") == doc["project"] and data.get("app") == doc["app"], "MISMATCH")
    identifier = data.get("id")
    require(task_id(identifier) and identifier == doc.get("task", identifier), "MISMATCH")
    state = data.get("status")
    require(state in STATES, "STATE")
    return identifier, state, bool(data.get("errors"))


def main(args):
    action, source, expected, port, ca = args
    require(action in ("draft", "start", "status") or action in RHEO, "INPUT")
    try:
        content = Path(source).read_bytes()
        require(hashlib.sha256(content).hexdigest() == expected, "CHANGED")
        doc = json.loads(content.decode("utf8"), object_pairs_hook=unique)
        validate(doc, action)
    except Stop:
        raise
    except Exception:
        raise Stop("INPUT") from None

    try:
        require(version("sevenbridges-python") == CLIENT, "VERSION")
        from sevenbridges import Api
        from requests.adapters import HTTPAdapter
    except (ImportError, PackageNotFoundError):
        raise Stop("INSTALL") from None
    if port:
        require(port.isdecimal() and 1024 <= int(port) <= 65535 and ca, "PORT")
        endpoint = "https://127.0.0.1:" + port + "/v2"
        token = "omicsmatic-loopback"
    else:
        require(not ca, "PORT")
        endpoint = "https://eu-api.sbgenomics.com/v2"
        token = os.environ.get("SB_AUTH_TOKEN")
        require(token and token.strip(), "TOKEN")

    api = Api(url=endpoint, token=token, timeout=30)
    # A redirect could disclose the custom authentication header. A repeated POST
    # could create or start a task twice. Disable both the SDK and transport retries.
    api.error_handlers.clear()
    with api.session as session:
        session.trust_env = False
        session.max_redirects = 0
        session.mount("https://", HTTPAdapter(max_retries=0))
        if port:
            session.verify = ca
        if action in RHEO:
            return automation(api, action, doc)
        if action == "draft":
            task = api.tasks.create(project=doc["project"], app=doc["app"], name=doc["name"],
                                    inputs=doc["inputs"], run=False)
            identifier, state, errors = snapshot(task, doc)
            require(state == "DRAFT", "STATE")
        else:
            task = api.tasks.get(id=doc["task"])
            identifier, state, errors = snapshot(task, doc)
            if action == "start":
                require(state == "DRAFT" and not errors, "DRAFT")
                started = task.run(batch=False)
                identifier, state, errors = snapshot(started, doc)
                require(state in {"CREATING", "QUEUED", "RUNNING", "COMPLETED"}, "STATE")
        print("\t".join((action, doc["project"], doc["app"], identifier, state,
                         "errors" if errors else "ok")))


if __name__ == "__main__":
    logging.disable(logging.CRITICAL)
    try:
        main(sys.argv[1:])
    except Stop as exc:
        print(str(exc))
        sys.exit(3 if str(exc) in {"TOKEN", "INSTALL", "VERSION"} else 2)
    except Exception:
        # Never echo server messages, task inputs, response bodies, headers or credentials.
        print("SERVICE")
        sys.exit(2)
