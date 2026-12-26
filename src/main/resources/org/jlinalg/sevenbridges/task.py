# SPDX-License-Identifier: GPL-3.0-or-later
"""One Seven Bridges task or RHEO API operation. No config lookup, automatic retries or file transfer."""
from decimal import Decimal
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


RHEO = {"rheo-review", "rheo-check", "rheo-run", "rheo-status", "rheo-state"}
RUN_STATES = {"CREATED", "RUNNING", "ABORTED", "FINISHED", "FAILED", "QUEUED_FOR_EXECUTION",
              "SENT_TO_EXECUTION", "QUEUED_FOR_TERMINATION"}


def validate_automation(doc, action):
    json_limits(doc)
    required = {"automation", "package", "version"}
    if action in ("rheo-run", "rheo-review"):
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


def json_limits(value, depth=1):
    """Apply the standalone Java reader's numeric and nesting bounds to RHEO JSON."""
    require(depth <= 80, "INPUT")
    if type(value) is int:
        require(-(2**63) <= value < 2**63, "INPUT")
    elif type(value) is float:
        require(math.isfinite(value), "INPUT")
    elif isinstance(value, (list, dict)):
        for item in value.values() if isinstance(value, dict) else value:
            json_limits(item, depth+1)


def volume(value):
    slug, sep, path = value.partition(":")
    if not sep or not re.fullmatch(f"{ID}/{ID}", slug):
        return False
    if "\\" in path or re.search(r"[\x00-\x1f\x7f-\x9f]", path):
        return False
    return all(part.strip() and part not in (".", "..") for part in path.split("/"))


def typed(kind, value):
    """True for checked types, False for partial coverage, Stop for invalid values."""
    if not isinstance(kind, str):
        return False
    many = kind == "List" or (kind.startswith("List[") and kind.endswith("]"))
    if many:
        require(isinstance(value, list), "SCHEMA")
        if kind == "List":
            return False
        name = kind[5:-1]
        kind = {"int": "Int", "float": "Float", "bool": "Bool", "str": "String"}.get(name, name)
    if kind not in ("String", "Bool", "Boolean", "Int", "Float", "File", "Folder",
                    "Project", "VolumeFile", "VolumeFolder"):
        return False
    for item in value if many else (value,):
        if kind == "String":
            valid = isinstance(item, str)
        elif kind in ("Bool", "Boolean"):
            valid = type(item) is bool
        elif kind == "Int":
            valid = type(item) is int
        elif kind == "Float":
            valid = type(item) in (float, int) and math.isfinite(item)
        elif kind in ("File", "Folder"):
            valid = isinstance(item, str) and re.fullmatch(ID, item)
        elif kind == "Project":
            valid = isinstance(item, str) and re.fullmatch(f"{ID}/{ID}", item)
        else:
            valid = isinstance(item, str) and volume(item)
        require(valid, "SCHEMA")
    return True


def check_schema(package, inputs):
    """Check effective inputs without changing the request sent to the client."""
    schema = package.get("schema")
    require(isinstance(schema, dict), "SCHEMA")
    fields = schema.get("inputs")
    require(isinstance(fields, dict) and inputs.keys() <= fields.keys(), "SCHEMA")
    partial = False
    for key, field in fields.items():
        require(isinstance(field, dict), "SCHEMA")
        required = field.get("required", False)
        require(type(required) is bool, "SCHEMA")
        value = inputs.get(key, field.get("default"))
        if value is None:
            require(not required, "SCHEMA")
            continue
        if key not in inputs:
            # package -> schema -> inputs -> field -> default
            json_limits(value, 5)
            check_inputs({key: value})
        if not typed(field.get("type"), value):
            partial = True
    return partial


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


def canonical(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=True, separators=(",", ":"), allow_nan=False)


def reviewed_number(literal):
    # Fail closed when the SDK's normal JSON decoder could merge distinct decimal values.
    x = float(literal)
    require(math.isfinite(x) and Decimal(literal) == Decimal(str(x)), "PRECISION")
    return x


def reviewed_json(content):
    value = json.loads(content.decode("utf8"), object_pairs_hook=unique, parse_float=reviewed_number,
                       parse_constant=reject_number)
    require(isinstance(value, dict), "REVIEW")
    json_limits(value)
    return value


def reject_number(_):
    raise Stop("PRECISION")


class Review:
    """Bind an explicit request to the one pre-submit GET. Never emit the body or its inputs."""

    def __init__(self, action, endpoint, request_sha, approved):
        self.kind = "rheo-review" if action in RHEO else "review"
        self.endpoint = endpoint
        self.request_sha = request_sha
        self.approved = approved
        self.details = None

    def capture(self, response, **kwargs):
        if response.request.method == "GET":
            require(self.details is None and response.status_code == 200
                    and len(response.content) <= 32 * 1024 * 1024, "REVIEW")
            self.details = reviewed_json(response.content)

    def confirm(self, doc, parsed):
        raw = self.details
        require(raw is not None and canonical(raw) == canonical(parsed), "REVIEW")
        if self.kind == "review":
            require(raw.get("batch") is False and raw.get("errors") in (None, {}, [])
                    and raw.get("status") == "DRAFT", "DRAFT")
            require(raw.get("name") == doc["name"] and canonical(raw.get("inputs")) == canonical(doc["inputs"]),
                    "INPUTS")
        material = ["omicsmatic-sb-review-v1", self.endpoint, self.kind, self.request_sha, raw]
        digest = hashlib.sha256(canonical(material).encode("ascii")).hexdigest()
        if self.approved:
            require(digest == self.approved, "STALE")
        else:
            print("\t".join([self.kind, self.endpoint, self.request_sha, digest]))


def automation(api, action, doc, review):
    # Binding to a package UUID alone is insufficient. Check the parent and the version as well.
    package = api.automations.get_package(package=doc["package"])._data.data
    require(package.get("id") == doc["package"] and package.get("automation") == doc["automation"]
            and package.get("version") == doc["version"], "PACKAGE")
    require(type(package.get("archived")) is bool, "PACKAGE")
    if action in ("rheo-check", "rheo-run", "rheo-review"):
        require(not package["archived"], "ARCHIVED")
    partial = "inputs" in doc and check_schema(package, doc["inputs"])
    if review:
        require(not partial, "PARTIAL")
        review.confirm(doc, package)
        if action == "rheo-review":
            return
    identifier, status, digest = "-", "PARTIAL" if partial else "READY", "-"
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
    fields = [action, doc["automation"], doc["package"], doc["version"], identifier, status, digest]
    if partial and action == "rheo-run":
        fields.append("PARTIAL")
    print("\t".join(fields))


def validate(doc, action, reviewed=False):
    require(isinstance(doc, dict), "INPUT")
    if action in RHEO:
        return validate_automation(doc, action)
    required = {"project", "app", "name", "inputs"} if action == "draft" else {"project", "app", "task"}
    if reviewed:
        required.update(("name", "inputs"))
    if action == "outputs":
        required.add("ports")
        require(isinstance(doc.get("ports"), dict) and doc["ports"], "INPUT")
    require(doc.keys() == required, "INPUT")
    require(re.fullmatch(f"{ID}/{ID}", doc["project"]), "PROJECT")
    require(re.fullmatch(f"{ID}/{ID}/{ID}/(?:0|[1-9][0-9]*)", doc["app"]), "APP")
    if action == "draft" or reviewed:
        require(isinstance(doc["name"], str) and doc["name"].strip()
                and doc["name"].isprintable() and isinstance(doc["inputs"], dict), "INPUT")
        check_inputs(doc["inputs"])
    if action != "draft":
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


def check_response(response, **kwargs):
    # Reject ambiguous JSON before the SDK can silently collapse duplicate keys.
    if response.status_code == 200:
        require(len(response.content) <= 32 * 1024 * 1024, "OUTPUTS")
        json.loads(response.content.decode("utf8"), object_pairs_hook=unique)


def output_file(value, companion=False):
    require(isinstance(value, dict) and value.get("class") == "File", "OUTPUTS")
    path, links = value.get("path"), value.get("secondaryFiles", [])
    require(isinstance(path, str) and re.fullmatch(ID, path), "OUTPUTS")
    require(isinstance(links, list) and not (companion and links), "OUTPUTS")
    result = {"class": "File", "path": path}
    if links:
        result["secondaryFiles"] = [output_file(item, True) for item in links]
    return result


def task_outputs(data, doc):
    # Only project the already identified response. No lazy SDK lookups or metadata dumps.
    require(data.get("status") == "COMPLETED" and data.get("batch", False) is False
            and data.get("errors") in (None, {}, []), "OUTPUTS")
    values = data.get("outputs")
    require(isinstance(values, dict), "OUTPUTS")
    selected = {}
    for name in doc["ports"]:
        value = values.get(name)
        selected[name] = [output_file(x) for x in value] if isinstance(value, list) else output_file(value)
    detail = {key: data[key] for key in ("project", "app", "id", "status")}
    print(json.dumps(dict(detail, outputs=selected, ignored=len(values) - len(selected)), separators=(",", ":")))


def main(args):
    action, source, expected, port, ca, approved = args
    reviewing = action in ("review", "rheo-review") or bool(approved)
    if approved:
        require(action in ("start", "rheo-run") and re.fullmatch(r"[0-9a-f]{64}", approved), "REVIEW")
    require(action in ("draft", "review", "start", "status", "outputs") or action in RHEO, "INPUT")
    try:
        content = Path(source).read_bytes()
        require(hashlib.sha256(content).hexdigest() == expected, "CHANGED")
        doc = reviewed_json(content) if reviewing else json.loads(content.decode("utf8"), object_pairs_hook=unique)
        validate(doc, action, reviewing)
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
        review = None
        if reviewing:
            review = Review(action, "loopback" if port else "eu", expected, approved)
            session.hooks["response"].append(review.capture)
        elif action in ("start", "rheo-run"):
            session.hooks["response"].append(check_response)
        if action in RHEO:
            return automation(api, action, doc, review)
        if action == "draft":
            task = api.tasks.create(project=doc["project"], app=doc["app"], name=doc["name"],
                                    inputs=doc["inputs"], run=False)
            identifier, state, errors = snapshot(task, doc)
            require(state == "DRAFT", "STATE")
        else:
            if action == "outputs":
                session.hooks["response"].append(check_response)
            task = api.tasks.get(id=doc["task"])
            identifier, state, errors = snapshot(task, doc)
            if action == "outputs":
                return task_outputs(task._data.data, doc)
            if review:
                review.confirm(doc, task._data.data)
                if action == "review":
                    return
            if action == "start":
                require(state == "DRAFT" and not errors and task._data.data.get("batch", False) is False, "DRAFT")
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
