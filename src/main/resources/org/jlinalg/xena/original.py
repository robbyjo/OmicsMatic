# SPDX-License-Identifier: GPL-3.0-or-later
"""Read-only calls to the official xenaPython 1.0.14 client."""
import gzip
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import socket
import sys
import urllib.error
from datetime import datetime, timezone


class Unavailable(Exception):
    pass


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def text_id(value):
    check(isinstance(value, str) and value.strip() and not any(
        ord(c) < 32 or c in ('"', '\\') for c in value),
        "Expected nonempty Xena identifiers without quotes, backslashes or control characters")
    return value


def ids(values, label):
    check(isinstance(values, list), "Unexpected " + label + " response type")
    for item in values:
        text_id(item)
    check(len(set(values)) == len(values), "Repeated " + label + " identifiers")
    return values


def json_file(name, obj):
    Path(name).write_text(json.dumps(obj, ensure_ascii=False, allow_nan=False, indent=2) + "\n", encoding="utf8")


def write_table(name, header, rows):
    def line(out, fields):
        fields = [str(v) for v in fields]
        check(all(not any(c in v for c in "\r\n\t") for v in fields),
              "A returned label contains a tab or line break. Use the original response JSON to inspect it")
        out.write("\t".join(fields) + "\n")
    with Path(name).open("w", encoding="utf8", newline="\n") as out:
        line(out, header)
        for row in rows:
            line(out, row)


class Responses:
    def __init__(self, hub, replay):
        self.hub = hub
        self.records = {}
        self.used = set()
        self.replay = replay
        if replay:
            cache = Path(replay) / "responses.json.gz"
            receipt = Path(replay) / "responses.sha256"
            if not cache.is_file() or not receipt.is_file():
                raise Unavailable("Restore responses.json.gz and responses.sha256 from a completed fetch-original run")
            payload = cache.read_bytes()
            check(sha(payload) == receipt.read_text().strip(), "Saved Xena response archive checksum differs")
            body = json.loads(gzip.decompress(payload))
            check(body.get("version") == "1.0.14" and body.get("hub") == hub, "Saved Xena hub or client edition differs")
            self.records = body["requests"]

    def post(self, stock, host, term):
        check(host == self.hub, "Xena host changed during collection")
        key = sha(term.encode("utf8"))
        if key not in self.records:
            if self.replay:
                raise Unavailable("This snapshot lacks a requested source query. Restore the matching selection or fetch a new live snapshot")
            raw = stock(host, term)
            self.records[key] = {"utc": datetime.now(timezone.utc).isoformat(), "query": term,
                                 "response_sha256": sha(raw.encode("utf8")), "response": raw}
        item = self.records[key]
        check(item["query"] == term and sha(item["response"].encode("utf8")) == item["response_sha256"],
              "Saved Xena response or query failed hash verification")
        self.used.add(key)
        return item["response"]

    def save(self):
        body = {"version": "1.0.14", "hub": self.hub, "requests": {k: self.records[k] for k in sorted(self.used)}}
        data = gzip.compress(json.dumps(body, ensure_ascii=False, separators=(",", ":")).encode("utf8"), mtime=0)
        Path("responses.json.gz").write_bytes(data)
        Path("responses.sha256").write_text(sha(data) + "\n", encoding="ascii")


def metadata(x, hub, dataset, stem):
    rows = x.dataset_metadata(hub, dataset)
    if not rows:
        raise Unavailable("The selected Xena hub does not list " + dataset + ". Check the exact dataset and hub")
    check(len(rows) == 1 and rows[0]["name"] == dataset, "Unexpected dataset metadata for " + dataset)
    info = json.loads(rows[0]["text"])
    check(isinstance(info, dict), "Expected Xena dataset metadata object")
    json_file(stem+"-metadata.json", info)
    return info


def fetch_values(x, hub, dataset, samples, fields):
    # Separate batches keep the stock POST payload manageable on cohort-wide selections.
    data = [[] for _ in fields]
    for j in range(0, len(fields), 64):
        selected = fields[j:j+64]
        for i in range(0, len(samples), 1000):
            batch = samples[i:i+1000]
            values = x.dataset_fetch(hub, dataset, batch, selected)
            check(isinstance(values,list) and len(values) == len(selected) and
                  all(isinstance(row,list) and len(row) == len(batch) for row in values),
                  "Returned matrix shape differs from the requested exact sample and field axes")
            for k, row in enumerate(values):
                data[j+k].extend(row)
    return data


def field_check(x, hub, dataset, names):
    available = set(ids(x.dataset_field(hub, dataset), "field"))
    missing = [n for n in names if n not in available]
    check(not missing, "Fields absent from " + dataset + ": " + ", ".join(missing[:12]) +
          ". Use exact source field names; gene/probe mapping is dataset-specific")


def number(v):
    if v is None or v == "NaN" or (isinstance(v,float) and math.isnan(v)):
        return None
    check(type(v) in (int,float) and math.isfinite(v), "Expected a finite numeric Xena value or its missing sentinel")
    return v


def run(o):
    if o.get("python-library"):
        lib = Path(o["python-library"])
        if not lib.is_dir():
            raise Unavailable("Restore the xenaPython library or set --python-library")
        sys.path.insert(0,str(lib))
    try:
        import xenaPython as x
        version = importlib.metadata.version("xenaPython")
    except (ImportError, importlib.metadata.PackageNotFoundError) as e:
        raise Unavailable("Install xenaPython 1.0.14 for the supplied Python, or give its --python-library") from e
    if version != "1.0.14":
        raise Unavailable("Install xenaPython 1.0.14; the selected library reports " + version)
    hub = o["hub"].rstrip("/")
    check(hub in x.PUBLIC_HUBS.values(), "Choose an official public HTTPS hub listed in xenaPython.PUBLIC_HUBS")
    em = text_id(o["expression-dataset"])
    genes = ids(o["genes"], "requested features")
    check(genes, "Supply at least one expression feature")
    source = Responses(hub, o.get("replay"))
    stock = x.xenaQuery.post
    x.xenaQuery.post = lambda host, term: source.post(stock, host, term)
    socket.setdefaulttimeout(75)
    start = datetime.now(timezone.utc).isoformat()
    info = metadata(x, hub, em, "expression")
    roster = ids(x.dataset_samples(hub, em, None), "expression specimen")
    samples = ids(o["samples"], "requested specimen") if "samples" in o else roster.copy()
    if not roster or not samples:
        raise Unavailable("No expression specimens in the selected dataset or roster")
    unknown = set(samples).difference(roster)
    check(not unknown, "Expression dataset lacks requested specimen(s) " + ", ".join(sorted(unknown)[:8]) + ". Use exact specimen IDs")
    field_check(x, hub, em, genes)
    expr = fetch_values(x, hub, em, samples, genes)
    missing_expression = 0
    for row in expr:
        for i,v in enumerate(row):
            value = number(v)
            if value is None:
                missing_expression += 1
            row[i] = "NA" if value is None else value
    write_table("expression.tsv", ["feature", *samples], ([g,*v] for g,v in zip(genes,expr)))
    if missing_expression:
        print("WARNING. Expression includes",missing_expression,"missing values, exported as NA.")
    if not info.get("unit"):
        print("WARNING. The expression metadata does not report a unit. Inspect expression-metadata.json before transformation.")
    summary = {"hub":hub,"expression_dataset":em,"unit":info.get("unit"),"client":version,"python":sys.version.split()[0],
               "mode":"frozen" if o.get("replay") else "live","expression_samples_available":len(roster),
               "samples":len(samples),"expression_features":len(genes),"missing_expression":missing_expression,"started_utc":start}
    if "phenotype-dataset" in o:
        pm = text_id(o["phenotype-dataset"])
        fields = ids(o["fields"], "requested clinical field")
        pheno = metadata(x, hub, pm, "phenotype")
        if info.get("cohort") != pheno.get("cohort"):
            print("WARNING. Expression and phenotype cohort titles differ. Only exact specimen IDs are joined.")
        clinical_ids = set(ids(x.dataset_samples(hub, pm, None),"phenotype specimen"))
        overlap = [s for s in samples if s in clinical_ids]
        if not overlap:
            raise Unavailable("No exact specimen identifiers overlap the selected phenotype data. Check dataset editions and identifier level")
        field_check(x,hub,pm,fields)
        codes = x.field_codes(hub,pm,fields)
        byname = {r["name"]:r["code"] for r in codes}
        check(len(codes) == len(byname) and set(byname) == set(fields), "Incomplete clinical code dictionary")
        dictionaries = {f:(byname[f].split("\t") if isinstance(byname[f],str) else None) for f in fields}
        json_file("clinical-codes.json",dictionaries)
        values = fetch_values(x,hub,pm,overlap,fields)
        idx = {s:i for i,s in enumerate(overlap)}
        raw_rows,decoded_rows = [],[]
        missing_clinical = 0
        for s in samples:
            raw, decoded = [],[]
            for f,vector in zip(fields,values):
                v = number(vector[idx[s]]) if s in idx else None
                raw.append("NA" if v is None else v)
                if v is None:
                    missing_clinical += 1
                    decoded.append("NA")
                elif dictionaries[f] is None:
                    decoded.append(v)
                else:
                    index = int(v)
                    check(index == v and 0 <= index < len(dictionaries[f]), "Returned clinical code is outside its field dictionary")
                    decoded.append(dictionaries[f][index])
            raw_rows.append([s,*raw]);decoded_rows.append([s,*decoded])
        write_table("phenotype.tsv",["sample",*fields],decoded_rows)
        write_table("phenotype-raw.tsv",["sample",*fields],raw_rows)
        write_table("sample-match.tsv",["sample","phenotype_present"],([s,str(s in idx).lower()] for s in samples))
        summary.update(phenotype_dataset=pm, phenotype_fields=len(fields), phenotype_matched_samples=len(overlap),
                       phenotype_samples_available=len(clinical_ids),missing_phenotype=missing_clinical)
        if len(samples) != len(overlap):
            print("WARNING.",len(samples)-len(overlap),"expression specimens absent from the phenotype roster. Inspect sample-match.tsv.")
        if missing_clinical:
            print("WARNING. Phenotype includes",missing_clinical,"missing values. Use phenotype-raw.tsv and clinical-codes.json to distinguish source codes.")
    source.save()
    summary.update(requests=len(source.used),ended_utc=datetime.now(timezone.utc).isoformat())
    json_file("source.json",summary)


if __name__ == "__main__":
    try:
        run(json.loads(Path(sys.argv[1]).read_text(encoding="utf8")))
    except (Unavailable, urllib.error.URLError, TimeoutError, ConnectionError) as error:
        print("SKIP3.",str(error), "Check availability or use --replay with a previously completed source run."); sys.exit(3)
    except Exception as error:
        print("FAIL2.",str(error)); sys.exit(2)
