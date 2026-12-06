#!/usr/bin/env python3
"""Capture the three real OmniPath client responses for the P010 role filters."""
import argparse
import hashlib
from importlib import metadata
import json
from pathlib import Path
import sys
from unittest.mock import patch


def sha(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8*1024*1024), b""):
            value.update(chunk)
    return value.hexdigest()


def capture(args):
    if metadata.version("omnipath") != "1.0.12" or metadata.version("pandas") != "2.2.3":
        raise ImportError("Use omnipath==1.0.12 and pandas==2.2.3 in the selected Python environment.")
    from omnipath import interactions, requests
    args.out.mkdir(parents=True,exist_ok=False)
    roles = {"license": args.license}
    edges = {"license": args.license}
    if args.resource:
        roles["resources"] = args.resource
        edges.update(resources=args.resource, genesymbols=True, fields=["sources","references"], strict_evidences=True)
    opts = dict(interactions_params=edges, transmitter_params={**roles, "categories":"ligand"},
                receiver_params={**roles, "categories":"receptor"})
    records = {}

    def capture_provider(fn, role=False):
        def save(*values, **kwargs):
            table = fn(*values, **kwargs)
            label = ("transmitters" if kwargs["causality"] == "trans" else "receivers") if role else "interactions"
            if label in records:
                raise ValueError(f"Unexpected duplicate original provider call: {label}.")
            path = args.out/(label+".tsv")
            table.to_csv(path, sep="\t", index=False, lineterminator="\n")
            records[label] = {"rows":len(table), "columns":list(table.columns), "dtypes":{c:str(v) for c,v in table.dtypes.items()},
                              "bytes":path.stat().st_size,"sha256":sha(path)}
            return table
        return save

    edge_get = capture_provider(interactions.AllInteractions.get)
    role_get = capture_provider(requests.Intercell.get, role=True)
    with patch.object(interactions.AllInteractions,"get",side_effect=edge_get), patch.object(requests.Intercell,"get",side_effect=role_get):
        result = interactions.import_intercell_network(**opts)
    if set(records) != {"interactions","transmitters","receivers"} or result.empty:
        raise ValueError("Incomplete online client response or empty merged result.")
    output = args.out/"live-original.tsv"
    result.to_csv(output, sep="\t", index=False, lineterminator="\n")
    doc = {"status":"PASS","client":"omnipath 1.0.12","pandas":"2.2.3","resource_filter":args.resource,
           "license_request":args.license,"effective_parameters":opts,"providers":records,
           "original_network":{"rows":len(result),"columns":list(result.columns),"bytes":output.stat().st_size,"sha256":sha(output)},
           "scope":"Live database responses are dated captures; the manuscript does not identify an immutable historical database snapshot."}
    (args.out/"CAPTURE.json").write_text(json.dumps(doc,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--license",required=True,choices=("academic","commercial"),help="Request only records eligible for this use.")
    p.add_argument("--resource",help="Optional original resource name; omit to use all eligible sources.")
    p.add_argument("--out",required=True,type=Path)
    try:
        capture(p.parse_args())
    except (ImportError,metadata.PackageNotFoundError) as exc:
        print("SKIP3: "+str(exc),file=sys.stderr);sys.exit(3)
    except Exception as exc:
        print(f"FAIL2: {type(exc).__name__}: {exc}. Check upstream availability and resource-specific terms before retrying in a new directory.",file=sys.stderr);sys.exit(2)
