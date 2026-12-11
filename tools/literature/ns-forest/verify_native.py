"""Compare packaged native select and score against the original NS-Forest candidate and result tables."""
import argparse
import ast
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf8",newline="") as f:return list(csv.DictReader(f,delimiter="," if path.suffix==".csv" else "\t"))


def keyed(path,names):
    out={}
    for row in rows(path):
        key=tuple(row[x] for x in names)
        assert key not in out,(path.name,key)
        out[key]=row
    return out


def compare(original,native,keys,metrics,integer=()):
    expected, actual=keyed(original,keys),keyed(native,keys)
    assert expected.keys()==actual.keys(),(original.name, "identifiers",list(expected.keys()-actual.keys())[:2],list(actual.keys()-expected.keys())[:2])
    max_error={name:0. for name in metrics}
    for key,r in expected.items():
        for field in metrics:
            x,y=float(r[field]),float(actual[key][field])
            max_error[field]=max(abs(x-y),max_error[field])
            assert math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-10),(original.name,key,field,x,y)
        for field in integer:assert int(r[field])==int(actual[key][field]),(original.name,key,field)
    return dict(rows=len(expected),exact_count_fields=list(integer),maximum_absolute_errors=max_error)


def markers(text):
    return ast.literal_eval(text) if text.startswith("[") else text.split("&")


def run(args,operation,folder,extra):
    command=[args.java,"-jar",str(args.jar),"nsforest",operation,"--no-config","--no-log","--expression",
             str(args.expression),"--out",str(folder),*extra]
    p=subprocess.run(command,capture_output=True,text=True)
    if p.returncode:raise RuntimeError(operation+" "+p.stderr[-1000:])
    return json.loads((folder/"analysis-status.json").read_text())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","expression","ranks","expected-results","expected-markers","expected-binary","stage","receipt"):
        p.add_argument("--"+name,type=Path,required=True)
    for name in ("expected-stumps","expected-combinations","source"):
        p.add_argument("--"+name,type=Path)
    p.add_argument("--case",required=True)
    p.add_argument("--java",default="java")
    a=p.parse_args()
    a.stage.mkdir(exist_ok=False,parents=True)
    selecting=a.stage/"select";scoring=a.stage/"score"
    status_select=run(a,"select",selecting,["--ranks",str(a.ranks)])
    expected=keyed(a.expected_results,["clusterName"])
    actual=keyed(selecting/"results.tsv",["clusterName"])
    assert expected.keys()==actual.keys()
    with (a.stage/"source-panels.tsv").open("x",encoding="utf8",newline="") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n");writer.writerow(["cluster","gene"])
        for key,r in expected.items():
            genes=markers(r["NSForest_markers"])
            assert genes==markers(actual[key]["NSForest_markers"]),(key,genes,actual[key]["NSForest_markers"])
            for gene in genes:writer.writerow([key[0],gene])
    status_score=run(a,"score",scoring,["--panels",str(a.stage/"source-panels.tsv")])
    counts=["TN","FP","FN","TP","clusterSize","marker_count"]; metrics=["f_score","PPV"]
    out=dict(status="PASS",case=a.case,jar_sha256=sha(a.jar),original_selection_input_sha256={"expression":sha(a.expression),"rf_ranks":sha(a.ranks)},
             source_outputs_sha256={p.name:sha(p) for p in [a.expected_results,a.expected_markers,a.expected_binary]},
             select_status=status_select,score_status=status_score,ordered_marker_lists_matched=len(expected),
             selection=compare(a.expected_results,selecting/"results.tsv",["clusterName"],metrics,counts),
             fixed_panel=compare(a.expected_results,scoring/"results.tsv",["clusterName"],metrics,counts),
             marker_rows=compare(a.expected_markers,selecting/"markers.tsv",["clusterName","markerGene"],["score"]),
             binary_rows=compare(a.expected_binary,selecting/"binary.tsv",["clusterName","binary_genes"],["rf_feature_importance","cluster_median","binary_score"]))
    if a.source:out["scientific_input"]=json.loads(a.source.read_text())
    if a.expected_stumps:out["fitted_stumps"]=compare(a.expected_stumps,selecting/"stumps.tsv",["clusterName","gene"],["threshold"])
    if a.expected_combinations:out["enumerated_conjunctions"]=compare(a.expected_combinations,selecting/"combinations.tsv",["clusterName","genes"],metrics,["TN","FP","FN","TP"])
    with a.receipt.open("x",encoding="utf8") as f:json.dump(out,f,indent=2);f.write("\n")


if __name__=="__main__":main()
