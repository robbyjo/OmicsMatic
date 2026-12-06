#!/usr/bin/env python3
"""Compare every Allen result and every native summary to the original whole-brain run."""
import argparse
from collections import Counter,defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
import anndata
import h5py
from original_run import QUERY,STATS,PINS,sha


def need(ok,reason):
    if not ok:raise ValueError(reason)


def digest_object(value):
    encoded=json.dumps(value,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
    return hashlib.sha256(encoded).hexdigest()


def tsv(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter="\t")


def check(args):
    args.out.mkdir(parents=True,exist_ok=False)
    a,b=args.direct/"mapping",args.packaged/"mapping"
    source_run=json.loads((args.direct/"RUN.json").read_bytes())
    packaged_run=json.loads((args.packaged/"RUN.json").read_bytes())
    need(source_run["exit"]==packaged_run["exit"]==0 and packaged_run["jar_sha256"]==sha(args.jar),"Execution or JAR identity differs")
    original=json.loads((a/"mapping.json").read_bytes());result=json.loads((b/"mapping.json").read_bytes())
    query=anndata.read_h5ad(args.refs/QUERY,backed="r")
    ids=list(map(str,query.obs_names))
    tax=original["taxonomy_tree"];levels=tax["hierarchy"]
    with h5py.File(args.refs/STATS,"r") as f:
        input_tree=json.loads(f["taxonomy_tree"][()].decode())
        ref_gene_count=len(json.loads(f["col_names"][()].decode()))
    need(levels==input_tree["hierarchy"] and all(tax[k]==input_tree[k] for k in levels),"Return taxonomy differs from reference hierarchy")
    need(tax==result["taxonomy_tree"] and original["marker_genes"]==result["marker_genes"],"Marker genes or taxonomies differ")
    direct=original["results"]
    other=result["results"]
    keyed={r["cell_id"]:r for r in direct}
    observed={r["cell_id"]:r for r in other}
    need(len(ids)==len(set(ids))==len(direct)==len(other)==len(keyed)==len(observed)==10000 and
         set(ids)==set(keyed)==set(observed),"Cell universe differs")
    need(keyed==observed,"Full assignment, runner-up or confidence value differs")
    need(sha(a/"mapping.csv")==sha(b/"mapping.csv"),"Complete original and packaged CSV byte streams differ")
    need(original["n_unmapped_genes"]==result["n_unmapped_genes"],"Unmapped gene count differs")
    digest=hashlib.sha256()
    for cell in sorted(x.encode() for x in ids):
        digest.update(struct.pack(">Q",len(cell)));digest.update(cell)
    audited=json.loads((b/"query-audit.json").read_bytes())
    need(audited["cell_ids_sha256"]==digest.hexdigest()==(b/"cell-id-digest.txt").read_text().strip(),"Cell ID digest differs")
    summary=args.out/"source-summary"
    cli=subprocess.run(["java","-jar",str(args.jar),"mapmycells","summarize","--input",str(a/"mapping.json"),"--out",str(summary)],capture_output=True,text=True)
    (args.out/"summarize.log").write_text(cli.stdout+cli.stderr)
    need(cli.returncode==0,"Read source-summary diagnostic")
    native_files={}
    for f in ["assignments.tsv","runners-up.tsv","level-summary.tsv","cell-id-digest.txt"]:
        native_files[f]=sha(b/f)
        need(native_files[f]==sha(summary/f),"Standalone and map-route native summaries differ: "+f)
    name_lookup=tax["name_mapper"];level_names=tax["hierarchy_mapper"]
    counts=defaultdict(Counter);agg=defaultdict(lambda:[0,0,0.0,0.0,0.0])
    seen=set();total=0
    for row in tsv(b/"assignments.tsv"):
        cell=row["cell_id"];level=row["level"]
        need((cell,level) not in seen,"Duplicate assignment")
        seen.add((cell,level))
        x=keyed[cell][level];label=x["assignment"];info=name_lookup[level][label]
        need(row["assignment"]==label and row["level_name"]==level_names[level] and row["name"]==info.get("name","") and row["alias"]==str(info.get("alias","")),"Assignment or readable taxonomy mismatch")
        direct_flag=x["directly_assigned"]
        need(row["directly_assigned"].lower()==str(direct_flag).lower(),"Inherited state mismatch")
        fields=["bootstrapping_probability","aggregate_probability","avg_correlation"]
        numerical=[float(row[k]) for k in fields]
        need(numerical==[x[k] for k in fields] and all(map(math.isfinite,numerical)),"Cell confidence mismatch")
        ix=levels.index(level)
        if ix:
            parent=keyed[cell][levels[ix-1]]["assignment"]
            need(label in tax[levels[ix-1]][parent],"Cell leaves reference taxonomy parent")
        count=agg[(level,label)];count[0]+=1;count[1]+=int(direct_flag)
        for idx,n in enumerate(numerical,2):count[idx]+=n
        counts[level]["direct" if direct_flag else "inferred"]+=1
        total+=1
    need(total==len(ids)*len(levels),"Some cell-level rows missing")
    runners=set();expected_runners=sum(len(r[k]["runner_up_assignment"]) for r in direct for k in levels)
    for row in tsv(b/"runners-up.tsv"):
        key=(row["cell_id"],row["level"],int(row["rank"]))
        need(key not in runners,"Duplicate runner-up rank");runners.add(key)
        cell,level,rank=key;idx=rank-1;x=keyed[cell][level]
        need(idx>=0 and row["assignment"]==x["runner_up_assignment"][idx] and float(row["probability"])==x["runner_up_probability"][idx] and
             float(row["correlation"])==x["runner_up_correlation"][idx],"Runner-up identity, rank or confidence mismatch")
    need(len(runners)==expected_runners,"Missing runner-up result")
    summary_seen=set();maxdiff=0.0
    for row in tsv(b/"level-summary.tsv"):
        key=(row["level"],row["assignment"])
        need(key not in summary_seen,"Duplicate taxon summary");summary_seen.add(key)
        stat=agg[key];n,nd=stat[:2]
        need(int(row["cells"])==n and int(row["directly_assigned_cells"])==nd and int(row["inferred_cells"])==n-nd,"Aggregate count mismatch")
        for j,k in enumerate(("mean_bootstrapping_probability","mean_aggregate_probability","mean_avg_correlation"),2):
            delta=abs(float(row[k])-stat[j]/n);maxdiff=max(maxdiff,delta)
            need(delta<1e-12,"Aggregate confidence mismatch")
    need(summary_seen==set(agg),"Missing taxon summary")
    represented=set(x["name"] for x in name_lookup[levels[-1]].values())
    biological_labels=query.obs["cluster_label"]
    evidence={"status":"PASS","version":"1.5.5","commit":"d79f2a5a0780170be392da3ba0e7d0eb86a36238","jar_sha256":sha(args.jar),
              "cells":len(ids),"genes":query.n_vars,"levels":len(levels),"cell_level_records":total,"query_cells_sha256":digest.hexdigest(),
              "source_inputs_sha256":PINS,"original_exit":source_run["exit"],"packaged_exit":packaged_run["exit"],"standalone_summarize_exit":cli.returncode,
              "original_cells_in_query_order":[r["cell_id"] for r in direct]==ids,"packaged_cells_in_query_order":[r["cell_id"] for r in other]==ids,
              "full_results_keyed_sha256":digest_object(keyed),"all_assignment_confidence_and_runner_values_equal":True,
              "original_and_packaged_csv_byte_equal":True,"csv_sha256":sha(a/"mapping.csv"),"taxonomy_and_marker_sets_equal":True,
              "marker_nodes_used":len(original["marker_genes"]),"reference_gene_count":ref_gene_count,"unmapped_query_genes":original["n_unmapped_genes"],
              "level_names":level_names,"hierarchy":levels,"reference_nodes_by_level":{k:len(tax[k]) for k in levels},"direct_inferred_by_level":counts,
              "unique_assigned_nodes":len(agg),"runner_up_rows":expected_runners,"max_summary_mean_absolute_error":maxdiff,
              "native_summary_sha256":native_files,"all_native_fields_checked":True,
              "original_runtime_seconds":source_run["elapsed_seconds"],"packaged_runtime_seconds":packaged_run["elapsed_seconds"],
              "old_query_cluster_names_identical_to_reference_names":int(biological_labels.isin(represented).sum()),
              "scope":"Software equivalence on the entire official Allen mouse example with the provided expression values used as-is. A biologically version-matched ground-truth accuracy benchmark is separate."}
    return evidence


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("direct","packaged","refs","jar","out"):p.add_argument("--"+key,type=lambda s:Path(s).absolute(),required=True)
    args=p.parse_args()
    try:
        report=check(args)
        with (args.out/"ORIGINAL-COMPARISON.json").open("x") as f:json.dump(report,f,indent=2);f.write("\n")
    except (ValueError,KeyError,OSError,IndexError) as exc:
        print("FAIL2: "+str(exc), file=sys.stderr)
        sys.exit(2)
