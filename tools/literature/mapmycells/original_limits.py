#!/usr/bin/env python3
"""Exercise original and packaged mapper diagnostics and its single-bootstrap output."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import anndata
import pandas as pd
from original_run import QUERY,MARKERS,STATS,sha

def run(a):
    a.out.mkdir(parents=True,exist_ok=False)
    base=json.loads(a.config.read_bytes())
    source=anndata.read_h5ad(a.refs/QUERY,backed="r")
    records=[]
    for name in ("single-bootstrap","no-overlap"):
        stage=a.out/name;stage.mkdir()
        original=stage/"original";original.mkdir()
        (stage/"tmp").mkdir()
        query=source[:24,:].to_memory()
        query.var["original_symbol"]=list(query.var_names)
        query.var_names=pd.Index([f"ENSMUSG99999{i:06d}" for i in range(query.n_vars)])
        path=stage/"query.h5ad";query.write_h5ad(path)
        conf={**base,"query_path":str(path),"extended_result_path":str(original/"mapping.json"),
              "csv_result_path":str(original/"mapping.csv"),"tmp_dir":str(stage/"tmp"),
              "verbose_csv":False,"map_to_ensembl":name=="single-bootstrap",
              "query_markers":{"serialized_lookup":str(a.refs/MARKERS)},"precomputed_stats":{"path":str(a.refs/STATS)},
              "type_assignment":{**base["type_assignment"],"bootstrap_iteration":1,"n_processors":1}}
        if name=="single-bootstrap":conf["query_gene_id_col"]="original_symbol"
        cfg=stage/"original-config.json";cfg.write_text(json.dumps(conf,indent=2)+"\n")
        pyflags={**os.environ,"OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1","OMP_NUM_THREADS":"1"}
        with (stage/"original.log").open("x") as f:
            rc=subprocess.run([a.python,"-m","cell_type_mapper.cli.from_specified_markers","--input_json",cfg],
                              env=pyflags,stdout=f,stderr=subprocess.STDOUT).returncode
        pkg=stage/"packaged"
        cli=["java","-jar",a.jar,"mapmycells","map","--python",a.python,"--query",path,
             "--reference",a.refs/STATS,"--markers",a.refs/MARKERS,"--out",pkg,
             "--drop-level","CCN20230722_SUPT","--normalization","log2CPM","--processors","1","--bootstrap-iterations","1",
             "--map-to-ensembl",str(name=="single-bootstrap").lower(),"--verbose-csv","false"]
        if name=="single-bootstrap":cli+=["--gene-id-column","original_symbol"]
        with (stage/"packaged.log").open("x") as f:
            jrc=subprocess.run(cli,env=pyflags,stdout=f,stderr=subprocess.STDOUT).returncode
        def mapped(folder):
            p=folder/"mapping.json"
            if not p.is_file():return []
            return json.loads(p.read_bytes()).get("results") or []
        orig=mapped(original);actual=mapped(pkg)
        record={"case":name,"original_exit":rc,"packaged_exit":jrc,"original_result_cells":len(orig),"packaged_result_cells":len(actual)}
        if name=="single-bootstrap":
            with (original/"mapping.csv").open() as f: cols=next(csv.reader(line for line in f if not line.startswith("#")))
            record.update(full_results_equal=orig==actual,original_confidence_column_names=cols,
                          csv_bytes_equal=sha(original/"mapping.csv")==sha(pkg/"mapping.csv"))
            ok=rc==jrc==0 and len(orig)==24 and orig==actual and record["csv_bytes_equal"] and any("correlation_coefficient" in c for c in cols)
        else:
            warn=pkg/"WARNINGS.md"
            record["native_warning"]=warn.read_text(errors="replace").replace(str(a.out),"<WORK>")[:900] if warn.is_file() else ""
            lines=(stage/"original.log").read_text(errors="replace").splitlines()
            record["original_diagnostic"]=next((line for line in reversed(lines) if "RuntimeError:" in line or "ValueError:" in line),"")[:500]
            diagnostic="no valid marker genes could be found at any level"
            ok=(rc!=0 and jrc==2 and not orig and not actual and
                diagnostic in record["original_diagnostic"] and diagnostic in record["native_warning"])
        record["passed"]=ok;records.append(record)
    status=all(x["passed"] for x in records)
    with (a.out/"ORIGINAL-LIMITS.json").open("x") as f:json.dump({"status":"PASS" if status else "FAIL","jar_sha256":sha(a.jar),"cases":records},f,indent=2);f.write("\n")
    return 0 if status else 2

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("python","jar","config","refs","out"):
        p.add_argument("--"+key,type=lambda s:Path(s).absolute(),required=True)
    sys.exit(run(p.parse_args()))
