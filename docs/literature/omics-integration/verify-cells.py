"""Verify P040 summaries, SCE input, matched barcodes and original volcano plotting."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def rows(path):
    with path.open(encoding="utf-8") as source:
        return list(csv.DictReader(source,delimiter="\t"))


def keyed(path,columns):
    records = rows(path)
    index = {tuple(r[k] for k in columns):r for r in records}
    assert len(index)==len(records)>0, str(path)
    return index


def verify(java,jar,rscript,fixtures,work,receipt):
    work.mkdir()
    report = {}
    def run(label,cmd,*argv,rc=0):
        out = work/label
        proc = subprocess.run([java,"-jar",jar,"atlas-cells",cmd,*argv,"--out",out,"--no-log","--no-config"],
                              capture_output=True,cwd=fixtures,timeout=260)
        assert proc.returncode==rc, (label,proc.returncode,proc.stderr[-700:])
        assert json.loads((out/"analysis-status.json").read_text())["exit_code"]==rc
        if rc:
            assert (out/"WARNINGS.md").is_file() and not (out/"means.tsv").exists()
            report[label] = rc
        return out
    def check(label,expected,observed,ids,values):
        a = keyed(fixtures/expected,ids)
        b = keyed(observed,ids)
        assert a.keys()==b.keys(), (label,a.keys()-b.keys(),b.keys()-a.keys())
        err=0.
        for k in a:
            for f in values:
                e=abs(float(a[k][f])-float(b[k][f]))
                assert math.isfinite(e) and e<1e-11, (k,f,e)
                err=max(err,e)
        report[label] = dict(rows=len(a),max_absolute_error=err)

    sce = ["--rscript",rscript,"--sce","cells.rds"]
    tables = [t for k in ("cells","markers","exprs","hits") for t in ("--"+k,k+".tsv")]
    for name,argv in (("tsv",tables),("sce",sce)):
        folder=run(name,"summarize",*argv)
        check(name+"_means","means.ref",folder/"means.tsv",["celltype_level2","marker"],["exprs"])
        check(name+"_degree","degree.ref",folder/"degree.tsv",["cell"],["n_neighbors"])
        check(name+"_spatial","spatial.ref",folder/"spatial.tsv",["celltype_level2"],["AreaShape_Area","n_neighbors"])
        selected=run(name+"_select","trajectory",*(sce if name=="sce" else tables[:2]))
        actual=rows(selected/"barcodes.tsv")
        assert [(r["cell"],r["cohort"]) for r in actual]==[(r["cell"],r["cohort"]) for r in rows(fixtures/"trajectory.ref")]
        report[name+"_barcodes"]=len(actual)
    vol=run("plot","volcano","--counts","counts.tsv","--rscript",rscript)
    check("volcano","volcano.ref",vol/"points.tsv",["Location","celltype","category"],["L2Fchange","p"])
    assert (vol/"panels.txt").read_text().strip()=="2"
    assert (vol/"volcano.pdf").read_bytes().startswith(b"%PDF-")
    run("missing","trajectory","--sce","cells.rds","--rscript",work/"absent",rc=3)
    run("malformed","summarize",*tables[:-1],"cells.tsv",rc=2)
    with jar.open("rb") as f:
        report["jar_sha256"]=hashlib.file_digest(f,"sha256").hexdigest()
    receipt.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(report)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for arg in ("java","jar","rscript","fixtures","work","receipt"):
        p.add_argument("--"+arg,type=Path,required=True)
    verify(**{k:v.resolve() for k,v in vars(p.parse_args()).items()})
