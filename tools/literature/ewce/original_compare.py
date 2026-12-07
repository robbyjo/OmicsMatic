"""Check the archived, published original EWCE vignette and direct/packaged bootstrap controls."""
import argparse
import csv
import hashlib
import html
import json
from pathlib import Path
import re
import subprocess


def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def published(path, results):
    tables=re.findall(r"<table\b[^>]*>(.*?)</table>",path.read_text(),re.S)
    scientific=[x for x in tables if "<thead" in x and "CellType" in x]
    if len(scientific)!=1:raise ValueError("Unexpected vignette tables")
    rows=[]
    for tr in re.findall(r"<tr\b[^>]*>(.*?)</tr>",scientific[0],re.S):
        rows.append([html.unescape(re.sub(r"<[^>]+>","",v)).strip() for v in re.findall(r"<t[dh]\b[^>]*>(.*?)</t[dh]>",tr,re.S)])
    obs={r["CellType"]:r for r in results}
    checks=[]
    for line in rows[1:]:
        r=dict(zip(rows[0],line))
        right=obs[r["CellType"]]
        if str(right["annotLevel"])!=r["annotLevel"]:raise ValueError("Incorrect original annotation level")
        error={}
        for field in ("p","fold_change","sd_from_mean","q"):
            digits=len(r[field].partition(".")[2])
            delta=abs(float(right[field])-float(r[field]))
            if delta>0.5*10**(-digits)+1e-13:raise ValueError(f"Published-field difference: {field} {r['CellType']}")
            error[field]=delta
        checks.append(dict(cell=r["CellType"],published={k:v for k,v in r.items() if k},absolute_errors=error))
    if set(obs)!={r["cell"] for r in checks}:raise ValueError("Incorrect original cells")
    return dict(status="PASS",publication_table_rows=len(checks),numeric_fields=len(checks)*4,rows=checks,html_sha256=sha(path))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scratch",type=Path,required=True);p.add_argument("--packaged",type=Path)
    p.add_argument("--jar",type=Path);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();root=a.scratch.resolve();direct=root/"output"
    if a.packaged and not a.jar:p.error("--packaged requires --jar")
    work=a.out.with_suffix(".r-compare.json")
    if work.exists() or a.out.exists():raise FileExistsError("Use new output paths")
    subprocess.run(["Rscript","--vanilla",str(Path(__file__).with_name("original_compare.R")),str(direct),
                    str(a.packaged.resolve()) if a.packaged else "-",str(work)],check=True)
    runs=json.loads(work.read_bytes())
    receipt=dict(status="PASS",version="1.16.0",source_commit="fe732b5",seed=1234,
        original_publication={f:published(root/f"EWCE/inst/doc/{f}.html",runs["vignette"]["results"]) for f in ("EWCE","extended")},
        runs=runs,total_original_tests=sum(r["cell_types"] for r in runs.values()),
        total_original_null_values=sum(r["null_values"] for r in runs.values()))
    if a.packaged:
        receipt["packaged_jar_sha256"]=sha(a.jar)
        for name,r in runs.items():
            cli=json.loads((a.packaged/name/"analysis-status.json").read_bytes())
            r["packaged"]["cli"]=cli
            if cli["exit_code"]!=0 or r["packaged"]["status"]!="PASS":receipt["status"]="FAIL"
    with a.out.open("x") as f:json.dump(receipt,f,indent=2,allow_nan=False);f.write("\n")
    if receipt["status"]!="PASS":raise SystemExit(1)


if __name__=="__main__":
    main()
