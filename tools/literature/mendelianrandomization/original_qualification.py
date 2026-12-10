#!/usr/bin/env python3
"""Compare the packaged original MR entry points to complete direct CRAN objects on human GWAS effects."""
import argparse
import concurrent.futures
import csv
import hashlib
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
CA = ["--ld", "calcium-ld.tsv"]
FLIP = ["--ld", "reversed-ld.tsv"]
MED = ["--seed","804","--iterations","500"]
CASES = {
    "ivw_ldl": ("ivw","lipids",[]),
    "ivw_fixed": ("ivw","lipids",["--model","fixed"]),
    "ivw_random_t": ("ivw","lipids",["--model","random","--distribution","t-dist","--alpha","0.01"]),
    "ivw_linked": ("ivw","calcium",CA),
    "ivw_flipped": ("ivw","reversed",FLIP),
    "ivw_single": ("ivw","one",[]),
    "egger_ldl": ("egger","lipids",[]),
    "egger_linked": ("egger","calcium",CA),
    "egger_flipped": ("egger","reversed",FLIP),
    "median_weighted": ("median","lipids",MED),
    "median_penalized": ("median","lipids",[*MED,"--weighting","penalized"]),
    "median_simple_t": ("median","lipids",[*MED,"--weighting","simple","--distribution","t-dist"]),
    "mvivw_fixed": ("mvivw","multivariable",["--model","fixed"]),
    "mvivw_random": ("mvivw","multivariable",["--model","random"]),
    "mvlasso_default": ("mvlasso","multivariable",[]),
    "mvlasso_lambda": ("mvlasso","multivariable",["--lambda","0.5","--orientate","2"]),
}
def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def hashfile(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda:f.read(1<<20),b""):h.update(part)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",required=True,type=Path)
    p.add_argument("--java",default="java")
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--library",required=True,type=Path)
    p.add_argument("--release",required=True)
    p.add_argument("--work",required=True,type=Path)
    p.add_argument("--jobs",type=int,default=2)
    a=p.parse_args()
    base=a.work.resolve()
    base.mkdir(parents=True,exist_ok=False)
    oracle=base/"reference"
    packed=base/"packaged";packed.mkdir()
    def r(script,*args):
        subprocess.run([a.rscript,"--vanilla",str(HERE/script),str(a.library.resolve()),*map(str,args)],check=True)
    r("original_controls.R",oracle)
    def run(case):
        name,(op,source,opts)=case
        dest=packed/name
        opts=[str(oracle/item) if item.endswith(".tsv") else item for item in opts]
        common=[a.java,"-jar",str(a.jar.resolve()),"mendelian-randomization",op+"-original",
                "--input",str(oracle/(source+".tsv")),"--out",str(dest),"--library",str(a.library.resolve()),
                "--require-version",a.release]
        if "--rscript" not in opts:common += ["--rscript",a.rscript]
        with (base/(name+".log")).open("w",encoding="utf-8") as log:
            rc=subprocess.run([*common,*opts,"--no-config","--no-log"],stdout=log,stderr=subprocess.STDOUT).returncode
        return name,rc
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        statuses=dict(ex.map(run,CASES.items()))
    if any(statuses.values()):
        raise RuntimeError("Original fit failures; inspect output directories and logs: "+str(statuses))
    expected_failures={"singular":("ivw","calcium",["--ld","singular-ld.tsv"]),
                       "missing_runtime":("ivw","lipids",["--rscript",str(base/"absent-Rscript")])}
    status=dict(map(run,expected_failures.items()))
    assert status=={"singular":2,"missing_runtime":3},status
    for name in status:
        d=packed/name
        assert (d/"WARNINGS.md").is_file() and not (d/"estimates.tsv").exists(),name
    assert "One instrument" in (packed/"ivw_single"/"WARNINGS.md").read_text()
    r("original_verify.R",oracle,packed,base/"verified.tsv")
    tab=rows(base/"verified.tsv")
    data={"jar_sha256":hashfile(a.jar),"runtime":rows(oracle/"versions.tsv")[0],
          "cases_checked":len(CASES),"estimate_rows":len(tab),
          "original_slots_checked":sum(int(next(y["slots"] for y in tab if y["case"]==case)) for case in CASES),
          "agreement":"All direct S4 result slots and exported numerical, selection and method fields agree at relative tolerance 1e-10; matching nonfinite values retained.",
          "negative_controls":status,"estimates":tab}
    (base/"qualification.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf8")
    print(data["cases_checked"],"fits,",len(tab),"estimate rows,",data["original_slots_checked"],"result slots matched")
if __name__=="__main__":
    main()
