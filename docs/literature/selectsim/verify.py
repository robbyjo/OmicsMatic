"""Check SelectSim fits against independent original R calls. Use fresh synthetic directories."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

def digest(p):
    with p.open("rb") as s:
        return hashlib.file_digest(s, "sha256").hexdigest()

def read(p):
    with p.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def write(p, lines):
    with p.open("w",encoding="utf-8",newline="") as f:
        csv.writer(f,delimiter="\t",lineterminator="\n").writerows(lines)

def main():
    ap=argparse.ArgumentParser()
    for k in ("java","jar","rscript","work","receipt"):
        ap.add_argument("--"+k,type=Path,required=True)
    ap.add_argument("--version",choices=["0.0.1.3","0.1.6"],required=True)
    p=ap.parse_args()
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled")
    d=p.work.resolve()
    d.mkdir()
    f=d/"fixture"
    ref=Path(__file__).resolve().with_name("reference.R")
    def execute(cmd,log,code=0):
        with (d/log).open("wb") as fp:
            proc=subprocess.run([str(x) for x in cmd],cwd=d,env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1"),
                                stdout=fp,stderr=subprocess.STDOUT,timeout=900)
        assert proc.returncode==code,(log,proc.returncode,(d/log).read_text(errors="replace")[-650:])
    execute([p.rscript,"--vanilla",ref,f],"ref.log")
    def cli(label,op,*opts,code=0):
        out=d/label
        execute([p.java,"-jar",p.jar,"selectsim",op,*opts,"--out",out,"--no-config","--no-log"],label+".log",code)
        assert json.loads((out/"analysis-status.json").read_text())["exit_code"]==code
        if code:
            assert ("SKIP3" if code==3 else "FAIL2") in (out/"WARNINGS.md").read_text()
            assert not (out/"pairs.tsv").exists()
        return out
    write(d/"panels.tsv",[["panel","directory"],["test","fixture"]])
    (d/"tmb.tsv").write_bytes((f/"tmb.tsv").read_bytes())
    base=["--matrix-dir",d,"--cohort","MSK Primary","--provider-version",p.version]
    fit=cli("fit","fit",*base,"--samples",f/"samples.tsv","--rscript",p.rscript,"--permutations","100")
    observed=read(fit/"pairs.tsv")
    expected=read(f/"expected.tsv")
    assert len(observed)==len(expected)==465
    max_err=0.
    numeric=0
    for a,b in zip(expected,observed,strict=True):
        for key,v in a.items():
            if key in ("name","SFE_1","SFE_2","type","FDR") or v in ("NA","NaN","Inf","-Inf"):
                assert v==b[key],(key,v,b[key])
            else:
                err=abs(float(v)-float(b[key]))
                assert err<1e-10,(key,v,b[key])
                max_err=max(max_err,err)
                numeric+=1
    assert read(fit/"membership.tsv")[0]["sample"]=="S001"
    summary=read(fit/"runs.tsv")[0]
    assert summary["version"]==p.version
    ids=read(f/"samples.tsv")
    write(f/"split.tsv",[["sample","subtype","tumor","arm"]]+[
        [r["sample"],r["subtype"],r["tumor"],"P" if i%2==0 else "M"] for i,r in enumerate(ids)])
    matched=cli("matches","fit",*base,"--samples",f/"split.tsv","--rscript",p.rscript,
                "--scope","matched","--permutations","25")
    runs=read(matched/"runs.tsv")
    assert len(runs)==40 and all(int(r["samples"])==112 for r in runs)
    assert len(read(matched/"membership.tsv"))==4480
    comp=cli("comparison","compare","--input",matched/"pairs.tsv")
    execute([p.rscript,"--vanilla",ref.with_name("matched-reference.R"),matched/"pairs.tsv",d],"summary.log")
    refvals=read(d/"ref-summary.tsv")
    obs=read(comp/"pairs.tsv")
    assert len(obs)==len(refvals)>0
    by_id={(r["SFE_1"],r["SFE_2"]):r for r in obs}
    max_delta=0.
    for row in refvals:
        o=by_id[(row["SFE_1"],row["SFE_2"])]
        for k in ("category","notebook_sensitivity","P_hits","M_hits"):
            assert row[k]==o[k],(k,row[k],o[k])
        max_delta=max(max_delta,abs(float(row["delta"])-float(o["delta"])))
    assert max_delta<1e-10
    panels=cli("both","fit",*base,"--samples",f/"samples.tsv","--rscript",p.rscript,
               "--scope","both","--panels","both","--permutations","100")
    assert {(r["Panel"],r["Tumor_run"]) for r in read(panels/"runs.tsv")}=={
        (k,g) for k in ("all","test") for g in ("Pan-can","Tumor")}
    write(d/"combined.tsv",[["Cohort","Panel","Tumor_run","SFE_1","SFE_2","type","nFDR2"]]+[
        [c,r["Panel"],r["Tumor_run"],r["SFE_1"],r["SFE_2"],r["type"],r["nFDR2"]]
        for r in read(panels/"pairs.tsv") for c in ("TCGA","MSK Primary","DFCI Primary")])
    rep=cli("check-counts","replicate","--input",d/"combined.tsv")
    nr=sum(r["consistent"]=="true" for r in read(rep/"replication.tsv"))
    assert nr==2*sum(float(r["nFDR2"])<.25 for r in expected)
    cli("missing","fit",*base,"--samples",f/"samples.tsv","--rscript",d/"absent",code=3)
    cli("wrongrelease","fit","--matrix-dir",d,"--cohort","TCGA","--provider-version",
        "0.1.6" if p.version=="0.0.1.3" else "0.0.1.3","--rscript",p.rscript,"--samples",f/"samples.tsv",code=3)
    cli("invalid","compare","--input",fit/"pairs.tsv",code=2)
    v=dict(jar_sha256=digest(p.jar),R=summary["R"],SelectSim=p.version,matched_runs=len(runs),cohort_pairs=len(observed),
           retained=int(summary["retained"]),numeric_values=numeric,max_absolute_error=max_err,compared_hits=len(obs),
           max_delta_error=max_delta,replication_control=nr,missing=3,wrong_version=3,malformed=2,
           reference_sha256=digest(ref),matched_reference_sha256=digest(ref.with_name("matched-reference.R")),
           verifier_sha256=digest(Path(__file__)))
    p.receipt.write_text(json.dumps(v,indent=2)+"\n")
    print(v)

if __name__=="__main__":
    main()
