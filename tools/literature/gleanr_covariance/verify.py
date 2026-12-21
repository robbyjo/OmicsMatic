#!/usr/bin/env python3
"""Verify the native LDSC / GLEANR overlap calculation on public and synthetic controls."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
PINS = json.loads((HERE / "references.json").read_text())
ARCHIVE = "GLEANR_analysis_results.zip"
MODEL = "GLEANR_analysis_results/PanUKBB_137_trait_analysis/GLEANR/factorization/panUKBB_complete_41K_final_dat.RData"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def reference(root, fetch):
    for key, meta in PINS.items():
        dest = root / key
        if fetch and not dest.exists():
            with urlopen(meta["url"],timeout=180) as resp, dest.open("xb") as out:
                shutil.copyfileobj(resp,out,1024*1024)
        check(dest.is_file() and dest.stat().st_size==meta["bytes"] and sha(dest)==meta["sha256"],
              "Restore the pinned reference " + key)


def words(path):
    return [s.split() for s in path.read_text(encoding="utf-8").splitlines() if s.strip()]


def matrix(path):
    ids,*data = words(path)
    x = [list(map(float,row)) for row in data]
    check(len(ids)==len(x) and len(set(ids))==len(x) and all(len(row)==len(x) for row in x),path)
    if path.name.startswith("sim"):
        check(x==list(map(list,zip(*x))),"Expected symmetric example matrix")
    return ids,x


def tsv(path,header,rows):
    with path.open("x",encoding="utf-8",newline="") as handle:
        writer=csv.writer(handle,delimiter="\t",lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def prepare(folder,refs,case):
    if case=="screen":
        # Real roster, synthetic input values. Do not infer the missing study estimates.
        names=[r[1] for r in words(refs/"screen.tsv")]
        panel=[r[1] for r in words(refs/"panel.tsv")]
        check(len(names)==len(set(names))==194 and len(panel)==len(set(panel))==137
              and set(panel)<=set(names),"Unexpected trait rosters")
        tsv(folder/"screen.tsv","trait",[[name] for name in names])
        sd=[1+((i*7)%31)/100 for i in range(len(panel))]
        def pair(i,j):
            if i//5 == j//5:
                return (0.53+((i+j)%7)/100)*(-1)**(i+j), 0.012+(i%5)*.001
            return (i*67+j*31)%241/1000-.12, 0.03+(i%3)*.006
    elif case=="sim":
        names,x=matrix(refs/"sim.txt")
        ids,se=matrix(refs/"sim-se.txt")
        check(ids==names and len(ids)==10,"Mismatched example names")
        panel=names
        sd=[1]*len(names)
        def pair(i,j):
            return x[i][j],se[i][j]
    elif case=="sign":
        names=panel=["one","two","three"]
        sd=[1,1,1]
        def pair(i,j):
            return {(0,1):-1.1,(0,2):-.1,(1,2):.01}[i,j],.01
    else:
        names,x=matrix(refs/(case+"-scaled.txt"))
        panel=names
        raw=words(refs/(case+"-sd.tsv"))
        check(len(raw)==len(names)==42 and all(v[0].endswith("."+name+".sumstats.gz")
              for v,name in zip(raw,names)),"Misaligned benchmark SDs")
        sd=[float(v[1]) for v in raw]
        # Only a round trip for rescaling. SEs are unavailable; zero disables shrinkage.
        def pair(i,j):
            return round(x[i][j]*sd[i]*sd[j],6),0
    tsv(folder/"traits.tsv","trait sample_sd",zip(panel,sd))
    tsv(folder/"diagnostics.tsv","trait1 trait2 status gcov_intercept gcov_intercept_se",
        ((a,names[j],"OK",*pair(i,j)) for i,a in enumerate(names) for j in range(len(names)) if i<j or (i>j and case in ("ukbb","finngen"))))


def rcheck(args,folder,case):
    proc=subprocess.run([args.rscript,"--vanilla",HERE/"verify.R",args.references,case],
                        cwd=folder,stdout=subprocess.PIPE,text=True,check=True)
    metrics={k:float(v) for k,v in re.findall(r"(?m)^(\w+)=([-.e+\d]+)",proc.stdout)}
    check(("model_order_verified" if case=="model" else "source_verified") in metrics,
          "R terminated before completing "+case)
    return metrics


def cohort(refs,folder,case):
    names,original=matrix(refs/(case+"-scaled.txt"))
    ids,adjusted=matrix(refs/(case+"-adjusted.txt"))
    check(names==ids,"Published cohort order differs")
    def values(file):
        h,*rows=words(folder/"fit"/file)
        check(h[1:]==names==[row[0] for row in rows],"Unexpected output names")
        return [list(map(float,row[1:])) for row in rows]
    scaled,blocked=values("scaled.tsv"),values("blocked.tsv")
    delta=max(abs(x-y) for a,b in zip(original,scaled) for x,y in zip(a,b))
    check(delta<1e-12,"Scaling round trip")
    ratios=[]
    for i,a in enumerate(adjusted):
        for j,b in enumerate(a):
            check((blocked[i][j]!=0)==(b!=0),"Cohort block mismatch")
            if i!=j and b!=0:
                ratios.append(b/blocked[i][j])
    check(len(ratios)==32 and max(ratios)-min(ratios)<1e-12,"Inconsistent published shrinkage")
    differences=sum(original[i][j]!=original[j][i] for i in range(42) for j in range(i))
    remaining=sum(adjusted[i][j]!=adjusted[j][i] for i in range(42) for j in range(i))
    check((differences,remaining)==((101,0) if case=="ukbb" else (87,2)),"Directional counts")
    symmetric=values("whitening-input.tsv")
    check(all(symmetric[i][j]==blocked[min(i,j)][max(i,j)] for i in range(42) for j in range(42)),
          "Upper triangle conversion differs")
    return dict(asymmetric_scaled=differences,asymmetric_adjusted=remaining,published_support_cells=len(names)**2,nonzero_pairs=len(ratios)//2,nonzero_directions=len(ratios),
                scale_roundtrip_error=delta,inferred_gamma=1-sum(ratios)/len(ratios),
                scope="Block support and SD round trip. No original SEs. Gamma inferred only.")


def verify(args,root):
    jar_digest=sha(args.jar)
    evidence={}
    with zipfile.ZipFile(args.references/ARCHIVE) as archive:
        check(len(archive.namelist())==308,"Unexpected deposit")
        with archive.open(MODEL) as raw,(root/"model.RData").open("xb") as saved:
            shutil.copyfileobj(raw,saved,1024*1024)
    check(sha(root/"model.RData")=="40f2ae3842685f689c9d9450b67cbfd7fca048433921ca0a4abcc71ed968ca75",
          "Model digest mismatch")
    evidence["model"]=rcheck(args,root,"model")
    for case in ("sim","screen","sign","ukbb","finngen"):
        folder=root/case
        folder.mkdir()
        prepare(folder,args.references,case)
        extra=["--screen","screen.tsv"] if case=="screen" else ["--filter","prepared"]
        if case in ("ukbb","finngen"):
            extra+=["--reciprocal","true"]
        cmd=[args.java,"-jar",args.jar,"ldsc-tools","gleanr-covariance","--traits","traits.tsv",
             "--diagnostics","diagnostics.tsv",*extra,"--out","fit"]
        subprocess.run(cmd,cwd=folder,check=True)
        fit=folder/"fit"
        with (fit/"summary.tsv").open() as f:
            summary,=csv.DictReader(f,delimiter="\t")
        details=rcheck(args,folder,case)
        if case in ("ukbb","finngen"):
            details.update(cohort(args.references,folder,case))
        if case=="screen":
            check([int(summary[k]) for k in ("screen_pairs","pairs","traits")]==[18721,9316,137],
                  "Wrong screening family")
            details["scope"]="Synthetic estimates and SDs on published rosters"
        if case=="sign":
            check("SOURCE SIGN CHANGE" in (fit/"WARNINGS.md").read_text(),"Missing sign warning")
        evidence[case]=dict(summary=summary,comparison=details,
                            tables={p.name:sha(p) for p in fit.glob("*.tsv")})
    check(sha(args.jar)==jar_digest,"JAR changed")
    return dict(status="PASS",jar_sha256=jar_digest,cases=evidence,
                references=sha(HERE/"references.json"),
                scope="Not a reconstruction of the 137-trait residual matrix or factor model.")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--fetch",action="store_true",help="Download missing public references, including 652 MB ZIP")
    for k in ("jar","references","out"):
        parser.add_argument("--"+k,type=lambda s: Path(s).resolve(),required=True)
    args=parser.parse_args()
    if args.out.exists():
        parser.error("Use a fresh report path")
    if args.fetch:
        args.references.mkdir(exist_ok=True,parents=True)
    reference(args.references,args.fetch)
    with tempfile.TemporaryDirectory(prefix="gleanr-") as d:
        report=verify(args,Path(d))
    with args.out.open("x",encoding="utf-8") as f:
        json.dump(report,f,sort_keys=True,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
