"""Independent direct Bash-driver versus packaged R-driver comparisons on original and human inputs."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import math
import os
import subprocess as sp
import sys
from original_inputs import SOURCE,cases,direct,save,sha
from itertools import groupby

def rows(p):
    with p.open() as f:
        columns=next(f).split()
        return [(x[0],dict(zip(columns[1:],x[1:],strict=True))) for x in (line.split() for line in f if line.strip())]
def cmd(jar,source,path,out,cor=None,threads=1,**extra):
    a=["java","-jar",str(jar),"re2c","original","--source",str(source),"--input",str(path),"--out",str(out),"--threads",str(threads)]
    if cor:a+=["--correlation",str(cor)]
    for key,v in extra.items():a+=["--"+key,str(v)]
    return a
def run(jar,r,name,path,cor=None,threads=1):
    dest=r/"packaged"/name;dest.parent.mkdir(exist_ok=True);args=cmd(jar,SOURCE,path,dest,cor,threads)
    if not dest.exists():sp.run(args,check=True,capture_output=True)
    assert (dest/"results.tsv").exists() and "rounded fixed-effect variance" in (dest/"WARNINGS.md").read_text()
    return dest
def check_row(a,b):
    assert a[0]==b[0];expected=dict(a[1]);observed=dict(b[1]);count=0
    for k,v in observed.items():
        if k not in expected:assert k in ["Q","Qp","I2"] and v=="NA"
        else:assert v==expected[k],(a[0],k,v,expected[k]);count+=1
    assert len(expected)==count
    return count
def matched(r,jar,name,params):
    path,cor,threads=params;d=run(jar,r,name,path,cor,threads)
    exp=rows(r/"direct"/name/"original.txt");actual=rows(d/"results.tsv")
    assert len(exp)==len(actual) and len(exp)==sum(1 for _ in path.open())
    count=sum(check_row(a,b) for a,b in zip(exp,actual))
    return dict(name=name,rows=len(actual),exact_numerical_fields=count,threads=threads,correlation="identity" if cor is None else "supplied",nonunit_RE2Cp=sum(float(row[1]["RE2Cp"])<1 for row in exp),p_star_below_5e_8=sum(float(row[1]["RE2Cp*"])<5e-8 for row in exp))
def missing(r,jar):
    path=r/"cases/missing.tsv";cor=r/"cases/block4.tsv"
    dest=run(jar,r,"partial",path,cor,2)
    assert "partial-study" in (dest/"WARNINGS.md").read_text()
    matrix=[line.split() for line in cor.read_text().splitlines()]
    inp=[line.split() for line in path.read_text().splitlines()];truth={}
    for mask,items in groupby(sorted(inp,key=lambda x:tuple(i for i in range(4) if x[1+i*2]!="NA")),key=lambda x:tuple(i for i in range(4) if x[1+i*2]!="NA")):
        key="partial-"+"".join(map(str,mask));d=r/"cases"
        out=d/(key+".tsv");c=d/(key+".cor")
        out.write_text("".join(" ".join([x[0],*[s for i in mask for s in x[1+2*i:3+2*i]]])+"\n" for x in items))
        c.write_text("".join(" ".join(matrix[i][j] for j in mask)+"\n" for i in mask))
        direct(r,key,out,c);truth.update(rows(r/"direct"/key/"original.txt"))
    actual=rows(dest/"results.tsv");assert len(actual)==len(truth)==len(inp)
    n=sum(check_row((row[0],truth[row[0]]),row) for row in actual)
    direct(r,"literal-partial",path,cor)
    literal=(r/"direct/literal-partial/original.txt").read_text().splitlines()[1:];bad=sum(len(x.split())==1 for x in literal)
    assert len(literal)==len(inp) and bad==60
    return dict(rows=len(actual),exact_numerical_fields=n,observed_study_subsets=4,upstream_literal_missing_outputs_without_delimiters=bad)
def main(r,jar,sha256):
    assert sha(jar)==sha256
    with ThreadPoolExecutor(3) as pool:checks=list(pool.map(lambda e:matched(r,jar,*e),cases(r).items()))
    partial=missing(r,jar)
    save(r/"ORIGINAL-COMPARISON.json",dict(status="PASS",jar_sha256=sha256,runs=len(checks)+1,comparisons=checks,missing_study_sensitivity=partial,reported_rows=sum(x["rows"] for x in checks)+partial["rows"],identical_numerical_fields=sum(x["exact_numerical_fields"] for x in checks)+partial["exact_numerical_fields"],method="Token-exact numeric agreement at original R output precision. The packaged structured output restores caller IDs after stable input-row tokens and supplies NA for identity-only heterogeneity columns when correlation was fitted."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3])
