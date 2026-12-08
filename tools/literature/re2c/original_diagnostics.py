"""Exercise incomplete fits, prerequisites, table ranges, parallel execution and reported-variance provenance."""
from pathlib import Path
import os
import shutil
import subprocess as sp
import sys
import math
from original_compare import cmd,rows
from original_inputs import SOURCE,direct,save,sha
def main(r,jar,digest):
    assert sha(jar)==digest
    d=r/"diagnostics";d.mkdir(exist_ok=True);src=r/"cases/giant2.tsv";checks=[]
    def text(name,body):
        p=d/(name+".txt");p.write_text(body);return p
    def run(name,path,cor=None,source=SOURCE,code=0,needle="rounded fixed-effect variance",**extra):
        out=d/name
        if not out.exists():
            z=sp.run(cmd(jar,source,path,out,cor,**extra),capture_output=True,text=True)
            assert z.returncode==code,(name,code,z.returncode,z.stderr)
        w=(out/"WARNINGS.md").read_text();assert needle.lower() in w.lower(),(name,w)
        if code:assert not (out/"results.tsv").exists() and ("FAIL2." if code==2 else "SKIP3.") in w
        checks.append(dict(case=name,code=code,admitted=(code==0),message_fragment=needle))
        return out
    run("no-input",d/"absent.tsv",code=3,needle="Restore")
    run("no-source",src,source=d,code=3,needle="v1.06")
    broken=d/"damaged";broken.mkdir(exist_ok=True)
    for n in ["data/RE2C.RData","data/versioninfo","R/runAnalysis.R","R/RE2C.R","R/LS.R"]:
        target=broken/n;target.parent.mkdir(exist_ok=True)
        if not target.exists():target.write_bytes(b"damaged" if n.endswith(".RData") else (SOURCE/n).read_bytes())
    run("calibration-corruption",src,source=broken,code=3,needle="RE2C.RData")
    run("no-r",src,code=3,needle="Rscript",rscript=d/"missing-r")
    run("no-r-library",src,code=3,needle="r-library",**{"r-library":d/"missing-library"})
    stub=d/"unavailable-r";stub.write_text("#!/bin/sh\nexit 42\n");stub.chmod(0o700)
    run("no-mvtnorm",src,code=3,needle="mvtnorm",rscript=stub)
    stub=d/"timed-r";stub.write_text('#!/bin/sh\nif [ "$2" = "-e" ]; then exit 0; fi\nsleep 30\n');stub.chmod(0o700)
    run("worker-timeout",src,code=2,needle="timeout-seconds",rscript=stub,**{"timeout-seconds":1})
    run("singular",src,text("singular-matrix","1 1\n1 1\n"),code=2,needle="correlation")
    run("asymmetric",src,text("asymmetric-matrix","1 .1\n.2 1\n"),code=2,needle="symmetric")
    run("negative-mean",src,text("negative-mean-matrix","1 -.1\n-.1 1\n"),code=2,needle="mean off-diagonal")
    run("invalid-size",src,text("matrix-1","1\n"),code=2,needle="by 2")
    run("single-study",text("one-study","a .12 .03\n"),code=2,needle="2 through 50")
    run("above-50",text("over-study","a"+" .04 .12"*51+"\n"),code=2,needle="2 through 50")
    run("one-sided-missing",text("partial","a .1 NA .02 .03\n"),code=2,needle="NA NA")
    run("negative-standard-error",text("negative-se","s 0 -.1 0 .2\n"),code=2,needle="positive")
    run("incomplete-row",text("short-row","s .1 .6 .1 .4\nx .1 .1 .1\n"),code=2,needle="wrong number")
    o=run("numerical-omission",text("illconditioned","b .91 1e-99 -.1 .3\nid .4 .11 -.2 .12\n"),needle="omitted 1 rows")
    assert [x[0] for x in rows(o/"results.tsv")]==["id"] and "upstream_omitted_after_warning_or_error" in (o/"unreported.tsv").read_text()
    o=run("none-eligible",text("none-eligible-data","s NA NA .4 .04\n"),needle="No RE2C results were reportable")
    assert len(rows(o/"results.tsv"))==0
    o=run("duplicate-id-and-first-id-literal",text("duplicate-labels","id .12 .02 .01 .03\nid .1 .05 -.09 .04\n"))
    assert [a[0] for a in rows(o/"results.tsv")]==["id","id"]
    h=text("header","rsID beta1 se1 beta2 se2\n"+src.read_text().splitlines()[0]+"\n")
    assert len(rows(run("named-header",h)/"results.tsv"))==1
    for n in [7,8,50]:
        p=text("n"+str(n),"heterogeneous"+"".join(f" {(i%7-3)*.014:.6f} {0.013+(i%5)/900:.6f}" for i in range(n))+"\n")
        c=text("n"+str(n)+"-matrix","".join(" ".join("1" if i==j else ".15" for j in range(n))+"\n" for i in range(n)))
        direct(r,"n"+str(n),p,c)
        obs=rows(run("calibration-"+str(n),p,c)/"results.tsv");ref=rows(r/f"direct/n{n}/original.txt")
        assert len(ref)==len(obs)==1 and all(obs[0][1][k]==v for k,v in ref[0][1].items())
    vals=[float(s) for s in src.read_text().splitlines()[0].split()[1:]]
    a,b,x,y=vals;v=1/(1/b**2+1/y**2);fit=rows(r/"direct/giant2/original.txt")[0][1]
    assert abs(float(fit["LSse"])-round(v,2))<1e-10
    save(r/"ORIGINAL-DIAGNOSTICS.json",dict(status="PASS",jar_sha256=digest,controls=checks,count=len(checks),synthetic_dimension_controls=[7,8,50],variance_semantics_checked=True,scope="Cases include genuine release omission on an ill-conditioned covariance with successful process exit, validated missing-study outcomes, and original 7/8/50-study calibration with bounded numerical controls."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve(),sys.argv[3])
