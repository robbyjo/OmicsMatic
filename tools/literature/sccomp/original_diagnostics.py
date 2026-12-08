"""Exercise the released application's admission, scientific warning, and recovery paths on the private host."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import subprocess as sp
from original_runtime import R,environment,save,sha

def main(r,jar,expected,mouse=False):
    assert sha(jar)==expected
    root=(r/"mouse" if mouse else r)/"diagnostics"
    root.mkdir()
    def table(name,header,rows):
        p=root/(name+".tsv")
        with p.open("w") as stream:csv.writer(stream,delimiter="\t",lineterminator="\n").writerows([header,*rows])
        return p
    base=r/("mouse/counts.tsv" if mouse else "human/p228.tsv")
    counts=list(csv.reader(base.open(),delimiter="\t"))
    header,rows=counts[0],counts[1:]
    def change(index,column,value):
        copy=[x[:] for x in rows]
        copy[index][header.index(column)]=value
        return copy
    cells=table("missing-pair",header,rows[1:])
    dup=table("duplicate",header,rows+[rows[0]])
    frac=table("fractional",header,change(0,"count","0.125"))
    cov=table("covariate",header,change(0,"condition","inconsistent"))
    ones=table("binary",header,[[("1" if k=="count" else x) for k,x in zip(header,row)] for row in rows])
    props=list(csv.reader((r/("mouse/proportions.tsv" if mouse else "human/kang-proportions.tsv")).open(),delimiter="\t"))
    ph,pr=props[0],props[1:]
    amt=ph.index("proportion")
    unit=[x[:] for x in pr]
    chosen=unit[0][0]
    for i,row in enumerate(unit):
        if row[0]==chosen:row[amt]="1" if i==0 else "0"
    unit=table("unit-boundary",ph,unit)
    zero=[x[:] for x in pr]; zero[1][amt]=repr(float(zero[1][amt])+float(zero[0][amt]));zero[0][amt]="0"
    zero=table("zero-boundary",ph,zero)
    bad=[x[:] for x in pr];bad[0][amt]="0.999999";bad=table("wrong-total",ph,bad)
    nan=[x[:] for x in pr];nan[0][amt]="NaN";nan=table("nonfinite",ph,nan)
    cases=[("absent-counts",["--counts",root/"absent"],3),("missing-runtime",["--counts",base,"--rscript",root/"absent-R"],3),
           ("missing-stan",["--counts",base,"--cmdstan",root/"absent"],3),("missing-library",["--counts",base,"--r-library",root/"absent"],3),
           ("missing-sample-group",["--counts",cells],2),("duplicate-sample-group",["--counts",dup],2),
           ("fractional-count",["--counts",frac],2),("binary-count-likelihood",["--counts",ones],2),
           ("within-sample-covariate",["--counts",cov],2),("unknown-formula-column",["--counts",base,"--composition","~absent"],2),
           ("invalid-formula-function",["--counts",base,"--composition","~sqrt(count)"],2),
           ("wrong-proportion-total",["--proportions",bad],2),("nonfinite-proportion",["--proportions",nan],2),
           ("ambiguous-abundance-scale",["--counts",base,"--proportions",bad],2),
           ("timeout",["--counts",base,"--timeout-seconds","1"],2)]
    for name,p in (("exact-unit-boundary",unit),("single-zero-boundary",zero)):
        direct=root/(name+"-direct")
        with (root/(name+"-source.log")).open("w") as log:
            rc=sp.run([R,"--vanilla",r/"original_direct.R",p,direct,"~condition","~1","hmc","FALSE","1"],env=environment(),cwd=r,
                      stdout=log,stderr=sp.STDOUT,timeout=300).returncode
        cases.append((name,["--proportions",p,"--method","hmc","--seed","719","--cores","1",
                            "--max-sampling-iterations","1000"],0 if rc==0 else 2))
    def run(case):
        name,args,status=case;direc=root/name
        with (root/(name+".log")).open("w") as log:
            rc=sp.run(["java","-jar",jar,"sccomp","original",*args,"--out",direc],env=environment(),cwd=root,
                      stdout=log,stderr=sp.STDOUT,timeout=480).returncode
        assert rc==status,(name,rc,status)
        warn=(direc/"WARNINGS.md").read_text()
        if rc:
            assert ("SKIP3" if rc==3 else "FAIL2") in warn and not (direc/"results.tsv").exists()
        else:
            assert (direc/"results.tsv").read_bytes()==(root/(name+"-direct")/"source-test.tsv").read_bytes()
            assert "zero input proportions" in warn
        return dict(case=name,exit_code=rc,source_agreement=name in ("single-zero-boundary","exact-unit-boundary"),
                    scientific_output=(direc/"results.tsv").is_file(),warning_report=True)
    with ThreadPoolExecutor(3) as pool:records=list(pool.map(run,cases))
    save(r/("ORIGINAL-MOUSE-DIAGNOSTICS.json" if mouse else "ORIGINAL-DIAGNOSTICS.json"),dict(status="PASS",taxon="Mus musculus" if mouse else "Homo sapiens",jar_sha256=expected,cases=records))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("expected")
    p.add_argument("--mouse",action="store_true")
    a=p.parse_args();main(a.root,a.jar,a.expected,a.mouse)
