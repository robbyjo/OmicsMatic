"""Compare the packaged scds command with direct, seeded scds calls on three public captures."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shlex
import subprocess


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def auc(scores, labels):
    # Hash negatives have no singlet/doublet label. Average ranks for tied predictions.
    pairs=sorted((v,t=="doublet") for v,t in zip(scores,labels,strict=True) if t in {"doublet","singlet"})
    positives=sum(y for _,y in pairs)
    total=0.
    i=0
    while i<len(pairs):
        j=i+1
        while j<len(pairs) and pairs[i][0]==pairs[j][0]:
            j+=1
        total+=(i+1+j)/2*sum(y for _,y in pairs[i:j])
        i=j
    return (total-positives*(positives+1)/2)/(positives*(len(pairs)-positives))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("direct","out","jar","rscript"):
        p.add_argument("--"+arg,required=True,type=lambda x:Path(x).resolve())
    a=p.parse_args()
    a.out.mkdir()
    q={}
    for label in ("chcl","pbmc-1A-dm","nuc-MULTI"):
        data=a.direct/label
        truth=rows(data/"truth.tsv")
        ids=[r["cell"] for r in truth]
        labels=[r["truth"] for r in truth]
        cases=[("default","hybrid","estimate",500,0,"tune",1),("native","cxds","none",500,0,"tune",1)]
        if label=="chcl":
            cases += [("cx-est","cxds","estimate",64,1,"tune",1),("fixed","bcds","estimate",64,0,"8",0.75),
                      ("cutoff","cxds","0.5",64,1,"tune",1)]
        report={}
        for name,method,call,ntop,bin_threshold,rounds,ratio in cases:
            dest=a.out/(label+"-"+name)
            cmd=["java","-Xmx4g","-jar",str(a.jar),"scds","--sample",label,"--out",str(dest),"--matrix",str(data/"matrix.mtx"),
                 "--features",str(data/"features.tsv"),"--barcodes",str(data/"barcodes.tsv"),"--method",method,"--calls",call,
                 "--ntop",str(ntop),"--seed","73"]
            if method!="bcds":
                cmd+=["--bin-threshold",str(bin_threshold)]
            if method!="cxds":
                cmd+=["--rounds",rounds,"--simulation-ratio",str(ratio)]
            if method!="cxds" or call=="estimate":
                cmd+=["--rscript",str(a.rscript)]
            else:
                # Demonstrate that the native operation needs neither R nor a working adapter.
                cmd+=["--rscript",str(a.out/"unavailable")]
            proc=subprocess.run(cmd,capture_output=True,text=True)
            if proc.returncode:
                log=dest/"upstream.stderr.log"
                raise RuntimeError(proc.stderr+(log.read_text()[-1400:] if log.exists() else ""))
            expected_name={"native":"default","cutoff":"cx-est"}.get(name,name)
            expected=rows(data/(expected_name+".tsv"))
            got=rows(dest/"scores.tsv")
            assert ids==[r["barcode"] for r in got]==[r["cell"] for r in expected]
            assert all(r["sample"]==label for r in got)
            errors={}
            for key in (("cxds","bcds","hybrid") if method=="hybrid" else (method,)):
                diffs=[abs(float(g[key])-float(e[key])) for g,e in zip(got,expected,strict=True)]
                assert all(math.isclose(float(g[key]),float(e[key]),rel_tol=1e-9,abs_tol=1e-8)
                           for g,e in zip(got,expected,strict=True)),(label,name,key,max(diffs))
                errors[key]=max(diffs)
            calls=None
            if call!="none":
                exp=[r["doublet"]=="TRUE" if call=="estimate" else float(r[method])>=float(call) for r in expected]
                assert [r["doublet"]=="true" for r in got]==exp
                assert (dest/"kept-barcodes.tsv").read_text().splitlines()==[id_ for id_,flag in zip(ids,exp) if not flag]
                calls=sum(exp)
                if call=="estimate":
                    adapter=rows(dest/"thresholds.tsv")
                    # R write.table with row.names=TRUE omits the row-name header; read rows directly.
                    with (data/(expected_name+"-thresholds.tsv")).open() as stream:
                        direct=[s.rstrip().split("\t") for s in stream][1:]
                    assert [s[0] for s in direct]==[r["criterion"] for r in adapter]
                    for dr,ar in zip(direct,adapter,strict=True):
                        assert all(math.isclose(float(v),float(ar[k]),rel_tol=1e-10,abs_tol=1e-10) for v,k in zip(dr[1:],("number","threshold","fnr"),strict=True))
            else:
                assert all(r["doublet"]=="NA" for r in got) and not (dest/"kept-barcodes.tsv").exists()
            report[name]=dict(maximum_absolute_score_difference=errors,called_doublets=calls,
                              experimental_label_auroc=auc([float(r["score"]) for r in got],labels))
            print(label,name,len(got),calls,flush=True)
        q[label]=dict(cells=len(ids),features=len((data/"features.tsv").read_text().splitlines()),
                      labels={k:labels.count(k) for k in sorted(set(labels))},comparisons=report)
    # Forward a genuine upstream fit and add a diagnostic solely to exercise warning publication.
    shim=a.out/"warning-rscript"
    shim.write_text("#!/bin/sh\necho 'Warning: reporting control' >&2\nexec "+shlex.quote(str(a.rscript))+' "$@"\n')
    shim.chmod(0o700)
    data=a.direct/"chcl"
    command=["java","-Xmx2g","-jar",str(a.jar),"scds","--sample","control","--matrix",str(data/"matrix.mtx"),
             "--features",str(data/"features.tsv"),"--barcodes",str(data/"barcodes.tsv"),"--method","bcds",
             "--calls","none","--ntop","64","--rounds","8"]
    dest=a.out/"warning"
    run=subprocess.run(command+["--out",str(dest),"--rscript",str(shim)],capture_output=True,text=True)
    assert run.returncode==0 and "WARNING:" in run.stderr and "upstream.stderr.log" in (dest/"WARNINGS.md").read_text()
    dest=a.out/"missing"
    run=subprocess.run(command+["--out",str(dest),"--rscript",str(a.out/"absent")],capture_output=True,text=True)
    assert run.returncode==3 and "SKIPPED:" in run.stderr and not (dest/"scores.tsv").exists()
    dest=a.out/"failed"
    run=subprocess.run(command+["--out",str(dest),"--rscript",str(a.rscript),"--simulation-ratio","0"],capture_output=True,text=True)
    assert run.returncode==2 and "ERROR:" in run.stderr and not (dest/"scores.tsv").exists()
    q["controls"]={"original_warning_prominent":True,"missing_runtime_exit":3,"invalid_input_exit":2}
    with a.jar.open("rb") as f:q["jar_sha256"]=hashlib.file_digest(f,"sha256").hexdigest()
    (a.out/"QUALIFICATION.json").write_text(json.dumps(q,indent=2)+"\n")


if __name__=="__main__":
    main()
