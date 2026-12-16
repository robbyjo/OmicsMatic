"""Public matrix comparison for the three thyroid runs. Keep the generated files private."""
import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import tarfile
import urllib.request

url="https://zenodo.org/api/records/13752870/files/supplementary_data_2.tar/content"
source="48e168f296a2b13e2d2b7b5dce6763a40e49cc9a2d8b02272cfa45d267cb199f"
inputs={
    "MSK Primary":("msk/primary/msk_panel_thyroid_cancer_all_primary_run_data.rds","d21440830c35bedc3cd778c1ca4cccb9a10057de0bf644aa953d96ac6feba28c"),
    "DFCI Primary":("dfci/primary/dfci_panel_thyroid_cancer_all_primary_run_data.rds","9e37a4c7aa4dd773e48f703e5b09b2cd54258fd9c3c3e1e62d820131ab7a3e9e"),
    "TCGA":("tcga/tcga_THPA_run_data.rds","d18fe6422caf62413b07bddbda52f2f2ef5b43e20c9c41c929a66b3221874bec")
}

def sha(data):
    return hashlib.sha256(data).hexdigest()

def read(f):
    with f.open(encoding="utf8",newline="") as h:
        return list(csv.DictReader(h,delimiter="\t"))

def main():
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled")
    ap=argparse.ArgumentParser()
    for k in ("jar","java","rscript","work","receipt"):
        ap.add_argument("--"+k,required=True,type=Path)
    ap.add_argument("--version",required=True,choices=["0.1.6","0.0.1.3"])
    ap.add_argument("--tar",type=Path)
    p=ap.parse_args()
    os.umask(0o077)
    root=p.work.resolve()
    root.mkdir()
    if p.tar:
        b=p.tar.read_bytes()
    else:
        with urllib.request.urlopen(url,timeout=180) as f:
            b=f.read()
    assert sha(b)==source
    ref=Path(__file__).with_name("thyroid.R").resolve()
    def run(cmd,f,payload=None):
        q=subprocess.run([str(x) for x in cmd],input=payload,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                         cwd=root,timeout=1500,env=dict(os.environ,OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1"))
        if q.returncode:
            (root/f).write_bytes(q.stdout)
            raise RuntimeError(f"See private diagnostic {f}")
    counts={}
    joint=root/"combined.tsv"
    with tarfile.open(fileobj=io.BytesIO(b)) as tf:
        for cohort,(member,h) in inputs.items():
            data=tf.extractfile("supplementary_data_2/tumor_class/"+member).read()
            assert sha(data)==h
            folder=root/cohort.split()[0]
            folder.mkdir()
            run([p.rscript,"--vanilla",ref,folder,cohort,p.version],folder.name+"-R.log",data)
            result=folder/"out"
            run([p.java,"-jar",p.jar,"selectsim","fit","--rscript",p.rscript,"--provider-version",p.version,
                 "--samples",folder/"samples.tsv","--matrix-dir",folder,"--scope","tumor","--cohort",cohort,
                 "--out",result,"--no-log","--no-config"],folder.name+"-Java.log")
            expected=read(folder/"direct.tsv")
            got=read(result/"pairs.tsv")
            errors=[]
            assert len(expected)==len(got)>0
            for x,y in zip(expected,got,strict=True):
                for k,v in x.items():
                    if k in ("name","SFE_1","SFE_2","type","FDR") or v in ("NA","NaN","Inf","-Inf"):
                        assert v==y[k],k
                    else:
                        errors.append(abs(float(v)-float(y[k])))
            assert max(errors)<1e-9,max(errors)
            summary=read(result/"runs.tsv")[0]
            counts[cohort]=dict(samples=int(summary["samples"]),genes=int(summary["genes"]),pairs=len(expected),
                                retained=int(summary["retained"]),max_abs_error=max(errors),numeric_fields=len(errors))
            print(cohort,counts[cohort],flush=True)
            lines=(result/"pairs.tsv").read_text(encoding="utf8").splitlines()
            with joint.open("a",encoding="utf8") as f:
                f.write("\n".join(lines[1:] if f.tell() else lines)+"\n")
    run([p.java,"-jar",p.jar,"selectsim","replicate","--input",joint,"--out",root/"replication","--no-log","--no-config"],
        "replicate.log")
    hits=sorted([r["SFE_1"],r["SFE_2"],r["type"]] for r in read(root/"replication/replication.tsv") if r["consistent"]=="true")
    rec=dict(jar_sha256=sha(p.jar.read_bytes()),SelectSim=p.version,source_sha256=source,source=url,cohorts=counts,
             consistent=hits,permutations=1000,seed=42,reference_sha256=sha(ref.read_bytes()),
             verifier_sha256=sha(Path(__file__).read_bytes()))
    p.receipt.write_text(json.dumps(rec,indent=2)+"\n")
    print("Verified",len(hits),"consistent signals in the three supplied matrices")

if __name__=="__main__":
    main()
