"""Exercise missing prerequisites, malformed inputs and real filtering in the final packaged app."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

def main(d,jar,out):
    out.mkdir(exist_ok=True)
    py=Path.home()/".local/opt/omicsmatic/popv/0.2.2/bin/python"
    query=d/"mouse-query.h5ad"
    ref=d/"mouse-reference.h5ad"
    preprocessing="""import anndata as ad
import sys
from pathlib import Path
q=ad.read_h5ad(sys.argv[1]); q.X=q.X.tolil(); q.X[0,:]=0; q.X=q.X.tocsr(); q.write_h5ad(sys.argv[2])
"""
    subprocess.run([py,"-c",preprocessing,query,out/"one-zero.h5ad"],check=True)
    (out/"wrong.h5ad").write_text("This is a controlled invalid H5AD.")
    root=["java","-jar",str(jar),"popv","original"]
    train=["--reference",str(ref),"--reference-label","cell_type","--methods","svm","--hvg","320",
           "--cells-per-label","80","--seed","13","--cores","1"]
    controls={"missing-query":(3,["--mode","fast","--query",str(out/"absent.h5ad")]),
        "missing-models":(3,["--mode","fast","--query",str(query)]),
        "incomplete-models":(3,["--query",str(query),"--mode","fast","--methods","svm","--trained-models",str(out)]),
        "missing-runtime":(3,train+["--query",str(query),"--python",str(out/"no-python")]),
        "unknown-mode":(2,["--query",str(query),"--mode","unknown"]),
        "bad-h5ad":(2,train+["--query",str(out/"wrong.h5ad")]),
        "absent-label":(2,["--reference",str(ref),"--reference-label","missing-annotation","--query",str(query),"--methods","svm"]),
        "fast-onclass":(2,["--query",str(query),"--mode","fast","--ontology",str(py.parent.parent/"ontology"),"--trained-models",str(d/"co-trained-models"),"--methods","onclass"]),
        "filtered-query":(0,train+["--query",str(out/"one-zero.h5ad")])}
    report={}
    for key,(code,args) in controls.items():
        if "--python" not in args:args+=["--python",str(py)]
        dest=out/key
        result=subprocess.run(root+args+["--out",str(dest)],capture_output=True,text=True)
        assert result.returncode==code,(key,result.returncode,result.stderr)
        assert (dest/"WARNINGS.md").is_file(),key
        assert (dest/"predictions.tsv").is_file()==(code==0)
        msg=(dest/"WARNINGS.md").read_text()
        assert ("SKIP3" if code==3 else "FAIL2" if code==2 else "WARNING") in msg
        report[key]={"exit_code":code,"prominent_diagnostic":True,"predictions_published":code==0}
        if key=="filtered-query":
            with (dest/"query-status.tsv").open() as f:rows=list(csv.DictReader(f,delimiter="\t"))
            assert sum(r["status"]=="filtered" for r in rows)==1
            report[key]["correct_filtered_count"]=1
    with jar.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    (out/"ORIGINAL-DIAGNOSTICS.json").write_text(json.dumps(dict(status="PASS",jar_sha256=sha,controls=report),indent=2)+"\n")
if __name__=="__main__":main(*map(Path,sys.argv[1:4]))
