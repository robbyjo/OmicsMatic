"""Check sparse rare-variant LD at the reported cohort sample count using generated genotypes."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np


def run(jar, temp):
    # Generated genotypes have no connection to any participant or study allele.
    n=390865
    index=np.arange(n)
    divisors=[61,67,71,73,79,83,89,97,101,103,107,109]
    x=np.column_stack([((index+j)%d==0).astype(np.int8) + ((index+2*j)%(d*d)==0)
                       for j,d in enumerate(divisors)])
    x[:,1]=2-x[:,1]
    x[:,2]=2-x[:,0]
    names=["v"+str(i+1) for i in range(x.shape[1])]
    table=temp/"generated.tsv"
    with table.open("w") as stream:
        stream.write("id\t"+"\t".join(names)+"\n")
        for i,row in enumerate(x):
            stream.write(str(i)+"\t"+"\t".join(map(str,row))+"\n")
    started=time.monotonic()
    target=temp/"native"
    p=subprocess.run(["java","-Xmx768m","-jar",str(jar),"numpy","gene-ld","--input",str(table),
                      "--out",str(target),"--no-config","--no-log"],capture_output=True,text=True)
    if p.returncode:
        raise ValueError(p.stderr[-1100:])
    elapsed=time.monotonic()-started
    with (target/"ld.tsv").open() as stream:
        mat=np.array([r[1:] for r in list(csv.reader(stream,delimiter="\t"))[1:]],dtype=float)
    with (target/"frequencies.tsv").open() as stream:
        freq=list(csv.DictReader(stream,delimiter="\t"))
    f=x.mean(axis=0)/2
    m=np.minimum(f,1-f)
    r=np.corrcoef(x.T)
    error_freq=float(np.max(np.abs([float(z["counted_af"]) for z in freq]-f)))
    error_maf=float(np.max(np.abs([float(z["maf"]) for z in freq]-m)))
    difference=float(np.max(np.abs(mat-r)))
    assert difference<1e-11 and error_freq<1e-14 and error_maf<1e-14
    assert float(abs(mat[0,2]+1))<1e-12 and all(int(z["n_called"])==n for z in freq)
    return dict(status="PASS",source="generated sparse diploid dosages; one exact allele reversal",persons=n,variants=len(names),
                signed_ld_cells=int(r.size),max_counted_af_difference=error_freq,max_maf_difference=error_maf,
                max_signed_ld_difference=difference,java_elapsed_seconds=round(elapsed,3),java_max_heap_mib=768,
                numpy=np.__version__,jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("jar",type=Path)
    p.add_argument("result",type=Path)
    args=p.parse_args()
    assert np.__version__=="1.23.5"
    with tempfile.TemporaryDirectory(dir=args.result.parent) as work:
        result=run(args.jar,Path(work))
    args.result.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
