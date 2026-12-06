"""Compare the native normal entry against hdp's saved posterior slots and coda HPD controls."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8",newline="") as stream:
        return list(csv.reader(stream,delimiter="\t"))


def compare_table(expected,observed,keys):
    a,b=rows(expected),rows(observed)
    assert a[0]==b[0] and len(a)==len(b)
    pairs=nonfinite=zero=single=0
    diff=0.0
    for left,right in zip(a[1:],b[1:]):
        assert left[:keys]==right[:keys] and len(left)==len(right)==len(a[0])
        if keys==3:
            zero+=left[2]=="0"
            single+=left[2]=="1"
        for j,(x,y) in enumerate(zip(left[keys:],right[keys:])):
            x,y=float(x),float(y)
            if math.isnan(x) or math.isnan(y):
                assert math.isnan(x) and math.isnan(y)
                nonfinite+=1
            else:
                error=abs(x-y)
                assert error <= (2e-14 if keys==3 and j==0 else 1e-14),(left[:keys],a[0][keys+j],x,y)
                diff=max(diff,error)
                pairs+=1
    return dict(rows=len(a)-1, ordered_labels_and_valid_draws_exact=True, finite_values=pairs, matching_undefined=nonfinite,
                zero_valid_draw_rows=zero, single_valid_draw_rows=single, maximum_absolute_error=diff)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--extracted",type=Path,required=True,help="Original 300-sample public mut_example_multi extracted RDS")
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--java",default="java")
    p.add_argument("--library",type=Path,required=True)
    p.add_argument("--r-driver",type=Path,default=Path(__file__).with_name("native_export.R"))
    p.add_argument("--scratch",type=Path)
    a=p.parse_args()
    env=dict(os.environ,R_LIBS_USER=str(a.library.resolve()))
    result=dict(status="PASS",jar_sha256=checksum(a.jar),original_source_commit="c78989b537a3b1c677a10df6c23725dca10bdac5",
                cases={})
    with tempfile.TemporaryDirectory(dir=a.scratch,prefix="hdp-native-") as temp:
        for name,source in (("coda_edges","edges"),("public_300_sample_posterior",str(a.extracted.resolve()))):
            w=Path(temp)/name
            w.mkdir()
            subprocess.run([a.rscript,"--vanilla",str(a.r_driver),source,str(w)],env=env,check=True)
            product=w/"native"
            run=subprocess.run([a.java,"-jar",str(a.jar.resolve()),"hdp","summarize","--category-counts",str(w/"category-counts.tsv.gz"),
                                "--dp-counts",str(w/"dp-counts.tsv.gz"),"--out",str(product)],capture_output=True,text=True)
            if run.returncode:
                raise RuntimeError(f"Native summarization failed ({run.returncode}): "+run.stderr[-400:])
            r={k:compare_table(w/(k+"-direct.tsv"),product/(k+"-distributions.tsv"),3) for k in ("category","dp")}
            r["summary"]=compare_table(w/"summary-direct.tsv",product/"summary.tsv",2)
            h,values=rows(w/"summary-direct.tsv")
            r["draws"],r["extracted_components"],r["proportion_explained"]=int(values[0]),int(values[1]),float(values[2])
            result["cases"][name]=r
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
