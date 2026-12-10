"""Compare Java scoring and merging on four complete, originally fitted human foregrounds."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open() as f:
        yield from csv.DictReader(f,delimiter="\t")


def quantify(a,b,s):
    x,y=float(a),float(b)
    assert math.isfinite(x) and math.isfinite(y)
    s["max_absolute"]=max(s["max_absolute"],abs(x-y))
    if min(x,y)>0:
        s["max_absolute_log10"]=max(s["max_absolute_log10"],abs(math.log10(x)-math.log10(y)))
    else:
        s["zero_disagreements"]+=int((x==0)!=(y==0))


def run(cmd, log):
    with log.open("w") as f:
        subprocess.run(list(map(str,cmd)),stdout=f,stderr=subprocess.STDOUT,check=True)


def main(a):
    a.out.mkdir()
    records={}
    for path in sorted(a.models.rglob("FitHiChIP.interactions_FitHiC.bed")):
        name=path.relative_to(a.models).parts[0].split("_")[1]
        assert name not in records
        out=a.out/name
        out.mkdir()
        native,merged=out/"scored",out/"merged"
        stem=[a.java,"-Xmx2g","-jar",a.jar,"fit-hichip"]
        run([*stem,"score-expected","--interactions",path,"--out",native],out/"score.log")
        run([*stem,"merge","--interactions",native/"scored.tsv","--resolution","5000",
             "--fdr","0.01","--out",merged],out/"merge.log")
        errors={key:{"max_absolute":0.,"max_absolute_log10":0.,"zero_disagreements":0}
                for key in ("p_Bias","dbinom_Bias","P-Value_Bias","Q-Value_Bias")}
        count=decisions=significant=0
        for x,y in zip(read(path),read(native/"scored.tsv"),strict=True):
            assert list(x.values())[:7]==list(y.values())[:7]
            for k,s in errors.items():
                quantify(x[k],y[k],s)
            source=float(x["Q-Value_Bias"])<.01
            decisions+=int(source!=(float(y["Q-Value_Bias"])<.01))
            significant+=int(source)
            count+=1
        assert decisions==0 and all(v["max_absolute"]<5e-11 and v["zero_disagreements"]==0 for v in errors.values()),errors
        direct,=path.parent.rglob("*MergeNearContacts.bed")
        peak_count=0
        max_merge_pq=0.
        for x,y in zip(read(direct),read(merged/"loops.tsv"),strict=True):
            assert list(x)==list(y) and len(x)==15
            for i,(v,w) in enumerate(zip(x.values(),y.values(),strict=True)):
                if i in (7,8):
                    max_merge_pq=max(max_merge_pq,abs(float(v)-float(w)))
                elif i in (0,3):
                    assert v==w,(name,i,v,w)
                else:
                    assert float(v)==float(w),(name,i,v,w)
            peak_count+=1
        assert max_merge_pq<5e-11 and peak_count>0
        records[name]={"tests":count,"significant":significant,"merged":peak_count,
            "q01_decisions_disagree":decisions,"native_original":errors,
            "max_merge_pq_abs_difference":max_merge_pq,"merged_coordinates_order_and_components_identical":True,
            "source_scored_sha256":digest(path),"source_merged_sha256":digest(direct),
            "native_scored_sha256":digest(native/"scored.tsv"),"native_merged_sha256":digest(merged/"loops.tsv")}
    assert set(records)=={"Peak2Peak","Peak2NonPeak","Peak2ALL","ALL2ALL"},records.keys()
    report={"status":"PASS","package_sha256":digest(a.jar),"driver_sha256":digest(Path(__file__)),
            "original_source":"0ea1ac21be870908c672316ffbb630189dc6fae2","resolution_bp":5000,
            "context":"Four complete original human contact foregrounds. Java scores the fitted expectations, then merges its own computed P/Q, comparing every row with the original workflow.",
            "total_tests":sum(v["tests"] for v in records.values()),
            "total_significant":sum(v["significant"] for v in records.values()),
            "total_merged":sum(v["merged"] for v in records.values()),"foregrounds":records}
    (a.out/"NATIVE-FOREGROUNDS.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report["total_tests"],report["total_significant"],report["total_merged"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for field in ("jar","models","out"):
        p.add_argument("--"+field,type=Path,required=True)
    p.add_argument("--java",default="java")
    main(p.parse_args())
