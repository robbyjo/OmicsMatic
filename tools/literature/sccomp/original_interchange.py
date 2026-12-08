"""Send actual full-model coefficient draws directly to the packaged native posterior-test command."""
import csv
import math
from pathlib import Path
import subprocess as sp
import sys
from original_runtime import save,sha

def main(r,jar,expected):
    assert sha(jar)==expected
    cases=[]
    profiles=[]
    for n in ["base","paper"]:
        profiles.extend(__import__("json").loads((r/(n+"-comparison.json")).read_text())["profiles"])
    for p in profiles:
        name=p["name"];prefix="paper" if name.startswith("p145-") else "base"
        fit=r/(prefix+"-"+name);out=r/("interchange-"+name)
        with (r/("interchange-"+name+".log")).open("w") as log:
            sp.run(["java","-jar",jar,"sccomp","posterior-test","--draws",fit/"posterior-draws.tsv.gz","--out",out],stdout=log,stderr=sp.STDOUT,check=True)
        with (fit/"results.tsv").open() as f:
            source={(row["cell_group"],row["parameter"]):row for row in csv.DictReader(f,delimiter="\t")}
        n=0;maximum=0
        with (out/"tests.tsv").open() as f:
            for row in csv.DictReader(f,delimiter="\t"):
                raw=source[(row["cell_group"],row["parameter"])]
                c="c_" if row["component"]=="composition" else "v_"
                for col in ["lower","effect","upper","pH0","FDR"]:
                    difference=abs(float(row[col])-float(raw[c+col]))
                    assert math.isfinite(difference) and difference < 5e-12,(name,col,difference)
                    maximum=max(maximum,difference);n+=1
        cases.append(dict(profile=name,compared_statistics=n,max_abs_difference=maximum))
    save(r/"ORIGINAL-COMPARISON.json",dict(status="PASS",jar_sha256=expected,profiles=profiles,direct_export_to_native=cases,
        scope="Independent unmodified R/Stan runs and actual packaged workflows with conditional count or proportion likelihood, moved-fit restoration and numerical posterior-export interoperability. P228 and P145 are sensitivities on available data."))
if __name__=="__main__":main(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])
