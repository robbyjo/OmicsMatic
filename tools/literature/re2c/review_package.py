"""Check two published overlap cohorts against original RE2C and independent full-precision GLS."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--sha256",required=True)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    jar=a.jar.resolve()
    with jar.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest()==a.sha256
    root=a.root.resolve()
    dest=a.out.resolve()
    dest.mkdir()
    def run(op, *args):
        proc=subprocess.run(["java","-Xmx512m","-jar",str(jar),"re2c",op,*map(str,args)],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if proc.returncode:
            raise RuntimeError(proc.stdout)
    d=json.loads((root/"REVIEW-DIRECT.json").read_text())
    summary=dict(status="PASS",jar_sha256=a.sha256,settings={},numeric_cells_compared=0,original_result_cells_compared=0)
    for cohort in ["neuro","wtccc"]:
        path=root/cohort
        od=dest/(cohort+"-overlap")
        run("overlap-correlation","--studies",path/"studies.tsv","--overlap",path/"overlap.tsv","--out",od)
        matrix=[[float(v) for v in l.split()] for l in (od/"correlation.tsv").read_text().splitlines()]
        assert len(matrix)==2 and matrix[0][0]==matrix[1][1]==1 and matrix[0][1]==matrix[1][0] and abs(matrix[0][1]-d[cohort]["correlation"])<1e-14
        for name,cm in [("correlated",od/"correlation.tsv"),("independent",path/"identity.txt")]:
            key=cohort+"-"+name
            aout=dest/key
            run("lin-sullivan","--input",path/"input.tsv","--correlation",cm,"--out",aout)
            vals=table(aout/"results.tsv")
            expected=table(path/(name+".tsv"))
            fields="beta variance se z p q q_df q_p".split()
            assert len(vals)==len(expected)==d[cohort]["rows"]
            deviations={k:0. for k in fields}
            tails={k:0. for k in ["p","q_p"]}
            for r,s in zip(vals,expected):
                assert r["variant"]==s["variant"] and int(r["studies"])==2
                for k in fields:
                    x,y=float(r[k]),float(s[k])
                    deviations[k]=max(deviations[k],abs(x-y))
                    if k in tails:
                        tails[k]=max(tails[k],abs(math.log10(x)-math.log10(y)))
                        assert tails[k]<1e-10
                    else:
                        assert math.isclose(x,y,rel_tol=3e-12,abs_tol=1e-12)
            orig=dest/(key+"-original")
            run("original","--input",path/"input.tsv","--correlation",path/("cor.txt" if name=="correlated" else "identity.txt"),
                "--source",a.source.resolve(),"--rscript","/usr/bin/Rscript","--out",orig)
            actual=table(orig/"results.tsv")
            unmodified=[l.split() for l in (path/("original-"+name+".txt")).read_text().splitlines()]
            header=unmodified[0]
            assert len(actual)==len(vals)==len(unmodified)-1 and [k for k in actual[0] if k in header]==header
            missing = set(actual[0])-set(header)
            assert missing.issubset({"I2","Q","Qp"}) and all(v[k]=="NA" for k in missing for v in actual)
            for x,y in zip(actual,unmodified[1:]):
                assert x[header[0]]==y[0]
                assert all(float(x[k])==float(v) for k,v in zip(header[1:],y[1:]))
            summary["settings"][key]=dict(rows=len(vals),reported_input_correlation=matrix[0][1] if name=="correlated" else 0,
                max_abs_native_vs_scipy=deviations,max_abs_log10_probability=tails,original_report_fields=header,
                native_fields_compared=len(vals)*len(fields),original_output_numeric_fields_compared=len(vals)*(len(header)-1))
            summary["numeric_cells_compared"]+=len(vals)*len(fields)
            summary["original_result_cells_compared"]+=len(vals)*(len(header)-1)
    (dest/"REVIEW-PACKAGE.json").write_text(json.dumps(summary,indent=2)+"\n")


if __name__=="__main__":
    main()
