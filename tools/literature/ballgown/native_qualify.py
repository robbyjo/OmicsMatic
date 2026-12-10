"""Look up every reference row and compare native Ballgown expression to two original R releases."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

MODES = {"gene":["FPKM"],"transcript":["FPKM","cov"],
         "exon":["rcount","ucount","mrcount","cov","cov_sd","mcov","mcov_sd"],
         "intron":["rcount","ucount","mrcount"]}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def load(path):
    with path.open(newline="") as f:
        return list(csv.reader(f,delimiter="\t"))


def metrics(ref, actual):
    expected, got = load(ref),load(actual)
    assert len(expected)==len(got) and expected[0]==got[0],(ref,"shape or header")
    finite = missing = 0
    abs_max = scaled_max = 0.0
    for x,y in zip(expected[1:],got[1:],strict=True):
        assert x[0]==y[0] and len(x)==len(y)==len(expected[0]),(ref,"feature/sample order",x[0],y[0])
        for l,r in zip(x[1:],y[1:],strict=True):
            if l=="NA":
                assert r=="NA",(ref,x[0],l,r)
                missing+=1
            else:
                a,b=float(l),float(r)
                assert math.isfinite(a) and math.isfinite(b),(a,b)
                diff=abs(a-b)
                scaled=diff/max(1,abs(a))
                assert scaled<1e-12,(ref,x[0],a,b)
                abs_max=max(abs_max,diff)
                scaled_max=max(scaled_max,scaled)
                finite+=1
    return dict(rows=len(expected)-1,samples=len(expected[0])-1,finite=finite,missing=missing,
                max_abs=abs_max,max_scaled=scaled_max,reference_sha256=sha(ref))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","stage","out"):
        p.add_argument("--"+name,type=Path,required=True)
    args=p.parse_args()
    args.out.mkdir()
    base=["java","-jar",str(args.jar.resolve()),"ballgown","expression"]
    cases={}
    for design in ("overlap","package"):
        result={}
        cases[design]=result
        for feature, measures in MODES.items():
            for m in measures:
                label=feature+"."+m
                folder=args.out/(design+"-"+label)
                req=[*base,"--samples",str(args.stage/"controls"/(design+".tsv")),"--feature",feature,
                     "--measure",m,"--out",str(folder)]
                proc=subprocess.run(req,capture_output=True,text=True)
                assert proc.returncode==0,(design,label,proc.stderr)
                values=folder/"expression.tsv"
                checks={}
                for release,short in (("2.36.0","236"),("2.46.0","246")):
                    ref=args.stage/("ref-"+short+"-"+design)/(label+".tsv")
                    checks[release]=metrics(ref,values)
                result[label]={"releases":checks,"matrix_sha256":sha(values)}
                if design=="overlap" and feature=="gene":
                    observed=load(values)
                    assert observed[1][0]=="G" and observed[2]==["G2","NA","0.0"]
                    # Independently reduce the original 1-based inclusive exon geometries.
                    # Plus contributes [1,14] and [31,40], minus and '*' each contribute [1,10].
                    assert max(abs(float(v)-w/44) for v,w in zip(observed[1][1:],(230,250),strict=True))<1e-14
                    features=load(folder/"features.tsv")
                    assert features[1]==["G","4","44"] and features[2]==["G2","1","21"]
                    assert "linked exon widths" in (folder/"WARNINGS.md").read_text()
    control=args.stage/"controls"/"overlap.tsv"
    negatives={}
    for label,params,expected in [
        ("undefined-gene-cov",["--samples",str(control),"--feature","gene","--measure","cov"],2),
        ("missing-measure",["--samples",str(control),"--feature","transcript","--measure","TPM"],2),
        ("absent-table-family",["--samples",str(args.out/"unrestored.tsv")],3)]:
        dest=args.out/label
        proc=subprocess.run([*base,*params,"--out",str(dest)],capture_output=True,text=True)
        assert proc.returncode==expected and not (dest/"expression.tsv").exists(),proc.stderr
        negatives[label]=dict(exit_code=expected,scientific_product=False)
    totals={k:sum(q["releases"]["2.36.0"][k] for case in cases.values() for q in case.values())
            for k in ("finite","missing")}
    rt={r:(args.stage/("ref-"+s+"-package")/"versions.txt").read_text().splitlines()
        for r,s in (("2.36.0","236"),("2.46.0","246"))}
    report=dict(status="PASS",jar_sha256=sha(args.jar),sources=rt,qualified_operations=26,original_tables=52,
                cases=cases,summary=totals,negative_controls=negatives,
                independent_exon_union=dict(bases=44,transcript_bases=[20,20,10,10],sample_numerators=[230,250]),
                scope="Study-era and current unmodified Ballgown on its documented simulated package input and a designed geometry test. P223 differential gene expression used edgeR.")
    (args.out/"NATIVE-QUALIFICATION.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(totals),sha(args.out/"NATIVE-QUALIFICATION.json"))


if __name__=="__main__":
    main()
