#!/usr/bin/env python3
"""Compare complete original ggplot2 layers and graphics against independently constructed R plots."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

SURVIVAL_SHA = "9a4c0a35d86c64ec5a6e6cf179ab22dcffb5ce1d313d2880a09f1e53422699d7"
def digest(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def args_for(case, work):
    simple = {
        "log1p_domain": ("offset","point","n","hgb",["--x-transform","log1p"]),
        "secondary": ("clinical","bar","sex",None,["--fill","dxyr","--fill-type","factor","--position","fill",
            "--secondary-y-factor","1500","--secondary-y-label","Cells","--secondary-y-breaks","0,300,600,900,1200,1500"]),
        "box": ("clinical","boxplot","sex","hgb",["--fill","sex","--facet","sex"]),
        "point_log": ("clinical","point","creat","hgb",["--colour","sex","--x-transform","log10","--x-limits",".4,4"]),
        "line": ("averages","line","decade","hgb",["--colour","sex","--group","sex"]),
        "step": ("averages","step","decade","hgb",["--colour","sex","--group","sex"]),
        "tile": ("averages","tile","decade","sex",["--fill","hgb","--fill-low","#FFFFFF","--fill-high","#447241","--tile-border","#FFFFFF"]),
        "col": ("averages","col","decade","hgb",["--fill","sex","--position","stack"]),
        "violin": ("clinical","violin","sex","hgb",["--fill","sex"]),
        "density": ("clinical","density","hgb",None,["--colour","sex"]),
        "density2d": ("clinical","density2d","creat","hgb",[]),
        "smooth_lm": ("clinical","smooth","age","hgb",["--smooth-method","lm","--colour","sex"]),
        "smooth_loess": ("clinical","smooth","age","hgb",["--smooth-method","loess","--colour","sex"]),
        "intervals": ("ranges","point","age","hgb",["--colour","sex","--xmin","alo","--xmax","ahi","--ymin","hlo","--ymax","hhi"]),
        "palette": ("averages","point","decade","hgb",["--colour","sex","--colour-levels","M,F","--colour-values","#447241,#112233"]),
    }
    if case=="bars_points":
        return ["--layers",str(work/"layers.tsv"),"--x-levels","M,F","--fill-type","factor"]
    data,geom,x,y,opts=simple[case]
    return ["--input",str(work/(data+".tsv")),"--geom",geom,"--x",x]+(["--y",y] if y else [])+opts

def rows(p):
    with p.open(newline="") as f:
        reader=csv.DictReader(f,delimiter="\t")
        return reader.fieldnames,list(reader)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--survival-archive",type=Path,required=True)
    p.add_argument("--rscript",required=True)
    p.add_argument("--library",type=Path)
    p.add_argument("--release",choices=("3.4.2","4.0.3"),required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--java",default="java")
    a=p.parse_args()
    if a.out.exists() or a.work.exists():p.error("Choose new work and receipt paths")
    if digest(a.survival_archive)!=SURVIVAL_SHA:raise ValueError("Public original clinical archive hash differs")
    work=a.work.resolve();work.mkdir(parents=True)
    driver=Path(__file__).with_name("original_controls.R").resolve()
    env=os.environ.copy()
    if a.library:env["R_LIBS_USER"]=str(a.library.resolve())
    r=[a.rscript,"--vanilla",str(driver)]
    result={"ggplot2_version":a.release,"source_data":"Public survival::mgus2, archived survival 3.8-6",
            "source_archive_sha256":SURVIVAL_SHA,"jar_sha256":digest(a.jar),"driver_sha256":digest(driver),
            "source_rows":1384,"missing_hgb":13,"cases":{}}
    subprocess.run(r+["prepare",str(work),str(a.survival_archive.resolve())],check=True,env=env)
    (work/"layers.tsv").write_text("geom\tinput\tx\ty\tcolour\tfill\tgroup\tposition\n"
        "bar\tclinical.tsv\tsex\t\t\tdxyr\t\tfill\npoint\taverages.tsv\tsex\thgb\t\t\t\t\n")
    result["prepared_sha256"]={f.name:digest(f) for f in work.glob("*.tsv")}
    for case in ("box","point_log","line","step","tile","col","violin","density","density2d","smooth_lm","smooth_loess",
                 "bars_points","intervals","palette","log1p_domain","secondary"):
        original=work/(case+"-direct"); actual=work/(case+"-packaged")
        with (work/(case+".log")).open("w") as log:
            subprocess.run(r+["direct",str(work),case,str(original)],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
            cmd=[a.java,"-jar",str(a.jar.resolve()),"ggplot2","render-original",*args_for(case,work),
                 "--rscript",a.rscript,"--require-version",a.release,"--out",str(actual)]
            if a.library:cmd+=["--library",str(a.library.resolve())]
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        expected=sorted(original.glob("layer-*.tsv"))
        if len(expected)!=len(list(actual.glob("layer-*.tsv"))):raise ValueError("Layer count differs: "+case)
        layers=[]
        for source in [*expected,original/"panels.tsv",*original.glob("secondary-axis.tsv")]:
            h1,r1=rows(source);h2,r2=rows(actual/source.name)
            if len(set(h1))!=len(h1) or len(set(h2))!=len(h2) or set(h1)!=set(h2) or len(r1)!=len(r2):
                raise ValueError("Row count or named fields differ: "+case+" "+source.name)
            delta=0
            for i,(u,v) in enumerate(zip(r1,r2)):
                for key in h1:
                    if u[key]==v[key]:continue
                    try:
                        x=float(u[key]);y=float(v[key])
                        if not math.isclose(x,y,abs_tol=1e-12,rel_tol=1e-12):raise ValueError()
                        delta=max(delta,abs(x-y))
                    except ValueError:
                        raise ValueError(f"{case} {source.name} row {i+1} column {key} differs: {u[key]} / {v[key]}") from None
            layers.append({"table":source.name,"rows":len(r1),"columns":len(h1),"fields":len(r1)*len(h1),
                           "identical_bytes":digest(source)==digest(actual/source.name),"same_column_order":h1==h2,"max_abs_numeric_difference":delta})
        if case=="log1p_domain":
            _,inputs=rows(work/"offset.tsv");_,built=rows(actual/"layer.tsv")
            observed={}
            for data,item in zip(inputs,built):
                n=float(data["n"])
                if n < -1:assert item["x"]=="NA";observed["below_minus_one"]="NA"
                elif n == -1:assert item["x"]=="-Inf";observed["minus_one"]="-Inf"
                else:
                    assert math.isclose(float(item["x"]),math.log1p(n),rel_tol=1e-13,abs_tol=1e-13)
                    observed["positive" if n>0 else "zero"]="log1p(n)" if n>0 else "0"
            assert len(observed)==4 and (actual/"WARNINGS.md").exists()
            result["log1p_domain"]=observed
        if case=="secondary":
            _,ticks=rows(actual/"secondary-axis.tsv")
            assert [float(t["secondary_value"]) for t in ticks]==[0,300,600,900,1200,1500]
            result["secondary_ticks"]=ticks
        result["cases"][case]={"tables":layers,"direct_png_sha256":digest(original/"figure.png"),
                "adapted_png_identical_bytes":digest(original/"figure.png")==digest(actual/"figure.png"),
                "adapter_status":json.loads((actual/"analysis-status.json").read_text()),
                "R_warnings":(actual/"upstream-warnings.txt").read_text().splitlines() if (actual/"upstream-warnings.txt").exists() else []}
    result["cases_passed"]=len(result["cases"])
    result["runtime"]=rows(work/"box-packaged/runtime.tsv")[1]
    for row in result["runtime"]:row.pop("path")
    a.out.write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf8")

if __name__=="__main__":
    main()
