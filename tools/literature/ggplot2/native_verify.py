"""Check ordered numerical and categorical layer data from native Java vs direct ggplot_build."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

CASES={
    "box":("swiss","boxplot",["--x","agri","--y","fertility","--fill","religion","--facet","mort"]),
    "box_edge":("edge","boxplot",["--x","x","--y","y"]),
    "box_limits":("swiss","boxplot",["--x","religion","--y","fertility","--y-transform","log10","--y-limits","48,82"]),
    "point_log1p":("raw_counts","point",["--x","raw_x","--y","raw_y","--x-transform","log1p","--y-transform","log1p"]),
    "point":("swiss","point",["--x","education","--y","fertility","--colour","religion","--facet","agri"]),
    "line":("swiss","line",["--x","education","--y","fertility","--group","religion","--facet","agri","--x-transform","log2"]),
    "step":("swiss","step",["--x","education","--y","fertility","--group","religion","--facet","agri"]),
    "tile":("tiles","tile",["--x","agri","--y","religion","--fill","fertility","--fill-low","white","--fill-high","#447241","--tile-border","white"]),
    "violin":("swiss","violin",["--x","religion","--y","fertility"]),
    "density":("swiss","density",["--x","fertility","--colour","religion","--facet","agri"]),
}
FIELDS={"boxplot":"x xmin xmax ymin lower middle upper ymax notchlower notchupper",
        "density":"x y density scaled ndensity count n","violin":"x y xmin xmax density scaled ndensity count n violinwidth quantile",
        "point":"x y","line":"x y","step":"x y","tile":"x y xmin xmax ymin ymax"}
def tsv(p):
    with p.open(encoding="utf8") as f:return list(csv.DictReader(f,delimiter="\t"))
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def colour(s):
    if s.lower()=="white":return "#FFFFFF"
    return s.upper()
def verify(a):
    cases={}
    for version in ("3.4.2","4.0.3"):
        r=a.work/("r-"+version);rr=tsv(r/"runtime.tsv")[0]
        assert rr["ggplot2"]==version and rr["rows"]=="47"
        for name,(data,geom,args) in CASES.items():
            out=a.run/(version+"-"+name)
            if not out.exists():
                command=["java","-Djava.awt.headless=true","-Xmx256m","-jar",str(a.jar),"ggplot2","render","--geom",geom,
                         "--stat-version",version,"--input",str(r/(data+".tsv")),"--out",str(out),*args]
                subprocess.run(command,capture_output=True,check=True)
            ref=tsv(r/(name+".tsv"));obs=tsv(out/"layer.tsv")
            if len(ref)!=len(obs):raise ValueError((version,name,"row count",len(ref),len(obs)))
            checks=0;maxscaled=0.;outliers=0
            for i,(x,y) in enumerate(zip(ref,obs),1):
                assert [x[k] for k in ("PANEL","group")]==[y[k] for k in ("PANEL","group")],(version,name,i,"panel/group",x["group"],y["group"])
                for k in FIELDS[geom].split():
                    if k not in x:
                        if k=="quantile" and version=="3.4.2":continue
                        raise ValueError((version,name,"missing reference field",k))
                    if x[k]=="NA" or y[k]=="NA":
                        if x[k]!=y[k]:raise ValueError((version,name,i,k,x[k],y[k]))
                    else:
                        v=float(y[k]);gold=float(x[k]);err=abs(gold-v)/(1+abs(gold))
                        if not math.isfinite(err) or err>1e-9:raise ValueError((version,name,i,k,gold,v,err))
                        maxscaled=max(maxscaled,err)
                    checks+=1
                if geom=="tile":
                    assert all(colour(x[k])==colour(y[k]) for k in ("fill","colour")),(version,name,i,x["fill"],y["fill"])
                    checks+=2
                if geom=="boxplot":
                    xx=[float(t) for t in x["outliers"].split(",") if t];yy=[float(t) for t in y["outliers"].split(",") if t]
                    assert len(xx)==len(yy) and all(math.isclose(b,c,rel_tol=1e-13,abs_tol=1e-13) for b,c in zip(xx,yy)),(version,name,i,xx,yy)
                    outliers+=len(yy)
            img=(out/"figure.png").read_bytes();assert img[:8]==b"\x89PNG\r\n\x1a\n" and int.from_bytes(img[16:20],"big")==960 and int.from_bytes(img[20:24],"big")==640
            cases[version+"/"+name]=dict(geometry=geom,R=rr["R"],dataset=data,input_sha256=sha(r/(data+".tsv")),rows=len(obs),
                compared_numeric_and_palette_fields=checks,compared_ordered_outliers=outliers,
                maximum_scaled_error=maxscaled,original_layer_sha256=sha(r/(name+".tsv")),native_layer_sha256=sha(out/"layer.tsv"))
    report=dict(status="PASS",jar_sha256=sha(a.jar),cases=cases,
        scope="Original ggplot_build layer order, PANEL/group IDs, specified numerical fields, box outlier order, tile fill and border. System colours, text and raster pixels are not the comparison target.",
        datasets="47 measured districts from R datasets::swiss, four class-mean cells and constructed controls for boxplot edge cases and log1p coordinates.",
        comparison_scripts={p:sha(Path(__file__).with_name(p)) for p in ("native_reference.R","native_verify.py")})
    with a.receipt.open("x",encoding="utf8") as f:json.dump(report,f,indent=2,allow_nan=False);f.write("\n")
    print(len(cases),sum(c["rows"] for c in cases.values()),sum(c["compared_numeric_and_palette_fields"] for c in cases.values()))
if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("work","jar","run","receipt"):parser.add_argument(k,type=Path)
    args=parser.parse_args();args.run.mkdir(exist_ok=True);verify(args)
