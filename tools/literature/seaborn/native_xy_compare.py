"""Compare packaged native plot coordinates with seaborn 0.12.2 artists on measured datasets."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
import numpy as np
import pandas as pd
from PIL import Image
import seaborn as sns


def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda:stream.read(1<<20), b""):h.update(chunk)
    return h.hexdigest()


def compare(jar, output, label, op, source, x, y=None, hue=None, weight=None, extra=None):
    opts=extra or {}
    cmd=["java","-Djava.awt.headless=true","-jar",str(jar),"seaborn",op,"--input",str(source),"--x",x,"--out",str(output/label)]
    for flag,value in {"y":y,"hue":hue,"weights":weight,**opts}.items():
        if value is not None:cmd.extend(["--"+flag,str(value).lower() if isinstance(value,bool) else str(value)])
    proc=subprocess.run(cmd,capture_output=True,text=True,timeout=360)
    assert proc.returncode==0,(label,proc.stderr)
    dest=output/label
    frame=pd.read_csv(source,sep="\t")
    columns=list(dict.fromkeys(k for k in (x,y,hue,weight) if k is not None))
    df=frame.dropna(subset=columns).copy()
    names=list(df[hue].drop_duplicates()) if hue is not None else ["all"]
    if hue is None:df["_group"]="all"
    grouping=hue or "_group"
    fig,ax=plt.subplots()
    errors={}
    def check(key, actual, expected):
        a=np.asarray(actual,dtype=float);b=np.asarray(expected,dtype=float)
        assert a.shape==b.shape,(label,key,a.shape,b.shape)
        assert np.isfinite(a).all() and np.isfinite(b).all()
        maxerr=float(np.max(np.abs(a-b))) if a.size else 0.
        assert np.allclose(a,b,rtol=2e-10,atol=2e-10),(label,key,maxerr,a.flat[0],b.flat[0])
        prev=errors.get(key,{"values":0,"max_absolute_error":0.})
        errors[key]={"values":prev["values"]+a.size,"max_absolute_error":max(maxerr,prev["max_absolute_error"])}
    def tab(n):return pd.read_csv(dest/(n+".tsv"),sep="\t",keep_default_na=False)
    def subset(t,name):return t.loc[t.group.astype(str)==str(name)]
    if op!="kdeplot":
        points=tab("points")
        for name in names:
            d=df[df[grouping]==name]
            art=sns.scatterplot(data=d,x=x,y=y,ax=ax,legend=False).collections[-1]
            check("point_coordinates",subset(points,name)[["x","y"]],art.get_offsets())
    if op=="regplot":
        curves=tab("curve");band=tab("band")
        for name in names:
            d=df[df[grouping]==name]
            ax.clear()
            sns.regplot(data=d,x=x,y=y,ci=95,n_boot=opts.get("n-boot",1000),seed=opts.get("seed",0),ax=ax)
            xx,yy=ax.lines[-1].get_data()
            rows=subset(curves,name);ci=subset(band,name)
            check("regression_grid",rows.x,xx);check("fitted_line",rows.y,yy)
            polygon=ax.collections[-1].get_paths()[0].vertices
            # Matplotlib repeats the endpoints when closing fill_between. Retain both bounds at each x.
            low=[]; high=[]
            for coord in xx:
                vals=polygon[polygon[:,0]==coord,1]
                assert len(vals)>=2
                low.append(min(vals)); high.append(max(vals))
            check("bootstrap_lower",ci.lower,low);check("bootstrap_upper",ci.upper,high)
    if op=="kdeplot":
        params={k.replace("-","_"):v for k,v in opts.items() if k not in ("fill","clip-min","clip-max")}
        if "clip-min" in opts or "clip-max" in opts:params["clip"]=(opts.get("clip-min"),opts.get("clip-max"))
        palette=dict(zip(names,sns.color_palette("deep",len(names))))
        sns.kdeplot(data=df,x=x,hue=hue,weights=weight,ax=ax,fill=False,
                    **({"hue_order":names,"palette":palette} if hue else {}),**params)
        curves=tab("curve")
        assert len(ax.lines)==len(names),(label,len(ax.lines),names)
        for line in ax.lines:
            name=next(n for n in names if np.allclose(palette[n],to_rgb(line.get_color()))) if hue else "all"
            rows=subset(curves,name);xx,yy=line.get_data()
            check("density_grid",rows.x,xx);check("density",rows.density,yy)
    if op=="qqplot":
        for name in names:
            d=df[df[grouping]==name]; q=subset(tab("curve"),name)
            line=ax.plot([d[x].min(),d[x].max()],[d[x].min(),d[x].max()])[0]
            check("quantile_identity_line",q[["x","y"]],line.get_xydata())
    plt.close(fig)
    with Image.open(dest/"figure.png") as img:
        assert img.size==(960,640)
        colors=len(img.convert("RGB").getcolors(maxcolors=960*640))
        assert colors>32
    return dict(source_sha256=sha(source),input_rows=len(frame),complete_rows=len(df),groups=len(names),
                checks=errors,figure_size=[960,640],distinct_rendered_colors=colors,
                native_products={f.name:sha(f) for f in dest.iterdir() if f.suffix in (".tsv",".png")})


def compare_facets(jar, output, source):
    df=pd.read_csv(source,sep="\t").dropna(subset=["species","sex","bill_length_mm"])
    labels=list(df.species.drop_duplicates());levels=list(df.sex.drop_duplicates())
    palette=dict(zip(levels,sns.color_palette("deep",len(levels))))
    dest=output/"penguin-faceted"
    cmd=["java","-Djava.awt.headless=true","-jar",str(jar),"seaborn","kdeplot","--input",str(source),
         "--facet","species","--hue","sex","--x","bill_length_mm","--col-wrap","2","--common-norm","false","--out",str(dest)]
    p=subprocess.run(cmd,capture_output=True,text=True,timeout=120);assert p.returncode==0,p.stderr
    fg=sns.displot(data=df,x="bill_length_mm",hue="sex",kind="kde",col="species",col_wrap=2,
                   col_order=labels,hue_order=levels,palette=palette,common_norm=False,
                   facet_kws={"sharex":False,"sharey":False})
    panels=pd.read_csv(dest/"panels.tsv",sep="\t")
    assert panels.label.tolist()==labels
    count=0;error=0.; products={};sources=[]
    for (panel,label,n),ax in zip(panels.itertuples(index=False,name=None),fg.axes.flat):
        coords=pd.read_csv(dest/panel/"curve.tsv",sep="\t")
        assert len(ax.lines)==df[df.species==label].sex.nunique()
        for line in ax.lines:
            group=next(name for name in levels if np.allclose(palette[name],to_rgb(line.get_color())))
            expected=line.get_xydata();native=coords[coords.group==group][["x","density"]].to_numpy()
            np.testing.assert_allclose(native,expected,rtol=2e-10,atol=2e-10)
            count+=native.size;error=max(error,float(np.max(np.abs(native-expected))))
        assert int(n)==int((df.species==label).sum())
        for f in (dest/panel).iterdir():products[panel+"/"+f.name]=sha(f)
        sources.append(label)
    plt.close(fg.figure)
    with Image.open(dest/"figure.png") as img:assert img.size==(960,704)
    for n in ("figure.png","panels.tsv"):products[n]=sha(dest/n)
    return dict(source_sha256=sha(source),panels=sources,hues=levels,complete_rows=len(df),
                checks={"facet_coordinates":{"values":count,"max_absolute_error":error}}, native_products=products)


def main(jar, output, study, reference):
    assert sns.__version__=="0.12.2"
    output.mkdir(mode=0o700)
    profiles=[
        ("P009-composition","regplot",study/"P009/P009-composition.tsv","age","proportion","cell_type",None,dict(seed=0)),
        ("P014-PCA","scatterplot",study/"P014/P014-pca.tsv","PC1","PC2","group",None,{}),
        ("penguin-regression","regplot",reference/"penguins.tsv","flipper_length_mm","body_mass_g","species",None,{"seed":42,"n-boot":400}),
        ("penguin-density","kdeplot",reference/"penguins.tsv","bill_length_mm",None,"species",None,{"common-norm":False,"fill":True}),
        ("penguin-weighted-density","kdeplot",reference/"penguins.tsv","bill_length_mm",None,"species","body_mass_g",{"common-grid":True,"cut":1.75,"bw-adjust":.8,"gridsize":131}),
        ("pasilla-quantiles","qqplot",reference/"pasilla-quantiles.tsv","untreated","treated",None,None,{})
    ]
    results={}
    for label,*args in profiles:
        results[label]=compare(jar,output,label,*args)
    results["penguin-faceted"]=compare_facets(jar,output,reference/"penguins.tsv")
    report=dict(status="PASS",jar_sha256=sha(jar),seaborn=sns.__version__,numpy=np.__version__,
                profiles=results,interpretation="Each P009 cell type was given the recorded seed for comparison with seaborn. Original publication bootstrap draws are not available. P014 PCA scores come from the documented public-table reconstruction. Palmer penguin profiles test plotting behavior independently. Pasilla Q–Q uses supplied treated and untreated empirical quantiles.")
    (output/"NATIVE-XY-COMPARISON.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","new_output","study_inputs","independent_inputs"):p.add_argument(key,type=Path)
    a=p.parse_args()
    main(a.jar.resolve(),a.new_output.resolve(),a.study_inputs.resolve(),a.independent_inputs.resolve())
