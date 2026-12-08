"""Recover anonymous library fractions and group means from the P228 Fig. 2F PDF vector chart."""
import argparse, csv, hashlib, json, re, subprocess
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree as ET

LABELS=["cycling-RG","oRG-1","oRG-2","Astroglia","RG-like","tRG-like","tRG","mi-N","im-N",
        "IPC","GABA-N1","GABA-N2","GABA-N3","Glu-N1","Glu-N2","Mito/Ribo"]
NUM=r"[-+]?(?:\d*\.\d+|\d+)(?:[Ee][-+]?\d+)?"

def xy(path):
    numbers=list(map(float,re.findall(NUM,path.get("d",""))))
    assert len(numbers)%2==0
    pts=list(zip(numbers[::2],numbers[1::2]))
    if path.get("transform"):
        a,b,c,d,dx,dy=map(float,re.findall(NUM,path.get("transform")))
        pts=[(a*x+c*y+dx,b*x+d*y+dy) for x,y in pts]
    return pts

def extract(stage,poppler):
    refs=stage/"refs"
    pdf=refs/"PMC12696504.1.pdf"
    subprocess.run([str(poppler/"pdftocairo"),"-f","10","-l","10","-svg",str(pdf),str(refs/"page10.svg")],check=True)
    panel=next(p for p in ET.parse(refs/"page10.svg").iter() if p.get("id")=="source-113")
    axes=[p for p in panel.iter() if p.get("stroke") and p.get("d","").count(" M ")==6]
    assert len(axes)==1
    ticks=[y for x,y in xy(axes[0])[2::2]]
    assert len(ticks)==6
    def fraction(y):return (ticks[0]-y)*.25/(ticks[0]-ticks[-1])
    assert all(abs(fraction(y)-i*.05)<1e-5 for i,y in enumerate(ticks))
    bars=[];marks=[]
    for p in panel.findall(".//{*}path"):
        fill=p.get("fill","")
        # Each bar has a stroked perimeter, including four filled by PDF patterns.
        if fill=="none" and p.get("stroke") and p.get("transform"):
            x,y=zip(*xy(p))
            if 4.1<max(x)-min(x)<4.25 and abs(max(y)-ticks[0])<.005 and min(x)>25 and max(x)<290:
                bars.append(((max(x)+min(x))/2,min(y)))
        if not fill.startswith("rgb("):continue
        x,y=zip(*xy(p))
        w,h=max(x)-min(x),max(y)-min(y)
        shape="".join(re.findall("[MLCZ]",p.get("d","")))
        if fill=="rgb(0%, 0%, 0%)" and 2.57<w<2.63 and 2.57<h<2.63 and min(x)>25 and max(x)<290:
            if shape in ("MLLZM","MCCCC"):
                marks.append(("Ctrl" if shape=="MLLZM" else "SMS",(max(x)+min(x))/2,(max(y)+min(y))/2))
    bars.sort()
    assert len(bars)==32 and len(marks)==96,(len(bars),len(marks))
    groups={}
    for i,group in enumerate(LABELS):
        for j,condition in enumerate(["Ctrl","SMS"]):
            center,top=bars[2*i+j]
            v=sorted(fraction(y) for flag,x,y in marks if flag==condition and abs(x-center)<1.1)
            assert len(v)==3,(group,condition,v)
            groups[(group,condition)]=(fraction(top),v)
    target=stage/"private";target.mkdir(exist_ok=True)
    with (target/"figure2f.tsv").open("w",newline="") as out:
        wr=csv.writer(out,delimiter="\t",lineterminator="\n")
        wr.writerow(["cell_group","condition","bar_fraction","mark_low","mark_middle","mark_high"])
        for (group,condition),(v,points) in groups.items():wr.writerow([group,condition,v,*points])
    ctrl=groups[("cycling-RG","Ctrl")][0];sms=groups[("cycling-RG","SMS")][0]
    summary={q:{k:v[0] for (k,t),v in groups.items() if t==q} for q in ("Ctrl","SMS")}
    report=dict(status="PASS",pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),source_page=10,bar_count=len(bars),
               triangle_count=sum(m[0]=="Ctrl" for m in marks),circle_count=sum(m[0]=="SMS" for m in marks),cell_groups=len(LABELS),
               original_bar_fractions=summary,bar_sums={t:sum(d.values()) for t,d in summary.items()},
               cycling_RG=dict(ctrl_fraction=ctrl,sms_fraction=sms,difference=sms-ctrl,ratio=sms/ctrl,
                               reported_test="FDR < 0.05, sum-constrained beta-binomial"),
               scientific_scope="PDF vector chart measurements in fraction units. Points identify only the condition; individual lines cannot be linked across cell groups. The chart omits raw count and exact fitted probability tables.",
               max_abs_mark_mean_minus_bar=max(abs(mean(v)-b) for b,v in groups.values()),
               S6_published_cells_by_line={"Ctrl":[4835,6136,7579],"SMS":[11004,6558,6207]},
               figure2C_published_genotype_totals={"Ctrl":18392,"SMS":23713},S6_minus_figure2C={"Ctrl":158,"SMS":56})
    (stage/"STUDY-FIGURE.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report["cycling_RG"],report["bar_sums"],report["max_abs_mark_mean_minus_bar"])

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("--poppler",type=Path,required=True)
    a=p.parse_args();extract(a.stage.resolve(),a.poppler.resolve())
