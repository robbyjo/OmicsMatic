"""Verify published fGWAS tables and figures with normal phm summarize and an independent R reference.

Inputs are two source workbooks, their primary PDFs, the pinned HECA plotting notebook,
and the output of a separate upstream makeForest.R run if --forest is supplied.
"""
import argparse
import csv
import hashlib
import json
import re
import struct
import subprocess
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr
import pymupdf

R035_ORDER = """InterzoneChon|PAX7hiChon|ChondroPro1|CyclingChon|ArticularChon1|ArticularChon2|DLK1hiChon|HypertrophicChon|MaturingChon|LimbMes|Perichondrium|Osteoblast|MatureOsteocyte|FibroPRO1|FibroPRO2|SynFIB|DermFIB1|DermFIB2|TENO|PAX7+ Myo|MYH3+ Myo|PERI|Endothelial|Lymphatic Endothelial|Epithelial|Schwann|PerineuralFIB|Immune|Erythroid|HIC1posMes""".split("|")
R021_ORDER = """InterzoneChon ArticularChon1 ChondroPro1 MaturingChon HypertrophicChon DLK1hiChon CyclingChon PAX7hiChon ArticularChon2 LimbMes Perichondrium Osteoblast MatureOsteocyte""".split()


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, header, rows):
    with path.open("w", newline="") as stream:
        t=csv.writer(stream,delimiter="\t",lineterminator="\n")
        t.writerow(header)
        t.writerows(rows)


def figure(stage, name, values):
    newer = name=="R035"
    pdf = stage/("PMC12119359.1.pdf" if newer else "R021-article.pdf")
    page = pymupdf.open(pdf)[2 if newer else 7]
    drawings = page.get_drawings()
    if newer:
        xs=sorted(d["rect"].x0 for d in drawings if len(d["items"])==1 and d["items"][0][0]=="l" and d["rect"].width==0 and 0<d["rect"].height<5 and 140<d["rect"].y0<153 and 65<d["rect"].x0<490)
        assert len(xs)==30
        order=R035_ORDER
        ys={"TKR":74.1,"KNEE":90.2,"THR":106.3,"HIP":122.4,"FINGER":138.6}
    else:
        xs=[93.8,102.9,111.9,120.9,129.9,138.9,148.,157.,166.,180.,189.,198.1,207.1]
        order=R021_ORDER
        ys={"boerKneeOA":70.4,"boerHipOA":81.2,"boerTKR":110.3,"boerTHR":121.1}
    dots={}
    for drawing in drawings:
        rect=drawing["rect"]
        if "".join(item[0] for item in drawing["items"])!="cccc" or abs(rect.width-rect.height)>.06:
            continue
        x,y=(rect.x0+rect.x1)/2,(rect.y0+rect.y1)/2
        ix=min(range(len(xs)),key=lambda i:abs(x-xs[i]))
        trait=min(ys,key=lambda t:abs(y-ys[t]))
        if abs(x-xs[ix])>.6 or abs(y-ys[trait])>.5:continue
        key=(trait,order[ix])
        if key in dots: raise ValueError(("Duplicate source marker",key))
        dots[key]=(rect.width,bool(drawing["fill"]))
    matched=[]
    for row in values:
        cell=row["cell_type"] if newer else row["cell_type"].rsplit("_",1)[0]
        k=(row["trait"],cell)
        if cell not in order or k[0] not in ys:continue
        matched.append((k,float(row["log_or"]),float(row["reported_fdr"])))
    expected={k for k,b,q in matched if b>0}
    assert set(dots)<=set(k for k,b,q in matched)
    overlap=[(b,dots[k][0]) for k,b,q in matched if k in dots]
    rank=float(spearmanr(*zip(*overlap)).statistic)
    result=dict(comparable_coordinates=len(matched),positive_estimates=len(expected),drawn=len(dots),
                matched_presence=sum((b>0)==(k in dots) for k,b,q in matched),
                positive_without_marker=sorted(expected-dots.keys()),nonpositive_with_marker=sorted(dots.keys()-expected),
                spearman_marker_diameter_vs_log_or=rank)
    if newer:
        result["drawn_significance_colors_matching_FDR"]=sum(dots[k][1]==(q<.1) for k,b,q in matched if k in dots)
        assert result["drawn_significance_colors_matching_FDR"]==67 and len(dots)==67
    return result


class Cells(HTMLParser):
    def __init__(self):
        super().__init__(); self.rows=[]; self.row=[]; self.value=None
    def handle_starttag(self,tag,attrs):
        if tag=="tr":self.row=[]
        if tag=="td":self.value=""
    def handle_data(self,text):
        if self.value is not None:self.value+=text
    def handle_endtag(self,tag):
        if tag=="td":self.row.append(self.value.strip());self.value=None
        if tag=="tr" and self.row:self.rows.append(self.row)


def studies(stage,jar,sha,out,exporter,forest):
    if hashlib.sha256(jar.read_bytes()).hexdigest()!=sha:raise ValueError("Package checksum differs")
    out.mkdir()
    subprocess.run(["Rscript","--vanilla",str(exporter.resolve()),str(stage)],check=True)
    def execute(case,path,source="reported"):
        dest=out/case
        cmd=["java","-jar",str(jar),"phm","summarize","--input",str(path),"--by","trait","--p-source",source,"--out",str(dest),"--no-config","--no-log"]
        subprocess.run(cmd,check=True)
        return read(dest/"summary.tsv")
    result={"jar_sha256":sha,"studies":{}}
    allrows={}
    for study in ("R021","R035"):
        pub=read(stage/(study+".tsv"));allrows[study]=pub
        normal=execute(study,stage/(study+".tsv"));assert len(normal)==len(pub)
        diff=[];qdiff=[];breakdown={}
        for row,got in zip(pub,normal):
            assert row["cell_type"]==got["cell_type"] and row["trait"]==got["trait"]
            assert float(got["log_or"])==float(row["log_or"]) and float(got["p_value"])==float(row["p_value"])
            assert got["p_source"]=="reported" and got["lower_95"]==got["upper_95"]==got["wald_p"]=="NA"
            diff.append(abs(float(got["fdr"])-float(row["r_bh"])))
            qdiff.append(abs(float(got["fdr"])-float(row["reported_fdr"])))
            sig=float(row["reported_fdr"])<.1;pos=float(row["log_or"])>0
            assert (got["significant"]=="true")==sig
            if study=="R035":assert sig==(row["reported_significant"]=="yes")
            z=breakdown.setdefault(row["trait"],{"rows":0,"fdr_below_0_1":0,"positive_below_0_1":0})
            z["rows"]+=1;z["fdr_below_0_1"]+=sig;z["positive_below_0_1"]+=int(sig and pos)
        assert max(diff)<2e-14 and max(qdiff)<8e-7
        result["studies"][study]=dict(rows=len(pub),groups=breakdown,
            max_abs_bh_vs_original_R=max(diff),max_abs_bh_vs_deposited=max(qdiff),
            decisions_matching=len(pub),figure=figure(stage,study,pub))
    cells4=Cells();nb=json.loads(next(stage.glob("Endometriosis_fGWAS4_plot_results_R.ipynb")).read_text())
    html=next(o["data"]["text/html"] for c in nb["cells"] for o in c.get("outputs",[]) if "text/html" in o.get("data",{}))
    cells4.feed("".join(html));rows=cells4.rows;assert len(rows)==6
    fields=["trait","cell_type","log_or","std_error","p_value"]
    write(out/"R004-input.tsv",fields,[["GCST90205183",cell,b,(float(hi)-float(lo))/3.92,p] for cell,b,lo,hi,p,q,label in rows])
    test=execute("R004",out/"R004-input.tsv","wald")
    result["R004_six_public_notebook_rows"]=dict(rows=6,
        max_abs_wald_p_vs_deposited=max(abs(float(a["wald_p"])-float(b[4])) for a,b in zip(test,rows)),
        max_abs_ci_vs_deposited=max(abs(float(a[n])-float(b[i])) for a,b in zip(test,rows) for n,i in [("lower_95",2),("upper_95",3)]),
        source_FDR_comparable=False,source_SE="reconstructed from rounded 95% interval width / 3.92")
    if forest:
        coefficients=[]
        for name in ["Out1","Out2"]:
            raw=np.fromfile(forest/name/"feature_level.bin",dtype="<f8")
            se=float(np.sqrt(np.linalg.inv(raw[3:12].reshape((3,3),order="F"))[1,1]))
            coefficients.append([raw[1],se])
        with (forest/"enrichment.tsv").open() as stream:
            original=list(csv.reader(stream,delimiter="\t"))[1:]
        write(out/"forest-input.tsv",fields[:4],[["height",r[0],*b] for r,b in zip(original,coefficients)])
        real=execute("upstream-forest",out/"forest-input.tsv","wald")
        ids=["log_or","lower_95","upper_95","p_value","fdr"]
        maximum=max(abs(float(aa[k])-float(bb[i+1])) for aa,bb in zip(real,original) for i,k in enumerate(ids))
        assert len(real)==len(original)==2 and maximum<1e-10
        result["original_makeForest_R"]=dict(real_tissues=2,matched_values=10,max_abs_error=maximum)
    pairings=[("boerHipOA","HIP"),("boerKneeOA","KNEE"),("boerTHR","THR"),("boerTKR","TKR")]
    result["matched_osteoarthritis_traits"]={}
    for k1,k2 in pairings:
        left={r["cell_type"].rsplit("_",1)[0].replace("_"," "):r for r in allrows["R021"] if r["trait"]==k1}
        left={k.replace("pos Myo","+ Myo"):v for k,v in left.items()}
        right={r["cell_type"]:r for r in allrows["R035"] if r["trait"]==k2}
        keys=sorted(left.keys()&right.keys());assert len(keys)==30
        a=[float(left[k]["log_or"]) for k in keys];b=[float(right[k]["log_or"]) for k in keys]
        result["matched_osteoarthritis_traits"][k2]=dict(cell_types=len(keys),effect_spearman=float(spearmanr(a,b).statistic),
            same_sign=int(sum((x>0)==(y>0) for x,y in zip(a,b))),
            positive_FDR_both=sum(x>0 and y>0 and max(float(left[k]["reported_fdr"]),float(right[k]["reported_fdr"]))<.1 for k,x,y in zip(keys,a,b)))
    (out/"study.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for arg in ("stage","jar","out","exporter"):cli.add_argument("--"+arg,type=Path,required=True)
    cli.add_argument("--sha256",required=True);cli.add_argument("--forest",type=Path)
    a=cli.parse_args();studies(a.stage.resolve(),a.jar.resolve(),a.sha256,a.out.resolve(),a.exporter,a.forest)
