"""Compare original Shimao workbook values and digitized Ranis lengths with complete source replays."""
import argparse,collections,hashlib,io,json
from pathlib import Path
import fitz,numpy as np,openpyxl,pandas as pd
from PIL import Image
from hapsburg.PackagesSupport.pp_individual_roh_csvs import combine_ROH_df
from study_batch import selected

CUTS=[4,8,12,20]
OBS=["Ranis4","ZlatyKun.SG_new","Ranis13.SG","ZlatyKun_old","BachoKiro_F6_620","Ranis12_deam","Oase1","BachoKiro_CC7_335","BachoKiro_BB7_240","UstIshim","Ranis87","Tianyuan"]
CONTROLS=["1st_cousins","2nd_cousins","3rd_cousins","4th_cousins","2N=400","2N=800","2N=1600","2N=3200","2N=6400"]
COLORS=[(49,54,149),(171,217,233),(254,224,144),(215,25,28)]
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def groups(mask):
    z=np.flatnonzero(mask)
    return [] if len(z)==0 else [(int(v[0]),int(v[-1])) for v in np.split(z,np.flatnonzero(np.diff(z)>1)+1)]
def source_image(pdf,page,index,shape):
    with fitz.open(pdf) as doc:
        ref=doc[page-1].get_images()[index][0]
        arr=np.array(Image.open(io.BytesIO(doc.extract_image(ref)["image"])).convert("RGB"))
    assert arr.shape[:2]==shape
    return arr
def figure76(root):
    im=source_image(root/"refs/ranis-supp-1.pdf",47,0,(1533,2048))
    ticks=groups(np.all(im[235:1070,152]==0,axis=1));assert len(ticks)==6
    ym=np.array([235+(a+b)/2 for a,b in ticks]);ys=np.arange(500,-1,-100)
    slope,y0=np.polyfit(ys,ym,1);assert np.max(np.abs(ym-ys*slope-y0))<0.5
    records={}
    xs=[216,295,375,454,533,612,691,771,850,929,1009,1088,1304,1378,1454,1529,1645,1721,1798,1874,1951]
    for label,xc in zip(OBS+CONTROLS,xs):
        def read_column(x):
            heights=[];base=y0
            for color in COLORS:
                runs=groups(np.all(im[:1065,x]==color,axis=1))
                # Exclude any horizontal gridline from the vertical data rectangle.
                if not runs:heights.append(0.0);continue
                assert len(runs)==1,(label,color,runs)
                a,b=runs[0]
                # Stroke is about four pixels; the pure fill starts two pixels below the upper centerline.
                top=a-2.5;assert top<=base
                heights.append(round(float((base-top)/-slope),2));base=top
            return heights
        b=read_column(xc);assert all(read_column(xc+off)==b for off in (-3,3))
        records[label]=b
    return dict(page=47,axis_ticks_px=ym.tolist(),pixels_per_cm=-slope,estimated_uncertainty_cm_per_bin=2,
                labels_in_figure_order=OBS+CONTROLS,observed_and_expected_classes_cm=records,
                interpretation="Image-based estimates from the original embedded raster. A zero includes fills below its resolution. Values are rounded to 0.01 cM for reproducible comparisons; read them to approximately 2 cM.")
def workbook(root):
    ws=openpyxl.load_workbook(root/"shimao.xlsx",read_only=True,data_only=True)["S14.ROH"]
    raw=list(ws.values);assert list(raw[1][5:13])==[x for c in CUTS for x in [f"sum_roh>{c}",f"n_roh>{c}"]]
    rows={i:r for i,r in enumerate(raw[2:],3) if isinstance(r[4],int)}
    assert len(rows)==len({r[0] for r in rows.values()})==171
    def summarize(rr):
        sums=[sum(r[k] for r in rr) for k in [5,7,9,11]]
        counts=[sum(r[k] for r in rr) for k in [6,8,10,12]]
        return dict(individuals=len(rr),positive_4cm=sum(r[6]>0 for r in rr),
                counts=counts,total_cm=[round(x,6) for x in sums],disjoint_counts=[a-b for a,b in zip(counts,counts[1:]+[0])],
                disjoint_cm=[round(a-b,6) for a,b in zip(sums,sums[1:]+[0])])
    for r in rows.values():
        assert r[4]>=29000 and all(r[j]>=r[j+2] for j in [5,6,7,8,9,10])
        assert (r[3]==0)==(r[6]==0) and r[3]<=r[5]+1e-8
    return rows,dict(sheet=ws.title,cutoffs_cm=CUTS,all=summarize(list(rows.values())),high_above_400000=summarize([r for r in rows.values() if r[4]>400000]),low=summarize([r for r in rows.values() if r[4]<=400000]))
def source_summaries(root,paper,who):
    dfs=[]
    for ch in range(1,23):
        case=root/"calls/standard"/paper/who/f"chr{ch}"
        record=json.loads((case/"pass.json").read_bytes());p=case/record["segment_path"]
        assert record["status"]=="PASS" and record["chromosome"]==ch and sha(p)==record["sha256"]
        df=pd.read_csv(p)
        assert set(df.ch).issubset({ch}) and set(df.iid).issubset({who})
        dfs.append(df)
    df=pd.concat(dfs,ignore_index=True)
    fields=["max_roh"]+[v for c in CUTS for v in [f"sum_roh>{c}",f"n_roh>{c}"]]
    d={}
    for density in [0,50,100]:
        result=combine_ROH_df([df.copy()],iids=np.array([who]),min_cm=CUTS,snp_cm=density,output=False,sort=False).iloc[0]
        d[str(density)]={k:round(float(result[k]),6) if "n_roh" not in k else int(result[k]) for k in fields}
    return d
def record_shimao(actual,r):
    pub=dict(max_roh=r[3],**{k:r[5+j] for j,k in enumerate([x for c in CUTS for x in [f"sum_roh>{c}",f"n_roh>{c}"]])})
    return dict(sample_published=r[0],covered_snps=r[4],published=pub,computed=actual,
                comparison={k:dict(equal_counts=sum(v[f"n_roh>{c}"]==pub[f"n_roh>{c}"] for c in CUTS),
                    max_abs_sum_cm=round(max(abs(v[f"sum_roh>{c}"]-pub[f"sum_roh>{c}"]) for c in CUTS),6),
                    abs_max_roh_cm=round(abs(v["max_roh"]-pub["max_roh"]),6)) for k,v in actual.items()})
def record_ranis(actual,label,bars):
    bins=bars["observed_and_expected_classes_cm"][label]
    def summ(v):
        sums=[v[f"sum_roh>{c}"] for c in CUTS]
        values=[round(a-b,6) for a,b in zip(sums,sums[1:]+[0])]
        return dict(disjoint_cm=values,within_2cm=sum(abs(a-b)<=2 for a,b in zip(values,bins)),max_abs_bin_cm=round(max(abs(a-b) for a,b in zip(values,bins)),6))
    return dict(figure_label=label,figure_estimates_cm=bins,computed=actual,comparison={k:summ(v) for k,v in actual.items()})
def main(root):
    rows,table=workbook(root);bars=figure76(root);who_selected=selected(root)
    out={"status":"PASS","cutoffs_cm":CUTS,"chromosomes_per_person":22,"python_source_version":"0.70","P071_S14":table,"P025_S7_6":bars,"P071_control_replays":[],"P025_Edmond_replays":[]}
    for paper,who in who_selected:
        mr=json.loads((root/"targets"/paper/"participants.json").read_bytes())[who]
        run=source_summaries(root,paper,who)
        if paper=="P071":out["P071_control_replays"].append(record_shimao(run,rows[mr["table_row"]]))
        else:out["P025_Edmond_replays"].append(record_ranis(run,mr["figure_label"],bars))
    return out
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args()
    with a.out.open("x") as f:json.dump(main(a.root),f,indent=2);f.write("\n")
