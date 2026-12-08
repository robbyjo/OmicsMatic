"""Compare printed Shimao bar and histogram values and count the visible Ranis chromosome bands."""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from hapsburg.PackagesSupport.pp_individual_roh_csvs import merge_called_blocks,post_process_roh_df
from study_graphics import groups,ranis,shimao
from study_published import record_shimao,source_image,source_summaries,workbook
SITES=["Shimao_DM","Shimao_HCT","Shimao_HJGD","Shimao_HYW","Shimao_MHL","Miaoliang","Wuzhuangguoliangliang","Muzhuzhuliang","Shengedaliang","Xinhua","Zhaishan","Zhoujiazhuang"]
OMITTED={"C4691","C359"}

def filtered(root,paper,i,density):
    files=sorted((root/"calls/standard"/paper/i).glob("chr*/*/chr*/roh.csv"),key=lambda p:int(p.parent.name[3:]))
    assert len(files)==22
    frames=[pd.read_csv(f) for f in files];present=[x for x in frames if len(x)]
    if not present:return frames[0].copy()
    df=merge_called_blocks(pd.concat(present,ignore_index=True),max_gap=.005,min_len1=.02,min_len2=.04)
    return post_process_roh_df(df,min_cm=4,snp_cm=density,output=False)
def assess(root):
    rows,_=workbook(root);slots,scales,_=shimao(root)
    # Within each site the original printed labels follow the source table order. These two labels are absent.
    roster=[r for site in SITES for r in rows.values() if r[2]==site and r[4]>400000 and r[0] not in OMITTED]
    assert len(roster)==len(slots)==120
    source=np.array([[r[5]-r[7],r[7]-r[9],r[9]-r[11],r[11]] for r in roster])
    displayed=np.array([s["cm"] for s in slots]);d=np.abs(source-displayed);assert d.max()<2
    j=dict(status="PASS",P071_fig5a=dict(paper_page=19,plots=scales,covered_above_400000=122,displayed_slots=120,
            omitted_high_coverage=[dict(published_sample=r[0],covered_snps=r[4],sum_4_cm=r[5]) for r in rows.values() if r[0] in OMITTED],
            positive_bars=int(np.count_nonzero(displayed.sum(axis=1)>0)),measured_class_heights=int(displayed.size),
            within_2_cm=int((d<=2).sum()),maximum_abs_cm=float(d.max()),mean_abs_cm=float(d.mean()),
            matching="OCR and visual review of the printed sample labels, original within-site row order, native tick geometry, and independent agreement of all 480 plotted lengths."),
           P025_fig7_7=dict(page=48,plot_type="Teal runs on the original embedded chromosome image, 22 autosomes per panel. Short adjacent bands may coalesce at image resolution. Coordinates are not the authors' original breakpoints.",individuals=ranis(root)))
    img=source_image(root/"shimao-main.pdf",19,0,(4306,4335));black=img.max(axis=2)<115;curves=[]
    meta=json.loads((root/"targets/P071/participants.json").read_bytes())
    for sample,(left,right) in zip(["C6213","C4795","C325"],[(370,1360),(1800,2790),(3180,4180)]):
        xs=[left+(a+b)/2 for a,b in groups(black[4178,left:right])]
        assert len(xs)==5
        slope,off=np.polyfit(np.arange(10,51,10),xs,1);observed=[]
        for c in range(6,51,4):
            x=int(round(slope*c+off));pix=img[3250:4173,x-5:x+6].astype(int)
            mask=(((pix-[69,121,178])**2).sum(axis=2)<45**2).mean(axis=1)>.55
            ys=np.flatnonzero(mask)
            # Legend keys are disconnected from the chart baseline. Fitted curves can cross a histogram bar.
            bottom=int(ys[-1]) if len(ys) else -1
            if bottom<870:observed.append(0);continue
            top=int(ys[0]);observed.append(round((4173.5-(3250+top))/169.2))
        i,r=next((i,r) for i,r in meta.items() if rows[r["table_row"]][0]==sample)
        values=filtered(root,"P071",i,50).lengthM.to_numpy(dtype=float)*100
        counts=np.histogram(values,bins=np.arange(4,53,4))[0].tolist()
        assert counts==observed,(sample,counts,observed)
        curves.append(dict(sample=sample,bin_edges_cm=list(range(4,53,4)),figure=observed,source=counts,source_segments_over_52_cm=int(sum(values>52))))
        if sample=="C325":j["C325_source_vs_table"]=record_shimao(source_summaries(root,"P071",i),rows[r["table_row"]])
    j["P071_fig5b"]=curves
    return j
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();item=assess(a.root)
    with a.out.open("x") as f:json.dump(item,f,indent=2);f.write("\n")
