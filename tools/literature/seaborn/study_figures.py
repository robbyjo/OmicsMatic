"""Source checks against printed P009, P014 and P157 figures."""
import argparse
import json
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from study_palaeo import read_tables

def dump(path, obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")

def mouse(folder):
    import pymupdf
    doc=pymupdf.open(next(folder.glob("*.pdf")))
    txt=doc[1].get_text("text",clip=pymupdf.Rect(25,155,560,295)).replace("–","-")
    labels=re.findall(r"r = (-?[\d.]+)(?:\n0\.[0-9]+)*\n\[(-?[\d.]+), (-?[\d.]+)\]\n([^\n]+)",txt)
    assert len(labels)==18
    data=pd.read_csv(folder/"P009-composition.tsv",sep="\t")
    rows=[]
    for label_r,lo,hi,name in labels:
        t=data[data.cell_type.str.lower()==name.lower()]
        assert len(t)==20
        r=stats.pearsonr(t.age,t.proportion)[0]
        ci=np.tanh(np.arctanh(r)+np.array([-1,1])*stats.norm.ppf(.975)/np.sqrt(len(t)-3))
        coef=np.polyfit(t.age,t.proportion,1)
        reported=list(map(float,[label_r,lo,hi]))
        rows.append(dict(cell_type=name,n=len(t),r=r,low=ci[0],high=ci[1],slope=coef[0],intercept=coef[1],
                    published_r=reported[0],published_low=reported[1],published_high=reported[2],
                    displayed_agreement=[bool(round(v,2)==w) for v,w in zip([r,*ci],reported)]))
    assert len(rows)==data.cell_type.nunique()
    dump(folder/"mouse-figure.json",dict(figure_1c_correlations=rows,
         displayed_agreements=np.sum([x["displayed_agreement"] for x in rows],axis=0).tolist()))

def human_heatmap(folder):
    # Original numeric annotations transcribed from published Fig. S13a and b.
    counts=np.array([[620,282,327,121,24],[1549,1454,1169,195,19],[983,1267,996,104,9],[1322,1228,807,74,5],[132567,3219,1839,336,69]])
    printed=np.array([[.5,3.8,6.4,14.6,19.0],[1.1,19.5,22.8,23.5,15.1],[.7,17,19.4,12.5,7.1],[1.,16.5,15.7,8.9,4.0],[96.7,43.2,35.8,40.5,54.8]])
    cols=["<0.001","[0.001,0.01)","[0.01,0.1)","[0.1,0.9)",">=0.9"]
    labels=[">=50","[20,50)","[10,20)","[5,10)","<5 or missing"]
    normalized=counts/counts.sum(axis=0)*100
    assert np.all(np.round(normalized,1)==printed)
    for suffix,values in [("counts",counts),("color",counts+1),("percent",normalized),("printed",printed)]:
        df=pd.DataFrame(values,index=labels,columns=cols);df.index.name="eqtlgen_abs_z"
        df.to_csv(folder/("P157-S13-"+suffix+".tsv"),sep="\t")
    dump(folder/"human-heatmap.json",dict(raw_cells=25,raw_total=int(counts.sum()),
            column_totals=counts.sum(axis=0).tolist(),percent_cells_matching_printed_precision=25,
            max_percent_difference=float(np.max(np.abs(printed-normalized))),
            count_color="Authors used count+1 with Matplotlib LogNorm and annotated unshifted counts.",
            normalized_color="100 times the count divided by its column total.",published_annotation_precision=1))

def fossil(folder):
    import pymupdf
    from PIL import Image
    source,anova,_=read_tables(next(folder.glob("*MOESM16*")))
    s=pd.DataFrame(source);s["J"]=pd.to_numeric(s.J,errors="coerce")
    wide=s.pivot_table(index="L",columns="F",values="J",aggfunc="mean").fillna(0)
    roles=s[["L","M"]].drop_duplicates().set_index("L").M
    z=(wide-wide.mean())/wide.std(ddof=0)
    U,S,V=np.linalg.svd(z.fillna(0),full_matrices=False)
    U*=np.sign(U[np.argmax(np.abs(U),axis=0),np.arange(len(S))])
    df=pd.DataFrame(U[:,:2]*S[:2],index=wide.index,columns=["PC1","PC2"])
    df.insert(0,"group",roles.reindex(df.index));df.index.name="sample"
    df.to_csv(folder/"P014-pca-all.tsv",sep="\t")
    doc=pymupdf.open(next(folder.glob("*MOESM1*.pdf")))
    # Figure S8's labelled major grid intersections calibrate this fixed region and scale.
    img=doc[7].get_pixmap(clip=pymupdf.Rect(55,73,540,345),matrix=pymupdf.Matrix(1.35,1.35))
    pixels=np.array(Image.frombytes("RGB",[img.width,img.height],img.samples),dtype=float)
    py,px=np.indices(pixels.shape[:2])
    chroma=(np.max(pixels,axis=2)-np.min(pixels,axis=2))>70
    marks=(px>=59)&(px<=521)&(py>=15)&(py<=324)&chroma
    rows=[]
    for sample,row in df.iterrows():
        x=184.8+1.992*row.PC1;y=276.9-1.735*row.PC2
        distance=np.hypot(px[marks]-x,py[marks]-y)
        rows.append(dict(sample=sample,category=row.group,PC1=float(row.PC1),PC2=float(row.PC2),nearest_colored_pixel=float(distance.min())))
    # Published Figure S10 feature labels, transcribed in printed order and matched to the S14 workbook.
    rank=wide.var(axis=0).sort_values(ascending=False)
    selected=['4-Nonen-2-yne, (Z)-', '2-Allyl-3-hydroxy-2-methylsuccinic acid, 1-ethyl ester', 'Heptanal', '(Z)-3-Oxo-retro-alpha-ionol', '6-beta-Naltrexol', 'Anethole', 'Ethyl 2,4,6-trimethoxycinnamate', "N,N'-Methylenebisacrylamide", 'Bis(2-ethylhexyl) maleate', 'DL-Carnitine', 'Gaboxadol', '2-Mercaptoethanesulfonic acid', "N,N,N',N'-tetrakis(2-methylpropyl)pentanediamide", '4-chlorobenzohydrazide', 'Cytochalasin B', '[(2R)-1-[2-aminoethoxy(hydroxy)phosphoryl]oxy-3-hydroxypropan-2-yl] (5Z,8Z,11Z,14Z)-icosa-5,8,11,14-tetraenoate', 'Dimethyl 4-(4-methoxyphenyl)-2,6-dimethyl-1,4-dihydropyridine-3,5-dicarboxylate', '3-[2-[4-(4-fluorobenzoyl)piperidin-1-yl]ethyl]-2,7-dimethylpyrido[1,2-a]pyrimidin-4-one', '(2R,3S)-3-hydroxypyrrolidine-2-carboxylic acid', 'Methylsuccinic acid', '1,2-Cyclohexanediol', '1-Peroxyferolide', 'Safynol', "2,2'-Methylenediphenol", '3-Oxotetradecanoic acid']
    assert set(selected)<=set(wide.columns)
    assert len(set(selected))==25
    x=wide[selected].copy();x.index.name="sample";x.to_csv(folder/"P014-S10-source-labels.tsv",sep="\t")
    tests=pd.read_csv(folder/"P014-statistics.tsv",sep="\t")
    measures={a:int(np.isclose(tests[a],tests[b],rtol=1e-6,atol=1e-12).sum()) for a,b in [
        ("F","published_F"),("H","published_H"),("P_ANOVA","published_P_ANOVA"),("P_KW","published_P_KW")]}
    dump(folder/"fossil-figure.json",dict(PC1_PC2_explained=(S[:2]**2/np.sum(S**2)).tolist(),PCA_sites=rows,
         points_within_3_pixels=sum(x["nearest_colored_pixel"]<=3 for x in rows),point_match_scope="Nearest colored mark. Coincident sites cannot be identified uniquely.",
         S10_metabolites=selected,S10_raw_variance_ranks=[int(rank.index.get_loc(x))+1 for x in selected],
         S10_overlap_with_raw_top_25=len(set(selected)&set(rank.index[:25])),S10_overlap_with_raw_top_100=len(set(selected)&set(rank.index[:100])),
         released_100_test_rows_reproduced=measures))

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("root",type=Path)
    parser.add_argument("--pymupdf",type=Path);a=parser.parse_args()
    if a.pymupdf:sys.path.insert(0,str(a.pymupdf))
    fossil(a.root/"P014")
    human_heatmap(a.root/"P157");mouse(a.root/"P009")
