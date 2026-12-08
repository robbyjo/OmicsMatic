"""Audit the authors' observational liver qPCR vector layer and eight fetal-tissue scatter panels."""
import argparse,csv,io,json,re
from collections import Counter
from pathlib import Path
import numpy as np
from PIL import Image
import pymupdf
from scipy import ndimage,stats

COLORS=[(218,75,54),(70,177,201),(34,153,130),(58,82,131),(234,151,124),(130,141,175),(141,201,188),(206,21,28)]
PRINTED=[("CIRCexplorer2",-.76,1.7e-14),("CIRCexplorer2+STAR",-.68,5.9e-10),("CIRI2",-.71,2.3e-13),("DCC",-.53,2.1e-5),
         ("find_circ",-.66,6.4e-11),("KNIFE",-.61,2.1e-8),("Sailfish-cir",-.53,1.0e-6),("CIRIquant",-.79,3.8e-18)]
def scatters(supp):
    page=supp[2];img=supp.extract_image(page.get_images()[0][0])
    im=np.array(Image.open(io.BytesIO(img["image"]))).astype(float)
    assert im.shape==(763,1270,3)
    out={}
    for i,(name,r,p) in enumerate(PRINTED):
        c=np.array(COLORS[i]);left=(85,385,685,985)[i%4];top=(72,414)[i//4]
        crop=im[top:top+253,left:left+270]
        mask=(np.linalg.norm(crop-c,axis=2)<45)&(np.ptp(crop,axis=2)>0.55*np.ptp(c))
        yy,xx=np.where(mask);density=float(stats.pearsonr(xx,-yy).statistic)
        distance=ndimage.distance_transform_edt(mask);centers={}
        for width in (4,5,6,7):
            maxima=(distance>=ndimage.maximum_filter(distance,width)-1e-8)&(distance>=2.6)
            groups,n=ndimage.label(maxima);y,x=np.array(ndimage.center_of_mass(maxima,groups,range(1,n+1))).T
            centers[str(width)]={"locally_resolved_centers":n,"visible_pearson_r":float(stats.pearsonr(x,-y).statistic)}
        out[name]=dict(printed_r=r,printed_p=p,visible_colored_area_r=density,center_spacing_sensitivity=centers)
    return out

def liver(main,supp,root):
    page=main[9];draw=page.get_drawings()
    grids=sorted((d["rect"].y0+d["rect"].y1)/2 for d in draw if 315<d["rect"].x0<317 and 410<d["rect"].y0<455 and 41<d["rect"].width<42 and 1.2<d["rect"].height<1.4)
    assert len(grids)==3 and np.allclose(np.diff(grids),np.diff(grids)[0],atol=.002)
    zero=grids[-1];scale=200/(zero-grids[0])
    eq={}
    for group,color in (("Normal",(.72,.72,.73)),("Tumor",(.89,.4,.35))):
        centers=[(d["rect"].y0+d["rect"].y1)/2 for d in draw if 312<d["rect"].x0<360 and 409<d["rect"].y0<455 and len(d["items"])==19 and tuple(round(x,2) for x in (d["fill"] or ()))==color]
        assert len(centers)==14
        eq[group]=np.array([(zero-y)*scale for y in centers])
    draws=[d for d in draw if d["rect"].y0>482 and d["rect"].y0<557 and len(d["items"])==19 and (d.get("fill") or ())]
    g={}
    for gene,xlo,xhi in (("circMTUS1",84,152),("circVWA8",153,220)):
        g[gene]={}
        for group,color in (("Normal",(.55,.55,.56)),("Tumor",(.89,.4,.35))):
            ds=[d["rect"] for d in draws if xlo<d["rect"].x0<xhi and tuple(round(i,2) for i in d["fill"])==color]
            g[gene][group]=dict(visible_observations=len(ds))
    rows=[]
    text="\n".join(supp[k].get_text() for k in (15,16))
    lc,ctu=text.split("LC-swithcing",1)[1].split("CTU-switching",1)
    for classification,sec in (("LC",lc),("CTU",ctu)):
        for mat in re.finditer(r'(chr\w+:\d+\|\d+)\s+([+-])\s+(\S+)\s+(?:(\S+)\s+)?([\d.]+(?:E[-+]?\d+)?)\s+([\d.]+(?:E[-+]?\d+)?)\s*(?=chr|$)',sec.strip(),re.I):
            rows.append((classification,*mat.groups()))
    assert (sum(r[0]=="LC" for r in rows),sum(r[0]=="CTU" for r in rows))==(17,47),len(rows)
    with (root/"data/liver-switching.tsv").open("w") as f:
        f.write("class\tcirc_id\tstrand\ttype\tgene\tp\tadjusted_p\n")
        for row in rows: f.write("\t".join(z or "" for z in row)+"\n")
    with (root/"data/liver-qrtpcr-plot.tsv").open("w") as f:
        f.write("group\tplotted_relative_level\n")
        for group,values in eq.items():
            for value in values:f.write(group+"\t"+str(value)+"\n")
    return dict(reported_rnaseq_libraries=40,reported_pairs=20,reported_detected_circles=46984,table_s4_row_counts=dict(Counter(r[0] for r in rows)),
        table_s4_p_less_05=sum(float(r[-2])<.05 for r in rows),table_s4_adjusted_p_less_05=sum(float(r[-1])<.05 for r in rows),
        table_s4_rows_printed_adjusted_below_raw=sum(float(r[-1])<float(r[-2]) for r in rows),
        fig6f_qpcr={k:dict(count=len(v),median_plotted_relative_level=float(np.median(v)),mean_plotted_relative_level=float(np.mean(v))) for k,v in eq.items()},
        fig6f_scale_points_per_100_units=100/scale,fig6f_illustrated_direction="lower in tumors",fig6g_vector_observations=g,
        figure_limit="Group values are digitized from vector coordinates. Donor pairing and original Ct values are not encoded. No paired P value was reconstructed.")
def main(root):
    ref=root/"refs";(root/"data").mkdir(exist_ok=True)
    with pymupdf.open(ref/"41467_2019_13840_MOESM1_ESM.pdf") as s,pymupdf.open(ref/"PMC6941955.1.pdf") as m:
        results=scatters(s);tumor=liver(m,s,root)
    raw=list(csv.reader((ref/"13059_2015_690_MOESM15_ESM.csv").open()))
    assert len(raw)==87 and {r[1] for r in raw}=={"circle"}
    r=stats.pearsonr([float(x[-2]) for x in raw],np.log2([float(x[-1]) for x in raw]))
    doc=dict(status="PASS_WITH_GRAPHICAL_AND_SOURCE_LIMITS",methods_doi="10.1038/s41467-019-13840-9",independent_fetal_doi="10.1186/s13059-015-0690-5",
       fetal_observed_qpcr=dict(rows=len(raw),tissue_rows=dict(Counter(row[3] for row in raw)),minimum_ct=min(float(row[-2]) for row in raw),maximum_ct=max(float(row[-2]) for row in raw),
       original_sequencing_count_without_depth_normalization_log2_vs_ct_r=float(r.statistic),p=float(r.pvalue)),
       fetal_figure_s3=results,scatter_limit="The publication supplies no per-locus CIRIquant CPM-to-Ct join. Colors reproduce the visible association. Coincident points, raster resolution and cropping change the observable sample and its weights. Source-study sequencing counts are not CIRIquant CPM.",liver=tumor)
    (root/"REVIEW-PUBLISHED.json").write_text(json.dumps(doc,indent=2)+"\n")
if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__);a.add_argument("root",type=Path);main(a.parse_args().root)
