"""Read P009's archived TISSUE quality-control notebook and identify its finite Pearson denominator."""
import argparse
import base64
import hashlib
import io
import json
from pathlib import Path
import numpy as np
from PIL import Image


def run(stage):
    path=stage/"refs/source/6B_cellular_proximity_imputation_QC.ipynb"
    n=json.loads(path.read_bytes())
    code="".join(n["cells"][5]["source"])
    assert '["Pearson"], bins=20' in code and 'facecolor=\'0.5\'' in code
    img=base64.b64decode("".join(n['cells'][5]['outputs'][0]['data']['image/png']))
    a=np.asarray(Image.open(io.BytesIO(img)).convert("RGB"))
    assert a.shape==(190,291,3)
    # Tick labels 0,5,10,15 were read from the original PNG. Horizontal tick marks can be located independently.
    tick_y=np.array([126,93,61,28]);assert np.all(a[tick_y,62,:]==0)
    body=(a[11:126,67:277,:]==128).all(axis=2)
    _,cx=np.where(body);x0=67+cx.min();width=cx.max()-cx.min()+1
    centres=np.floor(x0+width*(np.arange(20)+.5)/20).astype(int)
    def height(x):return 126-(np.flatnonzero(np.all(a[11:126,x,:]==128,axis=1)).min()+11)
    ppu=(tick_y[0]-tick_y[-1])/15;bins=[]
    for x in centres:
        h=height(x);count=round(h/ppu)
        assert abs(count*ppu-h)<=1.1 and all(round(height(j)/ppu)==count for j in [x-1,x,x+1])
        bins.append(count)
    finite=sum(bins)
    text="".join(n["cells"][8]["outputs"][0]["text"]);fractions=list(map(float,text.split()))
    candidates=[m for m in range(finite,301) if all(abs(v*m-round(v*m))<1e-8 for v in fractions)]
    assert candidates==[206]
    j=candidates[0];absolute=[round(v*j) for v in fractions]
    report=dict(status="PASS",source_notebook_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),source_pearson_histogram_png_sha256=hashlib.sha256(img).hexdigest(),
                source_dataset="SVZ, Buckley et al.; TISSUE SpaGE calibration notebook",finite_pearson_genes=finite,
                pearson_histogram_counts_left_to_right=bins,readable_y_ticks=dict(values=[0,5,10,15],pixels=tick_y.tolist()),
                eligible_gene_denominator=j,source_fraction_near_far_levene_bonferroni=dict(NSC=fractions[0],T_cell=fractions[1]),
                significant_genes_by_comparison=dict(NSC=absolute[0],T_cell=absolute[1]),test="Median-centered Levene on imputed expression in near versus far cells, separately for NSC and T-cell neighborhoods. The notebook compares raw P with 0.05 / number of genes.",
                qualification="The deposited histogram and two printed original fractions identify the denominator uniquely among integer sizes from the plotted finite genes through the 300-gene measured panel. The per-gene P values and intermediate H5AD are referenced by the notebook but absent from the audited release.")
    (stage/"STUDY-TISSUE.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);a=p.parse_args();run(a.stage)
