"""Verify the P191 notebook, published chart coordinates, and its public model table."""
import argparse
import base64
import hashlib
import io
import json
import re
from pathlib import Path

import fitz
from PIL import Image

COMMIT = "1067e192b0fb6182ec2f8f58bf1eb282e0090cfb"
SHA = "93c268d9dfe41e6d6faaa8f1fd718b1708b3d4e091f451469054e9c27d91b638"
DISEASES = ["asthma","ckd","coronary_heart_disease","hypercholesterolemia","breast_cancer","prostate_cancer"]
# Independently transcribed printed labels from the notebook output and the journal Figure 2 C-H.
LABELS = [[.243,.119,.156,.075,.255],[.496,.122,.133,.561,.26],[.424,.047,.239,.775,.319],
          [.252,.071,.151,.554,.052],[.23,.081,.268,.587],[.285,.139,.487,1.149]]
GROUPS = ["MCA","PC","PGS","Age","Gender"]

def sha(data):
    return hashlib.sha256(data).hexdigest()

def bars(im, start):
    rgb=im.convert("RGB")
    w,h=rgb.size
    px=rgb.load()
    found={}
    for column in range(3):
        lo=round(w*column/3);hi=round(w*(column+1)/3)
        runs=[];active=[]
        for y in range(int(start*h)+1,h):
            xs=[x for x in range(lo,hi) if all(abs(a-b)<23 for a,b in zip(px[x,y],(252,174,65)))]
            if len(xs)>=6:active.append(xs[-1]-xs[0]+1)
            elif active:runs.append(active);active=[]
        if active:runs.append(active)
        widths=[run[len(run)//2] for run in runs if len(run)>=4]
        lens=[len(LABELS[column]),len(LABELS[column+3])]
        if len(widths)!=sum(lens):raise ValueError((column,widths,lens))
        found[column],found[column+3]=widths[:lens[0]],widths[lens[0]:]
    return found

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("notebook","tree","pdf","panels","out"):p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    raw=a.notebook.read_bytes();assert sha(raw)==SHA
    cells=json.loads(raw)["cells"];tree=json.loads(a.tree.read_bytes())["tree"]
    paths=[o["path"] for o in tree if o["type"]=="blob"]
    assert len(paths)==11 and sum(x.endswith(".ipynb") for x in paths)==10
    src=lambda i:"".join(cells[i]["source"])
    texts=lambda c:"".join("".join(o.get("text",[])) for o in cells[c]["outputs"])
    images={i:next(base64.b64decode(o["data"]["image/png"]) for o in cells[i]["outputs"] if "image/png" in o.get("data",{})) for i in [148,152,156,160]}
    session=texts(189)
    if not session:session=str(cells[189]["outputs"])
    for token in ("kernelshap_0.9.1","glmnet_4.1-8","dplyr_1.2.0","4.5.0"):assert token in session
    assert "saveRDS" in src(125) and "all_models.rds" in src(125)
    assert 'type = "link"' in src(146) and "rowSums(shap_mat" in src(146)
    assert "500 /" in src(146) and "250 /" in src(146)
    assert "initial_split" in src(118) and "strata = male" in src(118)
    assert not any(x.lower().endswith((".rds",".rdata")) for x in paths)
    pbytes=a.pdf.read_bytes();assert sha(pbytes)=="f9520d9ac1d96350af7dc8f10002b23ca4a455e5009cbe67ca1c319e1b379cab"
    doc=fitz.open(stream=pbytes,filetype="pdf");fig=doc.extract_image(doc[8].get_images()[0][0])["image"]
    aimg=Image.open(io.BytesIO(images[148]));bimg=Image.open(io.BytesIO(fig))
    left,right=bars(aimg,0),bars(bimg,.45)
    records=[]
    for i,d in enumerate(DISEASES):
        labels=LABELS[i];comparisons={}
        for typ,width in (("notebook",left[i]),("journal",right[i])):
            fit=sum(w*v for w,v in zip(width,labels))/sum(v*v for v in labels)
            err=max(abs(w-v*fit) for w,v in zip(width,labels))
            if err>5.0:raise ValueError((d,typ,width,err))
            comparisons[typ]=dict(width_pixels=width,max_width_error_pixels=err)
        records.append(dict(disease=d,labels=dict(zip(GROUPS,labels)),geometry=comparisons))
    maxima=re.findall(r"([^\n\x22]+?) \| Max axis: (\d+) \| Max value: ([0-9.]+)",texts(156))
    assert len(maxima)==6
    result=dict(status="PASS",commit=COMMIT,notebook_sha256=SHA,files=paths,
      cell_sha256={i:sha(src(i).encode()) for i in [118,123,125,146,148,150,152,155,156,158,160,189]},
      aggregate_figure_png_sha256={i:sha(im) for i,im in images.items()},journal_pdf_sha256=sha(pbytes),
      journal_figure2_sha256=sha(fig),session=dict(R="4.5.0",kernelshap="0.9.1",glmnet="4.1-8",dplyr="1.2.0"),
      manuscript_full_model=json.loads(a.panels.read_bytes())["published"],
      figure2=dict(panels=records,printed_labels=28,check="All labels visually agree between the two public renders; per-panel proportional width independently verified."),
      figure3_axis_maxima=[dict(disease=s.strip(),axis=int(k),rounded_mean_abs=float(v)) for s,k,v in maxima],
      foreground_target=500,background_target=250,link="log odds",participant_shap_released=False)
    with a.out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")

if __name__=="__main__":main()
