"""Read the published P041 ED4A and P180 S10 aggregate trees directly from their native PDF figure rasters."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import json
import re
import subprocess

import numpy as np
from PIL import Image, ImageDraw

def runs(mask):
    indices=np.flatnonzero(mask)
    return [(int(g[0]),int(g[-1])) for g in np.split(indices,np.flatnonzero(np.diff(indices)>1)+1) if len(g)]

def trace(mask,levels,tip_column,tip_positions,labels,counts):
    # At each branching column, pair the two roots terminating at the ends of the vertical line.
    def at_x(x):return [r for r in runs(mask[:,x]) if r[1]-r[0]>=15]
    live={y:([label],label) for y,label in zip(tip_positions,labels,strict=True)}
    all_clades={tuple([label]) for label in labels}
    for x in reversed(levels):
        for lo,hi in at_x(x):
            kids=[min(live,key=lambda y:abs(y-v)) for v in (lo,hi)]
            if len(set(kids))!=2 or max(abs(y-v) for y,v in zip(kids,(lo,hi)))>3:raise ValueError("Unresolved tree branch")
            left,right=[live.pop(k) for k in kids]
            desc=left[0]+right[0];all_clades.add(tuple(desc))
            live[round((lo+hi)/2)]=(desc,"("+left[1]+","+right[1]+")")
    if len(live)!=1 or len(all_clades)!=2*len(labels)-1:raise ValueError("Published tree is incomplete")
    root=next(iter(live.values()))
    # Independent extraction by connected components. Discard each branch layer from the left
    # and identify the groups still connected at the right border, ignoring the joining coordinates above.
    image_clades=set();level_counts=[]
    for cut in [levels[0]-5]+[round((a+b)/2) for a,b in zip(levels,[*levels[1:],tip_column])]:
        region=Image.fromarray(np.where(mask[:,cut:tip_column+1],0,255).astype(np.uint8)).copy()
        groups=defaultdict(list);c=region.width-1
        for i,(y,label) in enumerate(zip(tip_positions,labels,strict=True),1):
            if region.getpixel((c,y))==0:ImageDraw.floodfill(region,(c,y),i)
            group=region.getpixel((c,y))
            if group==255:raise ValueError("Missing printed tip")
            groups[group].append(label)
        level_counts.append(len(groups));image_clades.update(tuple(g) for g in groups.values())
    if image_clades!=all_clades:raise ValueError("Tree-line and connected-component clades differ")
    oracle=[]
    for clade in sorted(image_clades,key=lambda c:(len(c),labels.index(c[0]))):
        members=Counter()
        for leaf in clade:members.update(counts[leaf])
        oracle.append(dict(leaves=list(clade),members=dict(sorted(members.items()))))
    return root[1]+";\n",oracle,level_counts

def write_tables(output,case,nwk,counts):
    (output/(case+".nwk")).write_text(nwk,encoding="utf8")
    with (output/(case+"-counts.tsv")).open("w",encoding="utf8",newline="") as f:
        tab=csv.writer(f,delimiter="\t",lineterminator="\n")
        tab.writerow(["leaf","population","count"])
        for leaf,rows in counts.items():
            for group,n in rows.items():tab.writerow((leaf,group,n))

def p180(image,tsv,out):
    a=np.asarray(Image.open(image).convert("RGB"));assert a.shape==(2344,1162,3)
    ink=a.max(axis=2)<140;y=[round((lo+hi)/2) for lo,hi in runs(ink[:,473])]
    counts=defaultdict(Counter)
    with tsv.open(encoding="utf8") as source:
        for r in csv.DictReader(source,delimiter="\t"):counts[r["leaf"]][r["population"]]+=int(r["count"])
    labels=[str(i+1) for i in range(len(y))]
    if list(counts)!=labels:raise ValueError("Raster leaves differ from transcription")
    nwk,oracle,level_counts=trace(ink,[53,88,124,158,194,229,264,300,334,370,405,440],473,y,labels,counts)
    write_tables(out,"P180-S10",nwk,counts)
    root=oracle[-1];focus=set(["CA","WA","EA","Sasun"])
    carrying={leaf for leaf in labels if focus.intersection(counts[leaf])}
    mrca=next(r for r in oracle if carrying.issubset(r["leaves"]))
    return dict(panel="Supplementary Fig. S10, physical page 11",image_sha256=sha256(image.read_bytes()).hexdigest(),
                terminal_groups=len(labels),internal_branches=len(labels)-1,named_populations=len(root["members"]),people=sum(root["members"].values()),
                focus_mrca=mrca,separated_groups_by_raster_cut=level_counts,oracle=oracle)

def p041(image,out):
    a=np.asarray(Image.open(image).convert("RGB"));assert a.shape==(1746,4250,3)
    right=2260;ink=(a[:,:right,:].max(axis=2)<100).T
    y=[round((u+v)/2) for u,v in runs(ink[:,550])]
    labels=["C%02d"%(i+1) for i in range(len(y))]
    bars=runs(ink[:,582])
    if len(y)!=23 or len(bars)!=23:raise ValueError("Expected 23 published tip groups")
    disc=np.rint(np.linspace(34.5,2208,78)).astype(int)
    swatches={"Tiwi-Bathurst":(1059,38),"Tiwi-Melville":(1059,105),"Titjikala":(1384,38),"Galiwinku":(1384,105),
              "Bundi":(1654,38),"Kuman":(1654,105),"Mendi":(1874,38),"Tari":(1874,105),"Marawaka":(2080,38)}
    def color(x,y):return np.median(a[y-3:y+4,x-3:x+4],axis=(0,1))
    palette=np.array([color(px,py) for px,py in swatches.values()])
    diffs=np.linalg.norm(np.asarray([color(x,599) for x in disc])[:,None,:]-palette[None,:,:],axis=2)
    if np.max(diffs.min(axis=1))>35 or np.min(np.partition(diffs,1,axis=1)[:,1]-diffs.min(axis=1))<30:raise ValueError("Ambiguous printed population color")
    counts={k:Counter() for k in labels}
    for x,kind in zip(disc,diffs.argmin(axis=1),strict=True):
        matches=[i for i,(lo,hi) in enumerate(bars) if lo-2<=x<=hi+2]
        if len(matches)!=1:raise ValueError("Unresolved aggregate terminal group")
        counts[labels[matches[0]]][list(swatches)[kind]]+=1
    nwk,oracle,level_counts=trace(ink,[180,247,314,381,448,515],550,y,labels,counts)
    write_tables(out,"P041-ED4A",nwk,counts)
    groups=oracle[-1]["members"]
    if sorted(groups.values())!=[5,5,5,5,5,6,13,15,19]:raise ValueError("Published group totals differ")
    # Figure C: take a single central color in each displayed cell. Export only group-level
    # counts for strong cross-group color; the whitened diagonal is a plotting convention.
    xx=np.rint(np.linspace(2513,4002,157)[1::2]).astype(int);yy=np.rint(np.linspace(1578,12,157)[1::2]).astype(int)
    matrix=a[yy[:,None],xx[None,:]].astype(int)
    blocks=np.repeat(["Titjikala","Tiwi-Bathurst","Tiwi-Melville","Galiwinku","PNG-HL"],[6,19,15,13,25])
    cross=Counter()
    for i in range(78):
        for j in range(i):
            if blocks[i]!=blocks[j] and min(255-matrix[i,j,2],255-matrix[j,i,2])>=128:
                cross[tuple(sorted([blocks[i],blocks[j]]))]+=1
    return dict(panel="Extended Data Fig. 4, physical page 17",image_sha256=sha256(image.read_bytes()).hexdigest(),published_mcmc_samples=78,
                published_maximum_a_posteriori_clusters=23,terminal_groups=len(labels),internal_branches=len(labels)-1,population_counts=groups,
                separated_groups_by_raster_cut=level_counts,panel_C=dict(displayed_cells=78*78,unordered_distinct_pairs=78*77//2,
                    threshold="Both reciprocal raster centers have a blue channel at least 128/255 below white (approximately midpoint of printed color scale).",
                    strong_cross_geography_pairs={" / ".join(k):v for k,v in cross.items()},maximum_diagonal_blue_difference_from_white=int(np.max(255-np.diag(matrix[:,:,2])))),
                oracle=oracle)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("paper_directory",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();src=a.paper_directory;a.output.mkdir(parents=True,exist_ok=True)
    doc=dict(status="PASS",P041=p041(src/"P041-ED4.png",a.output),P180=p180(src/"P180-S10.png",Path(__file__).resolve().parents[3]/"docs/literature/finestructure/paper-topologies/P180-S10-counts.tsv",a.output))
    (a.output/"FIGURE-CLADES.json").write_text(json.dumps(doc,indent=2)+"\n",encoding="utf8")
