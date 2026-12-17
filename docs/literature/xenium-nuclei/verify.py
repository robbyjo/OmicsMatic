# SPDX-License-Identifier: GPL-3.0-or-later
"""Check native morphology, calibrated assignment and sparse counts using synthetic images only."""
import argparse
from collections import Counter
import csv
from decimal import Decimal, ROUND_FLOOR
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
import scipy
from scipy import ndimage as ndi
import skimage
from skimage import filters, morphology, segmentation
import tifffile


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def save(path, rows):
    with path.open("w",encoding="utf8",newline="") as stream:
        csv.writer(stream,delimiter="\t",lineterminator="\n").writerows(rows)


def read(path):
    with path.open(encoding="utf8",newline="") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def cli(args,root,tag,mode,image,*extras,table="points.tsv",code=0):
    command=[args.java.resolve(),"-jar",args.jar.resolve(),"xenium-nuclei",mode,"--input",image,
             "--transcripts",table,"--pixel-um","0.5","--origin-um","-5,2.5","--features","panel.tsv",
             "--out",tag,*extras,"--no-config","--no-log"]
    p=subprocess.run(command,cwd=root,timeout=120,text=True,capture_output=True,errors="replace")
    require(p.returncode==code,f"{tag} status {p.returncode} {p.stdout} {p.stderr}")
    path=root/tag
    require(json.loads((path/"analysis-status.json").read_bytes())["exit_code"]==code,"status "+tag)
    if code:
        marker="SKIP3" if code==3 else "FAIL2"
        require(marker in p.stderr and marker in (path/"WARNINGS.md").read_text(encoding="utf8"),"warning "+tag)
        require(not list(path.glob("*.tsv")) and not list(path.glob("*.tif")),"partial output "+tag)
    return path


def segment(stack,threshold=None):
    # Independent operations. Include a one-pixel background margin even for objects on crop edges.
    mip=stack.max(axis=0)
    fg=np.pad(mip>(filters.threshold_otsu(mip) if threshold is None else threshold),1)
    distance=ndi.distance_transform_edt(fg)
    maxima=morphology.local_maxima(distance,connectivity=2)
    seeds,n=ndi.label(maxima,structure=np.ones((3,3)))
    raw=segmentation.watershed(-distance,seeds,connectivity=np.ones((3,3)),mask=fg)[1:-1,1:-1]
    filtered=np.zeros_like(raw)
    label=0
    for key in range(1,n+1):
        chosen=raw==key
        if np.mean(mip[chosen]<100)>=.95:
            continue
        label+=1
        filtered[chosen]=label
    return filtered.astype(np.uint32)


def coordinates(value,origin):
    return int(((Decimal(value)-Decimal(origin))/Decimal("0.5")).to_integral_value(rounding=ROUND_FLOOR))


def check(path,labels,distance,rows):
    cells=segmentation.expand_labels(labels,distance=distance/.5)
    h,w=labels.shape
    assignments=read(path/"assignments.tsv")
    require(len(rows)==len(assignments),"number of assignments")
    counts=[Counter(),Counter()]
    for p,r in zip(rows,assignments):
        x=coordinates(p["x_location"],"-5")
        y=coordinates(p["y_location"],"2.5")
        inside=0<=x<w and 0<=y<h
        n,c=(int(labels[y,x]),int(cells[y,x])) if inside else (0,0)
        location="outside" if not inside else "nuclear" if n else "expanded" if c else "background"
        require(p["transcript_id"]==r["transcript_id"] and (int(r["nucleus_label"]),int(r["cell_label"]))==(n,c)
                and r["location"]==location,"assignment "+str(r))
        passing=float(p["qv"])>=20
        require(r["pass_q20"]==str(passing).lower(),"QV")
        if passing:
            for count,ident in zip(counts,[n,c]):
                if ident:
                    count[(ident,p["feature_name"])]+=1
    require(read(path/"features.tsv")==read(path.parent/"panel.tsv"),"complete feature panel")
    fingerprints={}
    for kind,image,want,filename in zip(("nucleus","cell"),(labels,cells),counts,("nuclei.tif","cells.tif")):
        actual=tifffile.imread(path/filename)
        require(actual.dtype==np.uint32 and np.array_equal(image,actual),"label image mismatch "+path.name+" "+kind+
                " "+str(np.sum(actual!=image))+" pixels")
        fingerprints[kind+"_sha256"]=sha256(actual.tobytes()).hexdigest()
        reported=read(path/(kind+"-counts.tsv"))
        matrix={(int(r["label"]),r["feature_name"]):int(r["count"]) for r in reported}
        require(len(matrix)==len(reported) and matrix==dict(want),"sparse counts "+kind)
        stats=read(path/(kind+"-objects.tsv"))
        require({int(r["label"]) for r in stats}==set(np.unique(image))-{0},"all objects")
        for obj in stats:
            key=int(obj["label"])
            yy,xx=np.where(image==key)
            require(float(obj["area_um2"])==len(xx)/4 and int(obj["pixels"])==len(xx),"area "+kind)
            require(math.isclose(float(obj["centroid_x_um"]),-5+(xx.mean()+.5)*.5,abs_tol=1e-12)
                    and math.isclose(float(obj["centroid_y_um"]),2.5+(yy.mean()+.5)*.5,abs_tol=1e-12),"centroid "+kind)
            subset=[v for (label,_),v in want.items() if label==key]
            require(int(obj["total_features_counted"])==sum(subset) and int(obj["distinct_features"])==len(subset),"feature totals")
    return {"nuclei":int(len(np.unique(labels[labels>0]))),"distance_um":distance,"assignment_rows":len(rows),
            "mask_pixels_compared":2*h*w,"different_pixels":0,"nuclear_q20":sum(counts[0].values()),
            "cell_q20":sum(counts[1].values()),**fingerprints}


def verify(args,root):
    h,w=102,151
    yy,xx=np.mgrid[:h,:w]
    dapi=np.full((3,h,w),10,np.uint16)
    for k,(y,x,r) in enumerate([(19,17,6),(19,28,6),(39,87,9),(84,123,5),(83,23,6)]):
        dapi[k%3][(yy-y)**2+(xx-x)**2<=r*r]=65000
    tifffile.imwrite(root/"dapi.tif",dapi,photometric="minisblack",metadata=None)
    labels=segment(dapi)
    require(int(labels.max())==5,"touching nuclei control")
    dim=np.zeros((1,h,w),np.uint8)
    for x,bright in [(20,1),(60,2)]:
        dim[0,30:34,x:x+5]=50
        dim[0,30,x:x+bright]=100
    tifffile.imwrite(root/"filter.tif",dim[0],photometric="minisblack",metadata=None)
    # One of twenty bright pixels is removed by the inclusive 95% dim rule. Two of twenty survive.
    filtered=segment(dim,10)
    require((filtered>0).sum()==20 and filtered[31,63]==1 and filtered[31,22]==0,"filter control")
    supplied=np.zeros((h,w),np.uint32)
    supplied[14:25,12:20]=70001
    supplied[14:25,26:33]=17
    supplied[92:96,1:4]=8
    tifffile.imwrite(root/"labels.tif",supplied,photometric="minisblack",metadata=None)
    panel=[["feature_name","feature_type"],["G1","Gene Expression"],["G2","Gene Expression"],
           ["Neg_1","Negative Control Probe"],["Absent","Gene Expression"]]
    save(root/"panel.tsv",panel)
    points=[["transcript_id","feature_name","x_location","y_location","qv","z_location"]]
    samples=[(17,19,20),(17,19,19.99),(17,19,31),(22,19,27),(28,19,21),(34,19,20),
             (87,39,27),(123,84,99),(22.999,19,20),(63,31,25),(22,31,25),(-.1,19,25),
             (151,19,23),(12,102,32),(0,0,24),(148,2,17)]
    samples.extend((x+.5,y+.5,20+(x+y)%13) for y in range(0,h,4) for x in range(0,w,5))
    for i,(x,y,qv) in enumerate(samples):
        points.append([f"T{i}",panel[i%3+1][0],x*.5-5,y*.5+2.5,qv,i%4])
    save(root/"points.tsv",points)
    rows=read(root/"points.tsv")
    cases={}
    for tag,mode,path,truth,radius,extra in [
        ("r045","resegment","dapi.tif",labels,15,[]),
        ("nuclear","resegment","dapi.tif",labels,0,["--expansion-um","0"]),
        ("dapi_filter","resegment","filter.tif",filtered,5,["--threshold","10","--expansion-um","5"]),
        ("existing","count","labels.tif",supplied,5,["--expansion-um","5"]),
        ("recount","count","r045/nuclei.tif",labels,15,["--expansion-um","15"])]:
        result=cli(args,root,tag,mode,path,*extra)
        cases[tag]=check(result,truth,radius,rows)
    require(cases["r045"]==cases["recount"],"label reimport")
    save(root/"duplicate.tsv",points+[points[1]])
    (root/"invalid.tif").write_bytes(b"invalid")
    cli(args,root,"absent","resegment","missing.tif",code=3)
    cli(args,root,"invalid","resegment","invalid.tif",code=2)
    cli(args,root,"duplicates","count","labels.tif",table="duplicate.tsv",code=2)
    inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in sorted(root.iterdir()) if p.is_file()}
    return {"jar_sha256":sha256(args.jar.read_bytes()).hexdigest(),"numpy":np.__version__,"scipy":scipy.__version__,
            "skimage":skimage.__version__,"tifffile":tifffile.__version__,"synthetic_inputs":inputs,"cases":cases,
            "exit_codes":{"missing_image":3,"invalid_image":2,"duplicate_id":2}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("source","java","jar","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    args=parser.parse_args()
    args.source.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(prefix="nuclear controls ",dir=args.source.resolve()) as tmp:
        result=verify(args,Path(tmp))
    with args.out.open("x",encoding="utf8",newline="\n") as f:
        json.dump(result,f,indent=2,sort_keys=True)
        f.write("\n")
