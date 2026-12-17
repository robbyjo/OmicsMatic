# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native tile projections against an independent full-volume NumPy reconstruction."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from xml.etree import ElementTree
import numpy as np
import tifffile


def require(value, label):
    if not value:
        raise ValueError(label)


def write(path, rows):
    with path.open("w",newline="",encoding="utf8") as f:
        csv.writer(f,delimiter="\t",lineterminator="\n").writerows(rows)


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def invoke(root,args,tag,manifest,*extra,expected=0):
    cmd=[args.java.resolve(),"-Xmx128m","-jar",args.jar.resolve(),"tile-projection","stitch","--input",manifest,
         "--spacing-um","0.097,0.097,1","--out",tag,*extra,"--no-log","--no-config"]
    p=subprocess.run(cmd,cwd=root,capture_output=True,text=True,errors="replace",timeout=180)
    require(p.returncode==expected,f"{tag} code {p.returncode}\n{p.stdout}\n{p.stderr}")
    dest=root/tag
    require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"]==expected,"exit status")
    if expected:
        marker="FAIL2" if expected==2 else "SKIP3"
        require(marker in p.stderr and marker in (dest/"WARNINGS.md").read_text(encoding="utf8"),"diagnostic "+tag)
        require(not list(dest.glob("*.tif")) and not list(dest.glob("*.tsv")),"partial output "+tag)
    return dest


def generate(root,tag,shape,locations,groups,split):
    depth,h,w=shape
    rows=[["cycle","channel","tile","x_um","y_um","path"]+(["z"] if split else [])]
    expected=[["cycle","channel","depth","tiles"]]
    data={}
    for i,(cycle,channel,dtype) in enumerate(groups):
        expected.append([cycle,channel,depth,len(locations)])
        planes=[]
        for j,(left,top) in enumerate(locations):
            # Force discordant maxima in overlaps, including samples above signed limits.
            v=np.arange(depth*h*w,dtype=np.uint32).reshape(depth,h,w)
            tile=((v*197+31*j+2053*i)%(np.iinfo(dtype).max+1)).astype(dtype)
            tile[:,0,0]=0
            tile[(i+j)%depth,h//2,:]=np.iinfo(dtype).max
            planes.append(tile)
            prefix=[cycle,channel,"T"+str(j),f"{-2.3+left*.097:.8f}",f"{4.2+top*.097:.8f}"]
            for k in range(depth if split else 1):
                path=f"{tag} {i}-{j}-{k}.tif"
                tifffile.imwrite(root/path,tile[k] if split else tile,photometric="minisblack",
                                 metadata=None,byteorder=">" if j%2 else "<",compression="deflate" if j%2 else None)
                rows.append(prefix+[path]+([k+1] if split else []))
        data[(cycle,channel)]=planes
    write(root/(tag+".tsv"),[rows[0],*reversed(rows[1:])])
    write(root/(tag+"-expected.tsv"),expected)
    return data,rows


def reconstruction(planes,locations,overlap,order):
    depth,h,w=planes[0].shape
    height=max(t for _,t in locations)+h
    width=max(l for l,_ in locations)+w
    volume=np.zeros((len(planes),depth,height,width),dtype=np.float64)
    valid=np.zeros((len(planes),height,width),dtype=bool)
    for n,(block,(x,y)) in enumerate(zip(planes,locations)):
        volume[n,:,y:y+h,x:x+w]=block
        valid[n,y:y+h,x:x+w]=True
    count=valid.sum(axis=0)
    def combine(images):
        if overlap=="mean":
            return np.floor(images.sum(axis=0)/np.maximum(count,1)+.5)
        return images.max(axis=0)
    if order=="project-first":
        expected=combine(volume.max(axis=1))
    else:
        expected=combine(volume).max(axis=0)
    return expected.astype(planes[0].dtype),count


def compare(directory, data, positions, overlap, order):
    projections=read(directory/"projections.tsv")
    require(len(projections)==len(data),"projections")
    require({(r["cycle"],r["channel"]) for r in projections}==set(data),"cycle and channel keys")
    require(len(read(directory/"layout.tsv"))==len(positions),"layout")
    sample_hash=sha256()
    samples=0
    for r in projections:
        key=(r["cycle"],r["channel"])
        expected,coverage=reconstruction(data[key],positions,overlap,order)
        require(int(r["depth"])==len(data[key][0]) and int(r["tiles"])==len(positions),"input count")
        with tifffile.TiffFile(directory/r["file"]) as tf:
            require(tf.is_ome and len(tf.pages)==1,"OME plane")
            meta=ElementTree.fromstring(tf.ome_metadata)
            image=meta.find("{*}Image")
            pixels=image.find("{*}Pixels")
            plane=pixels.find("{*}Plane")
            require(image.get("Name")==key[0] and pixels.find("{*}Channel").get("Name")==key[1],"OME labels")
            for axis,origin in [("X",-2.3),("Y",4.2)]:
                require(float(pixels.get("PhysicalSize"+axis))==.097 and
                        pixels.get("PhysicalSize"+axis+"Unit")=="µm" and
                        float(plane.get("Position"+axis))==origin and plane.get("Position"+axis+"Unit")=="µm","calibration")
            result=tf.asarray()
            require(result.dtype==expected.dtype and np.array_equal(result,expected),"pixel values "+str(key))
        sample_hash.update(result.tobytes())
        samples+=result.size
    measured=tifffile.imread(directory/"coverage.ome.tif")
    require(measured.dtype==np.uint16 and np.array_equal(coverage,measured),"coverage map")
    require((read(directory/"sources.tsv"))[0]["sha256"]!="","input audit")
    return {"order":order,"overlap":overlap,"projections":len(data),"pixels_compared":samples,
            "different_pixels":0,"output_pixels_sha256":sample_hash.hexdigest(),
            "max_coverage":int(coverage.max()),"uncovered_pixels":int((coverage==0).sum())}


def run(root,args):
    channels=["DAPI","Atto 425","Alexa Fluor 488","Cy3","Cy5"]
    groups=[(cycle,channel,np.uint8 if i==1 else np.uint16)
            for cycle in ["anchor",*[f"cycle{j}" for j in range(1,7)]] for i,channel in enumerate(channels)]
    loc=[(0,0),(8,0),(0,6),(8,6)]
    atlas,_=generate(root,"series",(3,9,13),loc,groups,False)
    cases={}
    out=invoke(root,args,"atlas","series.tsv","--expected","series-expected.tsv")
    cases["seven_cycles"]=compare(out,atlas,loc,"max","stitch-first")
    for row in read(out/"sources.tsv"):
        require(sha256((root/row["path"]).read_bytes()).hexdigest()==row["sha256"],"raw checksum")

    pieces,rows=generate(root,"split",(4,9,13),loc,[groups[0],groups[1],groups[-1]],True)
    for order in ["stitch-first","project-first"]:
        out=invoke(root,args,order,"split.tsv","--expected","split-expected.tsv","--overlap","mean","--order",order)
        cases[order]=compare(out,pieces,loc,"mean",order)
    require(cases["stitch-first"]["output_pixels_sha256"]!=cases["project-first"]["output_pixels_sha256"],"order contrast")

    positions=[(0,0),(700,0)]
    bands,_=generate(root,"bands",(2,829,817),positions,[groups[0]],False)
    out=invoke(root,args,"banded","bands.tsv","--overlap","mean")
    cases["banded"]=compare(out,bands,positions,"mean","stitch-first")
    gaploc=[(0,0),(14,0)]
    sparse,_=generate(root,"sparse",(2,7,11),gaploc,[groups[1]],False)
    out=invoke(root,args,"gaps","sparse.tsv","--allow-gaps","true")
    cases["masked_gaps"]=compare(out,sparse,gaploc,"max","stitch-first")

    write(root/"short.tsv",rows[:-1])
    write(root/"missing.tsv",[rows[0],["anchor","DAPI","A",0,0,"absent.tif",1]])
    write(root/"invalid.tsv",[["invalid"]])
    invoke(root,args,"absent","missing.tsv",expected=3)
    invoke(root,args,"bad_manifest","invalid.tsv",expected=2)
    invoke(root,args,"incomplete","short.tsv","--expected","split-expected.tsv",expected=2)
    invoke(root,args,"bad_coverage","sparse.tsv",expected=2)
    sources=sorted(root.glob("*.tif"))
    source_digest=sha256()
    for path in sources:
        source_digest.update(path.name.encode("utf8")+b"\0"+sha256(path.read_bytes()).digest())
    return {"jar_sha256":sha256(args.jar.read_bytes()).hexdigest(),"numpy":np.__version__,"tifffile":tifffile.__version__,
            "synthetic_tiffs":len(sources),"synthetic_tiffs_sha256":source_digest.hexdigest(),
            "cases":cases,"diagnostic_exit_codes":{"missing_tile_file":3,"bad_manifest":2,"incomplete_z":2,"coverage_gap":2}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("source","java","jar","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    args=parser.parse_args()
    args.source.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(prefix="tile comparisons ",dir=args.source.resolve()) as directory:
        results=run(Path(directory),args)
    with args.out.open("x",encoding="utf8",newline="\n") as output:
        json.dump(results,output,indent=2,sort_keys=True)
        output.write("\n")
