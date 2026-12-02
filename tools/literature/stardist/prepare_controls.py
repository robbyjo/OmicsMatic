"""Prepare reproducible crops from the two GSE253852 slides and split the upstream 3D fixture."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import cv2
import numpy as np
import tifffile

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def slides(ref, out):
    records = []
    for slide in sorted(ref.glob("*_image.btf.gz")):
        sample = slide.name.split("_")[0]
        with gzip.open(next(ref.glob(sample+"*scalefactors*"))) as stream:
            original_mpp = json.load(stream)["microns_per_pixel"]
        temp = out/(sample+".btf")
        with gzip.open(slide) as source, temp.open("xb") as dest:
            shutil.copyfileobj(source, dest, 4*1024*1024)
        try:
            bgr = cv2.imread(str(temp), cv2.IMREAD_COLOR)
            if bgr is None:
                raise ValueError("OpenCV could not read the original slide "+sample)
            for mpp in ([0.5,0.38] if sample=="GSM8874474" else [0.5]):
                dim = (np.asarray(bgr.shape[:2])*original_mpp/mpp).astype(int)[::-1]
                scaled = cv2.resize(bgr,dim,interpolation=cv2.INTER_AREA)
                # Choose a well-stained 1024-square tile by chroma, using a decimated grid.
                scores = []
                for y in range(0,scaled.shape[0]-1023,512):
                    for x in range(0,scaled.shape[1]-1023,512):
                        patch=scaled[y:y+1024:16,x:x+1024:16].astype("int16")
                        score=np.sum((patch.max(axis=2)-patch.min(axis=2)>32)&(patch.min(axis=2)<175))
                        scores.append((int(score),y,x))
                _,y,x=max(scores)
                name=sample+"-"+str(mpp)+".png"
                if not cv2.imwrite(str(out/name),scaled[y:y+1024,x:x+1024]):
                    raise IOError(name)
                records.append(dict(file=name,sha256=sha(out/name),source=slide.name,original_mpp=original_mpp,
                                    target_mpp=mpp,raw_shape_yx=list(bgr.shape[:2]),scaled_shape_yx=list(scaled.shape[:2]),
                                    crop_origin_yx=[y,x],shape_yx=[1024,1024]))
                del scaled
        finally:
            temp.unlink()
    return records

def fluorescence(ref,out):
    raw=tifffile.imread(ref/"img2d.tif")
    if raw.min()<0 or raw.max()>255:
        raise ValueError("The pinned fluorescence control must fit losslessly in 8 bits")
    if not cv2.imwrite(str(out/"fluorescence-8bit.png"),raw.astype("uint8")):
        raise IOError("Could not write fluorescence control")

def main():
    p=argparse.ArgumentParser()
    p.add_argument("references",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    a.output.mkdir()
    cv2.setNumThreads(1)
    crops=slides(a.references,a.output)
    fluorescence(a.references,a.output)
    img=tifffile.imread(a.references/"img3d.tif")
    mask=tifffile.imread(a.references/"mask3d.tif")
    rows=["split\timage\tlabels"]
    for split,region in [("train",slice(None,img.shape[1]//2)),("validation",slice(img.shape[1]//2,None))]:
        image=split+"-image.tif"
        labels=split+"-labels.tif"
        tifffile.imwrite(a.output/image,img[:,region,:],metadata={"axes":"ZYX"})
        tifffile.imwrite(a.output/labels,mask[:,region,:],metadata={"axes":"ZYX"})
        rows.append("\t".join([split,image,labels]))
    (a.output/"pairs.tsv").write_text("\n".join(rows)+"\n")
    config=dict(rays=24,anisotropy=[1,1,1],grid=[1,1,1],patch_size=[16,16,16],epochs=2,
                steps_per_epoch=2,batch_size=1,seed=42,unet_n_depth=1,unet_n_filter_base=8,validation_patches=1)
    (a.output/"config.json").write_text(json.dumps(config,indent=2)+"\n")
    (a.output/"crops.json").write_text(json.dumps(crops,indent=2)+"\n")

if __name__=="__main__":
    main()
