"""Numerically compare the original, registered multi-gigabyte image/mask and semantically complete IPR record."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import h5py
import numpy as np
import tifffile


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for data in iter(lambda:f.read(4<<20),b""):h.update(data)
    return h.hexdigest()


def image(a,b,temporary):
    with tempfile.TemporaryDirectory(dir=temporary) as tmp:
        paths=[Path(tmp)/f"pixels-{i}" for i in range(2)]
        x,y=[tifffile.imread(str(f),out=str(p)) for f,p in zip((a,b),paths)]
        if x.shape!=y.shape or x.dtype!=y.dtype:raise ValueError("Registered TIFF shape or dtype differs")
        mismatches=0
        foreground=0
        maximum=0
        for i in range(0,x.shape[0],48):
            left,right=x[i:i+48],y[i:i+48]
            mismatches+=int(np.count_nonzero(left!=right))
            foreground+=int(np.count_nonzero(left))
            if mismatches:maximum=max(maximum,int(np.max(abs(left.astype("int64")-right.astype("int64")))))
        return {"shape":list(x.shape),"dtype":str(x.dtype),"channel_values":int(x.size),
                "differing_channel_values":mismatches,"nonzero_direct_channel_values":foreground,
                "maximum_absolute_difference":maximum,"direct_sha256":sha(a),"packaged_sha256":sha(b)}


def ipr(a,b):
    differences=[]
    checked=0
    def eq(x,y):
        u,v=np.asarray(x),np.asarray(y)
        if u.shape!=v.shape or u.dtype!=v.dtype:return False
        if u.dtype.kind in "fc":return np.array_equal(u,v,equal_nan=True)
        return np.array_equal(u,v)
    with h5py.File(a) as left,h5py.File(b) as right:
        def names(h):
            out=[];h.visit(out.append)
            return sorted(["/",*out])
        if names(left)!=names(right):raise ValueError("Original IPR member sets differ")
        for name in names(left):
            x,y=left[name],right[name]
            if set(x.attrs)!=set(y.attrs):raise ValueError("IPR attribute keys differ in "+name)
            for k in sorted(x.attrs):
                checked+=1
                if not eq(x.attrs[k],y.attrs[k]):differences.append(name+"@"+k)
            if isinstance(x,h5py.Dataset):
                checked+=1
                if not eq(x[()],y[()]):differences.append(name)
    return {"compared_attributes_and_datasets":checked,"differing_fields":differences,
            "direct_sha256":sha(a),"packaged_sha256":sha(b)}


def run(jar,direct,packaged,temporary,out):
    def one(pattern):
        entries=list(direct.glob(pattern))
        if len(entries)!=1:raise ValueError("Expected exactly one "+pattern)
        return entries[0]
    rec=ipr(one("*.ipr"),packaged/"registered.ipr")
    picture=image(one("*_regist.tif"),packaged/"registered-image.tif",temporary)
    mask=image(one("*_tissue_cut.tif"),packaged/"registered-tissue-mask.tif",temporary)
    r=json.loads((packaged/"original-result.json").read_text())
    ok=not rec["differing_fields"] and picture["differing_channel_values"]==0 and mask["differing_channel_values"]==0
    result={"status":"PASS" if ok else "DIFFERENCES","case":"registration","operation":"register-original","jar_sha256":sha(jar),
            "direct_exit":0,"packaged_exit":0,"image_manifest_sha256":r["image_manifest_sha256"],
            "original_stages":r["stages"],"products":{"registered.ipr":rec,"registered-image.tif":picture,
                                                      "registered-tissue-mask.tif":mask}}
    with out.open("x") as fh:json.dump(result,fh,indent=2);fh.write("\n")
    if not ok:raise ValueError("Non-identical original result; see registration comparison")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ("jar","direct","packaged","temporary","out"):parser.add_argument("--"+n,type=Path,required=True)
    run(**vars(parser.parse_args()))
