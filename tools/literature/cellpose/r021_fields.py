"""Select eight published R021 fields using coarse DAPI alone, then restore label pixels."""
import argparse
import hashlib
import json
import time
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import tifffile
from numcodecs import get_codec
from skimage.filters import threshold_otsu

SECTIONS = {97: "joint", 107: "leg", 103: "shoulder", 98: "knee"}
BASE = "https://webatlas.sanger.ac.uk/s3/public"
FIELD = 1024
LEVEL = 6


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n", encoding="utf8")


class Source:
    def __init__(self, root):
        self.root = root
        self.members = {}

    def get(self, url):
        key = (url.split("/s3/public/", 1)[1] if "/s3/public/" in url else
               "anndata/" + url.split("/developing-skeleton-atlas/iss/", 1)[1])
        assert "?" not in key and ".." not in key
        dest = self.root / key
        dest.parent.mkdir(parents=True, exist_ok=True)
        if not dest.exists():
            for attempt in range(4):
                try:
                    with urllib.request.urlopen(url, timeout=75) as stream:
                        data = stream.read()
                    dest.write_bytes(data)
                    break
                except OSError:
                    if attempt == 3:
                        raise
                    time.sleep(1 + attempt)
        raw = dest.read_bytes()
        self.members[key] = {"url": url, "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest()}
        return raw


def base(site, kind):
    return f"{BASE}/KT_JNT_{site}/KT_JNT-{site}-{kind}.zarr"


def metadata(src, site, kind, level):
    return json.loads(src.get(f"{base(site, kind)}/0/{level}/.zarray"))


def chunk(src, site, kind, level, yi, xi, meta):
    assert meta["dimension_separator"] == "/" and meta["order"] == "C" and meta["chunks"][:3] == [1, 1, 1]
    data = src.get(f"{base(site, kind)}/0/{level}/0/0/0/{yi}/{xi}")
    raw = get_codec(meta["compressor"]).decode(data)
    return np.frombuffer(raw, dtype=meta["dtype"]).reshape(meta["chunks"][-2:])


def region(src, site, kind, level, y, x, h, w):
    meta = metadata(src, site, kind, level)
    ny, nx = meta["chunks"][-2:]
    assert 0 <= y < y+h <= meta["shape"][-2] and 0 <= x < x+w <= meta["shape"][-1]
    result = np.empty((h,w),dtype=np.dtype(meta["dtype"]).newbyteorder("="))
    for yi in range(y//ny, (y+h-1)//ny + 1):
        for xi in range(x//nx, (x+w-1)//nx + 1):
            sy, sx = max(y, yi*ny), max(x, xi*nx)
            ey, ex = min(y+h,(yi+1)*ny), min(x+w,(xi+1)*nx)
            tile = chunk(src,site,kind,level,yi,xi,meta)
            result[sy-y:ey-y,sx-x:ex-x] = tile[sy-yi*ny:ey-yi*ny,sx-xi*nx:ex-xi*nx]
    return result


def select(src, site):
    channels = [e.get("Name") for e in ET.fromstring(src.get(base(site,"raw") + "/OME/METADATA.ome.xml")).iter()
                if e.tag.split("}")[-1] == "Channel"]
    assert channels[0] == "c01 DAPI" and len(channels) == 35, channels
    for kind in ("raw","label"):
        for key in (".zattrs","0/.zattrs"):
            src.get(base(site,kind)+"/"+key)
    h,w = metadata(src,site,"raw",0)["shape"][-2:]
    assert metadata(src,site,"label",0)["shape"][-2:] == [h,w]
    h6,w6 = metadata(src,site,"raw",LEVEL)["shape"][-2:]
    assert abs(h6*64-h)<64 and abs(w6*64-w)<64
    thumb = region(src,site,"raw",LEVEL,0,0,h6,w6)
    threshold = float(threshold_otsu(thumb))
    candidates = [(y,x) for y in range(h//FIELD) for x in range(w//FIELD)
                  if np.mean(thumb[y*16:y*16+16,x*16:x*16+16] > threshold) >= 0.30]
    if len(candidates)<2:
        raise ValueError("Insufficient fields for prespecified DAPI selection")
    ys,xs = np.array(candidates).T
    fields = []
    for q in (.25,.75):
        target_y,target_x = np.median(ys),np.quantile(xs,q)
        eligible = [p for p in candidates if p not in fields]
        fields.append(min(eligible,key=lambda p:((p[0]-target_y)**2+(p[1]-target_x)**2,p)))
    return {"shape_yx":[h,w],"DAPI_channel":channels[0],"channels":len(channels),
            "coarse_otsu":threshold,"eligible_fields":len(candidates),
            "start_yx":[[y*FIELD,x*FIELD] for y,x in fields]}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    root=args.out
    root.mkdir(parents=True,exist_ok=True)
    src=Source(root/"refs")
    selections = {site:select(src,site) for site in SECTIONS.values()}
    write_json(root/"selection.json",selections)
    for site, choice in selections.items():
        for side,(y,x) in zip(("left","right"),choice["start_yx"]):
            field=root/"fields"/(site+"-"+side)
            field.mkdir(exist_ok=True,parents=True)
            for kind in ("raw","label"):
                arr=region(src,site,kind,0,y,x,FIELD,FIELD)
                tifffile.imwrite(str(field/(kind+".tif")),arr,photometric="minisblack")
                print(site,side,kind,arr.shape,arr.dtype,flush=True)
    write_json(root/"source-members.json",src.members)


if __name__=="__main__":
    main()
