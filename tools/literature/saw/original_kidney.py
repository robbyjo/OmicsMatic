"""Prepare a registered public mouse kidney spatial block with original gene, coordinate and exon counts."""
import argparse
from collections import Counter
import json
from pathlib import Path
import h5py
import numpy as np
from PIL import Image


def prepare(data, out, tile, tiles):
    out.mkdir(parents=True,exist_ok=False)
    x0 = y0 = 512 * tile
    resolution = 512 * tiles
    counts = Counter()
    with h5py.File(data/"C02533C1.rpi","r") as rpi:
        for group,name in [("CellMask","cell-mask"),("TissueMask","tissue-mask")]:
            # Original visualization only supplies bin2 masks. Expand each published pixel into 2x2 pixels.
            grid = rpi[f"HE/{group}/bin_2"]
            array = np.vstack([np.hstack([grid[f"{x}/{y}"][:] for x in range(tile,tile+tiles)])
                               for y in range(tile,tile+tiles)])
            if array.ndim != 2 or array.dtype != np.uint8:
                raise ValueError("Unexpected published mask")
            mask = np.repeat(np.repeat(array,2,axis=0),2,axis=1)
            counts[name+"_foreground_pixels"] = int(np.count_nonzero(mask))
            Image.fromarray(mask).save(out/(name+".tif"))
    with h5py.File(data/"C02533C1.gef","r") as hdf, (out/"block.gem").open("x") as gem:
        grp = hdf["geneExp/bin1"]
        expression = grp["expression"]
        len_expr = len(expression)
        genes = grp["gene"][:]
        ends = genes["offset"].astype(np.int64)+genes["count"]
        if ends[-1] != len(expression):
            raise ValueError("Invalid published gene range")
        ids = [x.decode() for x in genes["gene"]]
        gem.write("#FileFormat=GEMv0.1\n#SortedBy=geneID\n#BinSize=1\n#OffsetX=0\n#OffsetY=0\n")
        gem.write("geneID\tx\ty\tMIDCount\tExonCount\n")
        present = set()
        for first in range(0,len(expression),1000000):
            block = expression[first:first+1000000]
            sel = np.flatnonzero((block["x"]>=x0)&(block["x"]<x0+resolution)&
                                 (block["y"]>=y0)&(block["y"]<y0+resolution))
            if not len(sel):continue
            exons = grp["exon"][first:first+len(block)][sel]
            gidx = np.searchsorted(ends,first+sel,side="right")
            for g,row,exon in zip(gidx,block[sel],exons):
                gene = ids[g]
                x,y,n = int(row["x"])-x0,int(row["y"])-y0,int(row["count"])
                gem.write(f"{gene}\t{x}\t{y}\t{n}\t{int(exon)}\n")
                counts["expression_records"] += 1
                counts["molecules"] += n
                counts["exons"] += int(exon)
                present.add(gene)
        counts["genes"] = len(present)
    if min(counts[k] for k in ("expression_records","exons","cell-mask_foreground_pixels","tissue-mask_foreground_pixels")) <= 0:
        raise ValueError("Selected original coordinate block is empty")
    (out/"source.json").write_text(json.dumps({"chip":"C02533C1","origin_xy":[x0,y0],"shape":[resolution,resolution],
         "published_bin2_mask_expansion":2,"source_bin1_expression_records":len_expr,"counts":counts},indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--tile",type=int,required=True)
    p.add_argument("--tiles",type=int,default=1)
    prepare(**vars(p.parse_args()))
