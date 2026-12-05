"""Recover the prespecified per-donor subset of public P117 segmented adrenal cells."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path

import h5py
import numpy as np
from scipy import io, sparse

DONORS = {"female20": ("Female 20 years", None), "male13": ("Male 13 years", 20000), "male40": ("Male 40 years", 25000)}
SALT = "P117-RCTD-first-stage-v1"
ATLAS_SHA = "1859f51a44c5cdbd78781e3841aa4f02b8f668ec68ef6e6c1c4002ec3775a4de"
PARENTS = ["AdrenoMesen", "Medulla", "Endothelium", "Immune"]
CORTEX = {"BRIDGE","Fibro-Collagens","Fibro-FBLN1-CCDC80","Fibro-LUM-ADH1B","H19","PROG","TRANS-DCN","TRANS-RGS5",
          "TRANS-STEAP4","TRANS-TFPI2-USP53","VSMCs","ZF","ZF-CPB1","ZF-NEAT1","ZG-CCN3","ZG-CYP11B2","ZG-DLK1","ZG-HSD3B2","ZG-VCAN","ZR"}


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(4*1024*1024),b""):
            h.update(chunk)
    return h.hexdigest()


def string_values(dataset):
    return [x.decode() if isinstance(x,bytes) else str(x) for x in dataset[:]]


def categoricals(obs,key):
    codes=obs[key+"/codes"][:]
    labels=string_values(obs[key+"/categories"])
    return np.array([labels[i] if i>=0 else "" for i in codes])


def recover(f, rows, ids, out, offset, donor):
    counts=f["X"]
    ptr=counts["indptr"][:]
    totals=f["obs/nCount_RNA"][:]
    detected=f["obs/nFeature_RNA"][:]
    fine=categoricals(f["obs"],"CellTypesAnnotation")
    if not set(fine[rows]).issubset(CORTEX|set(PARENTS[1:])|{""}):
        raise ValueError("Unrecognized published final label; update the hierarchy mapping from the authors' notebook")
    view=f["obsm"]["X_"+donor.replace(" ","_")]
    i_blocks=[]; x_blocks=[]; pointers=[0]; labels=[]; residual=0.
    for row in rows:
        left,right=ptr[row:row+2]
        columns=counts["indices"][left:right]
        displayed=counts["data"][left:right]
        keep=displayed!=0
        columns,displayed=columns[keep],displayed[keep]
        if len(columns)!=detected[row] or not np.all(np.isfinite(displayed)) or np.any(displayed<=0):
            raise ValueError("Invalid detected count or displayed expression")
        abundance=np.expm1(displayed)
        multiplier=totals[row]/abundance.sum()
        candidate=abundance*multiplier
        integers=np.rint(candidate)
        residual=max(residual,float(np.max(np.abs(integers-candidate))))
        if (residual>=1e-8 or np.max(np.abs(np.log1p(integers/multiplier)-displayed))>=1e-8
                or np.any(integers<1) or integers.sum()!=totals[row]):
            raise ValueError("Round-trip or UMI total mismatch")
        packed=int(ids[row].split("_",1)[1])
        x,y=packed>>32,packed&0xffffffff
        expected=(x,y) if offset is None else (y,offset-x)
        if not np.array_equal(view[row],expected):
            raise ValueError("Original and displayed coordinates disagree")
        parent="AdrenoMesen" if fine[row] in CORTEX else fine[row]
        labels.append([ids[row],x,y,int(totals[row]),fine[row],parent])
        i_blocks.append(columns);x_blocks.append(integers.astype(np.int32));pointers.append(pointers[-1]+len(columns))
    matrix=sparse.csc_matrix((np.concatenate(x_blocks),np.concatenate(i_blocks),pointers),shape=(counts.attrs["shape"][1],len(rows)))
    io.mmwrite(str(out/"counts.mtx"),matrix,field="integer")
    with (out/"spots.tsv").open("w",newline="") as f_out:
        w=csv.writer(f_out,delimiter="\t",lineterminator="\n")
        w.writerow(["spot_id","x","y","umi","published_fine","published_parent"]);w.writerows(labels)
    return dict(cells=len(rows),at_least_300_umi=sum(int(r[3]>=300) for r in labels),nonzero=int(matrix.nnz),
                total_umi=int(matrix.sum()),max_integer_residual=residual,spatial_sample_prefixes=sorted({r[0].split("_")[0] for r in labels}),
                selected_ids_sha256=hashlib.sha256(("\n".join(r[0] for r in labels)+"\n").encode()).hexdigest())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("atlas",type=Path);p.add_argument("out",type=Path);args=p.parse_args()
    os.umask(0o077)
    if sha(args.atlas)!=ATLAS_SHA: raise ValueError("Unexpected public atlas bytes")
    args.out.mkdir()
    with h5py.File(args.atlas) as f:
        ids=string_values(f["obs/_index"]); genes=string_values(f["var/_index"])
        samples=categoricals(f["obs"],"Samples"); umi=f["obs/nCount_RNA"][:]
        if len(ids)!=len(set(ids)) or len(genes)!=len(set(genes)) or set(samples)!=set(x[0] for x in DONORS.values()):
            raise ValueError("Spatial axes or donor names differ")
        (args.out/"genes.txt").write_text("\n".join(genes)+"\n")
        summaries={}
        for key,(donor,offset) in DONORS.items():
            group=np.flatnonzero(samples==donor)
            eligible=[int(i) for i in group if umi[i]>100]
            rank=lambda i:(hashlib.sha256((SALT+"\0"+donor+"\0"+ids[i]).encode()).digest(),ids[i])
            rows=sorted(sorted(eligible,key=rank)[:250])
            if len(rows)!=250: raise ValueError("Insufficient comparable donor cells")
            dest=args.out/key;dest.mkdir()
            item=recover(f,rows,ids,dest,offset,donor);item.update(donor=donor,published_atlas_cells=len(group),eligible_cells=len(eligible))
            summaries[key]=item
    report=dict(sha256=ATLAS_SHA,selection="First 250 by SHA-256 of UTF-8 salt, NUL, donor, NUL, published cell ID among >100 UMI; fit in original atlas order without using labels.",salt=SALT,donors=summaries,
                coordinate_input="Original x and y decoded from the packed cell identifier. Female 20 display is (x,y), male 13 is (y,20000-x), and male 40 is (y,25000-x).")
    (args.out/"cohort-summary.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
