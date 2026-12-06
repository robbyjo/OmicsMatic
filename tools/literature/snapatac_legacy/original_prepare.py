"""Prepare authentic multiome and 5 kb cortex inputs from whole, pinned 10x releases."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import re
import shutil
import sys
import tempfile

import h5py
import numpy as np
from scipy import io, sparse


def write_tsv(path, header, rows):
    with path.open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def paired(source, out):
    genes = ("ACTB", "GAPDH")
    with h5py.File(source) as h5:
        g = h5["matrix"]
        f = g["features"]
        cells = g["barcodes"].asstr()[:].tolist()
        names = f["name"].asstr()[:].tolist()
        intervals = f["interval"].asstr()[:]
        types = f["feature_type"].asstr()[:]
        m = sparse.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=g["shape"][:])
    windows = []
    for gene in genes:
        i, = [i for i,x in enumerate(names) if x == gene and types[i] == "Gene Expression"]
        chrom, start, end = re.fullmatch(r"([^:]+):(\d+)-(\d+)", intervals[i]).groups()
        center = (int(start) + 1 + int(end)) // 2
        windows.append((gene,chrom,center - 250000,center + 250000,"*"))
    idx, features = [], []
    for i in np.flatnonzero(types == "Peaks"):
        chrom, start, end = re.fullmatch(r"([^:]+):(\d+)-(\d+)", names[i]).groups()
        start, end = int(start) + 1, int(end)
        if any(chrom == c and end >= a and start <= b for _,c,a,b,_ in windows):
            idx.append(i)
            features.append((names[i], chrom, start, end, "*"))
    peaks = m[idx,:].copy()
    if np.any(peaks.data < 1) or len(set(names[i] for i in idx)) != len(idx):
        raise ValueError("Unexpected peak values or duplicate feature IDs")
    peaks.data[:] = 1
    out.mkdir(parents=True,exist_ok=True)
    io.mmwrite(out/"matrix.mtx", peaks,field="integer",symmetry="general")
    write_tsv(out/"features.tsv",["feature","chromosome","start","end","strand"],features)
    write_tsv(out/"cells.tsv",["cell"],[(v,) for v in cells])
    write_tsv(out/"windows.tsv",["gene","chromosome","start","end","strand"],windows)
    expression = m[[names.index(gene) for gene in genes],:].toarray().T
    write_tsv(out/"expression.tsv",["cell",*genes],((c,*v) for c,v in zip(cells,expression)))
    return dict(cells=len(cells), all_features=len(names), all_peaks=int(sum(types=="Peaks")),
                all_genes=int(sum(types=="Gene Expression")), tested_peaks=len(idx),
                nonzero_accessibility=int(peaks.nnz), expression_nonzero=dict(zip(genes,[int(x) for x in (expression>0).sum(axis=0)])),
                release="Cell Ranger ARC 2.0.0", gene_windows="500001 bases centered on the midpoint of each released gene interval, 1-based closed after conversion")


def cortex(refs, out, snaptools, n=256):
    sys.path.insert(0,str(snaptools.resolve()))
    from snaptools.snap_pre import snap_pre
    from snaptools.add_bmat import snap_bmat
    with (refs/"mouse-5k-singlecell.csv").open() as f:
        selected = []
        for row in csv.DictReader(f):
            coverage = int(row["passed_filters"]) + 1
            promoter_fraction = (int(row["promoter_region_fragments"]) + 1) / coverage
            if 3 <= math.log10(coverage) <= 5 and 0.15 <= promoter_fraction <= 0.6:
                selected.append(row["barcode"])
    if len(selected) != 4100 or not 0 < n <= len(selected):
        raise ValueError("Unexpected full tutorial QC cohort or invalid subset size")
    out.mkdir(parents=True,exist_ok=True)
    cohort = sorted(selected[:n])
    barcodes = out/"barcodes.txt"
    barcodes.write_text("".join(c+"\n" for c in cohort))
    suffix = out/"sorted.bed"
    counts = dict.fromkeys(cohort,0)
    if not suffix.exists():
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            handles = {c: (Path(tmp)/c).open("wb") for c in cohort}
            fast = {c.encode():stream for c,stream in handles.items()}
            try:
                with gzip.open(refs/"mouse-5k-fragments.tsv.gz","rb") as data:
                    for line in data:
                        if line.startswith(b"#"):
                            continue
                        chrom, start, end, barcode, _ = line.rstrip().split(b"\t")
                        stream = fast.get(barcode)
                        if stream is not None:
                            stream.write(b"\t".join([chrom,start,end,barcode])+b"\n")
            finally:
                for stream in handles.values():
                    stream.close()
            with suffix.open("xb") as dest:
                for barcode in cohort:
                    file = Path(tmp)/barcode
                    with file.open("rb") as stream:
                        shutil.copyfileobj(stream,dest)
    with suffix.open("rb") as f:
        for line in f:
            counts[line.rstrip().rsplit(b"\t",1)[1].decode()] += 1
    if min(counts.values()) == 0:
        raise ValueError("Missing selected barcode in the complete fragment input")
    snap = out/"cortex-5kb.snap"
    snap_pre(str(suffix),str(snap),"mm10",str(refs/"mm10.chrom.sizes"),
             0,0,1000,0,10000000,str(barcodes),True,True,False,False,str(out),False,False,True)
    snap_bmat(str(snap),[5000],str(out),True)
    with h5py.File(snap) as obj:
        mat = obj["AM/5000"]
        return dict(cells_QC_pass=len(selected), cells_tested=len(cohort), fragment_rows=sum(counts.values()),
                    fragments_after_snap_pre=len(obj["FM/fragStart"]), bins=len(mat["binStart"]), stored_bmat=len(mat["count"]),
                    release="Cell Ranger ATAC 1.1.0", selection="First QC-passing source rows; all autosomal and nonautosomal fragments for each included barcode",
                    snap_pre_max_fragment_length=1000, bin_size=5000)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["paired","cortex"])
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--snaptools",type=Path)
    p.add_argument("--cells",type=int,default=256)
    a = p.parse_args()
    result = paired(a.refs/"pbmc-3k-filtered.h5",a.out) if a.mode=="paired" else cortex(a.refs,a.out,a.snaptools,a.cells)
    (a.out/"preparation.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
