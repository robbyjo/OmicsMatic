"""Check the released mouse ATAC atlases against the authors' sample and count annotations."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

import h5py
import numpy as np
import pandas as pd

SAMPLE = "CEMBA200305_9L"


def text_ids(data):
    return data.asstr()[:].tolist()


def choose_barcodes(ids, count=1024):
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicate barcodes in the released tissue sample")
    rank = sorted(range(len(ids)), key=lambda i: (hashlib.sha256(ids[i].encode()).digest(), ids[i]))
    return sorted(rank[:count])


def p043(h5ad, supplement, dest):
    with h5py.File(h5ad) as source:
        obs = source["obs"]
        ids = text_ids(obs["index"])
        ix = choose_barcodes(ids)
        (dest / "P043-barcodes.tsv").write_text("barcode\n" + "".join(ids[i] + "\n" for i in ix))
        lookup = {name: i for i, name in enumerate(ids)}
        nfrag, tsse = obs["n_fragment"][:], obs["tsse"][:]
        scores, probs = obs["doublet_score"][:], obs["doublet_probability"][:]
        nrows, ncols = map(int, source["X"].attrs["shape"])
        fields = {k: v for k, v in {
            "retained_nuclei": nrows, "published_500_bp_tiles": ncols,
            "nonzero_tile_entries": int(source["X/data"].size),
            "published_selected_tiles": int(source["var/selected"][:].sum()),
            "published_simulated_doublet_scores": int(source["uns/scrublet_sim_doublet_score"].size),
            "retained_pass_fragment_and_tsse_thresholds": int(((nfrag >= 1000) & (tsse >= 10)).sum()),
            "retained_pass_probability_cutoff": int((probs <= .5).sum()),
            "retained_pass_score_cutoff": int((scores <= .5).sum()),
            "available_obsm": list(source["obsm"]), "available_obs": list(obs)
        }.items()}
    seen, all_labels = set(), {}
    frag_error, tsse_error, atlas_rows, selected_rows = 0, 0., 0, 0
    with ZipFile(supplement) as archive:
        filename, = [s for s in archive.namelist() if "/SI Table 2 Metadata" in s]
        with archive.open(filename) as data:
            for row in csv.DictReader(io.TextIOWrapper(data), delimiter="\t"):
                atlas_rows += 1
                if row["Sample"] != SAMPLE:
                    continue
                selected_rows += 1
                barcode = row["Barcode"]
                i = lookup.get(barcode)
                if i is None:
                    continue
                if barcode in seen:
                    raise ValueError("Duplicate retained sample/barcode in atlas")
                seen.add(barcode)
                frag_error = max(frag_error, abs(int(row["# of Fragments"]) - int(nfrag[i])))
                tsse_error = max(tsse_error, abs(float(row["TSSe"]) - float(tsse[i])))
                all_labels[barcode] = [row[k] for k in ("L1", "L2", "L3", "L4", "Subclass")]
    with (dest / "P043-atlas-labels.tsv").open("w") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["barcode", "L1", "L2", "L3", "L4", "Subclass"])
        for k in ids:
            if k in all_labels:
                writer.writerow([k] + all_labels[k])
    fields.update(atlas_rows=atlas_rows, atlas_sample_rows=selected_rows, common_barcodes=len(seen),
                  atlas_only=selected_rows-len(seen), deposited_sample_only=nrows-len(seen),
                  max_common_fragment_count_difference=frag_error,
                  max_common_tsse_difference=tsse_error, cluster_subset_size=len(ix))
    return fields


def p099(originals):
    prefix = "GSM6538357_ATAC_"
    with gzip.open(originals / (prefix+"cell_annotation.csv.gz"), "rt") as f:
        ann = pd.read_csv(f)
    with gzip.open(originals / (prefix+"peak_annotation.csv.gz"), "rt") as f:
        peaks = pd.read_csv(f)
    if not ann["sample"].is_unique or not peaks["peak"].is_unique:
        raise ValueError("Unexpected repeated cell or peak identifier")
    with gzip.open(originals / (prefix+"peak_count.txt.gz"), "rb") as f:
        if f.readline().strip() != b"%%MatrixMarket matrix coordinate integer general":
            raise ValueError("Unexpected peak count Matrix Market type")
        sizes = list(map(int, f.readline().split()))
        n_peaks, n_cells, expected_nnz = sizes
        if (n_peaks,n_cells) != (len(peaks),len(ann)):
            raise ValueError("Count and annotation dimensions differ")
        sums = np.zeros(n_cells, dtype=np.int64)
        events = np.zeros(n_cells, dtype=np.int64)
        rows_seen = 0
        for chunk in pd.read_csv(f, sep=" ", header=None, dtype=np.int32, chunksize=2_000_000):
            row,col,val = chunk.to_numpy().T
            if row.min()<1 or row.max()>n_peaks or col.min()<1 or col.max()>n_cells or val.min()<=0:
                raise ValueError("Invalid deposited count coordinate")
            idx = col-1
            sums += np.bincount(idx, weights=val, minlength=n_cells).astype(np.int64)
            events += np.bincount(idx, minlength=n_cells)
            rows_seen += len(row)
        if rows_seen != expected_nnz:
            raise ValueError("Count file ended before the stated number of entries")
    readcounts = ann["reads_in_peaks"].to_numpy(dtype=np.int64)
    return {"peak_count_rows":n_peaks,"annotated_nuclei":n_cells,"coordinate_entries":rows_seen,
            "condition_labels":int(ann["Conditions"].nunique()),"main_cluster_labels":int(ann["Main_cluster_name"].nunique()),
            "nuclei_with_peak_entries":int((events>0).sum()),
            "nuclei_with_sum_equal_to_published_reads_in_peaks":int((sums==readcounts).sum()),
            "nuclei_with_entry_count_equal_to_published_reads_in_peaks":int((events==readcounts).sum()),
            "maximum_count_sum_difference":int(np.abs(sums-readcounts).max()),
            "cell_annotation_fields":list(ann.columns),
            "scope":"The released HTSeq peak matrix and final annotation describe retained nuclei. They do not supply paired fragments, per-cell TSSe, or removed barcodes."}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("study",choices=["P043","P099"])
    p.add_argument("originals",type=Path)
    p.add_argument("prepared",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    if a.study=="P043":
        r=p043(a.prepared/"P043.h5ad",a.originals/"41586_2023_6824_MOESM3_ESM.zip",a.prepared)
    else:
        r=p099(a.originals)
    a.output.write_text(json.dumps(r,indent=2)+"\n")
