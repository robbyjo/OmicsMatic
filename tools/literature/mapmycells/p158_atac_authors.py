#!/usr/bin/env python3
"""Compare historical subclass annotations to reconstructed control profiles without using intervention-specific data."""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import re

import anndata
import h5py
import numpy as np

from original_run import sha

GEO_SHA = "4c3843e974f8003dd21d0f18068ddde7433ac87b2e00939889f16631d87c58a4"
MATRIX_SHA = "d0476bc3a4d357bae5658e8dfa92bee8b1edc2a57cc9086e661bcbedbf96ee72"


def compare(a):
    if a.out.exists() or sha(a.metadata) != GEO_SHA or sha(a.peaks) != MATRIX_SHA:
        raise ValueError("Check the two original GEO input identities and use a new output receipt.")
    metadata = {}
    with gzip.open(a.metadata, "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["orig.ident"] != "nt":
                continue
            barcode = row["barcode"]
            if not re.fullmatch(r"[ACGT]{16}", barcode) or barcode in metadata:
                raise ValueError("Invalid or duplicate published control barcode.")
            metadata[barcode] = dict(name=row["subclass_name"], probability=float(row["subclass_bootstrapping_probability"]),
                                     total=int(row["nCount_RNA"]), features=int(row["nFeature_RNA"]))
    with h5py.File(a.peaks, "r") as f:
        peak_ids = [x.decode() for x in f["matrix/barcodes"][:]]
    query = anndata.read_h5ad(a.query)
    ids = list(query.obs_names)
    alternate = anndata.read_h5ad(a.alternate_query)
    if (list(alternate.obs_names) != ids or alternate.shape != query.shape or
            (query.X != alternate.X).nnz != 0):
        raise ValueError("Actual Signac symbol and Ensembl reconstructions differ in barcodes or raw gene counts.")
    if ids != peak_ids or any(not re.fullmatch(r"[ACGT]{16}-1", s) for s in ids):
        raise ValueError("An H5AD barcode differs from the original filtered peak matrix convention.")
    bare = [s[:-2] for s in ids]
    if len(set(bare)) != len(ids) or set(metadata) - set(bare):
        raise ValueError("The control barcode suffix transformation is not unique and complete.")
    direct = json.loads(a.original.read_bytes())
    key = next(k for k,v in direct["taxonomy_tree"]["hierarchy_mapper"].items() if v=="subclass")
    name = direct["taxonomy_tree"]["name_mapper"][key]
    original = {x["cell_id"]:x[key] for x in direct["results"]}
    native = {}
    with a.native.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["level"] != key:
                continue
            if row["cell_id"] in native:
                raise ValueError("Duplicate native subclass.")
            native[row["cell_id"]] = (row["name"], float(row["bootstrapping_probability"]))
    if set(original)!=set(ids) or set(native)!=set(ids) or len(direct["results"])!=len(ids):
        raise ValueError("Incomplete or duplicate reconstructed subclass universe.")
    cells = {old:i for i,old in enumerate(bare)}
    matched = set(metadata)
    refcounts = Counter()
    equal_class = 0
    equal_prob = 0
    both = 0
    abs_diffs = []
    totals = np.asarray(query.X.sum(axis=1)).ravel()
    nz = np.asarray((query.X != 0).sum(axis=1)).ravel()
    def qc_field(source_values, obs_values):
        delta=np.asarray(obs_values, dtype=np.int64)-np.asarray(source_values,dtype=np.int64)
        return {"cells":len(delta), "exact_matches":int((delta==0).sum()),
                "median_reconstructed_minus_deposited":float(np.median(delta)),
                "minimum_difference":int(delta.min()),"maximum_difference":int(delta.max())}
    historical_total=[]; historical_features=[]
    computed_total=[]; computed_features=[]
    for barcode in sorted(matched):
        h=metadata[barcode]; index=cells[barcode]; cell=ids[index]; src=original[cell]
        n=name[src["assignment"]]["name"]; prob=src["bootstrapping_probability"]
        if (n,prob) != native[cell]:
            raise ValueError("Native and original reference software subclass or probability differs.")
        refcounts[h["name"]]+=1
        same_name=n==h["name"]; same_p=prob==h["probability"]
        equal_class+=int(same_name); equal_prob+=int(same_p); both+=int(same_name and same_p)
        abs_diffs.append(abs(prob-h["probability"]))
        historical_total.append(h["total"]);historical_features.append(h["features"])
        computed_total.append(totals[index]);computed_features.append(nz[index])
    if len(ids)!=4647 or len(metadata)!=4217 or len(refcounts)!=12:
        raise ValueError("The frozen public releases differ from their documented scopes.")
    report={"status":"PASS","accession":"GSM9045358","source_metadata_sha256":GEO_SHA,"filtered_matrix_sha256":MATRIX_SHA,
            "query_sha256":sha(a.query), "alternate_query_sha256":sha(a.alternate_query),
            "all_raw_matrix_entries_equal_between_symbol_and_ensembl_runs":True,"native_assignment_table_sha256":sha(a.native),
            "cellranger_filtered_barcodes":len(ids),"deposited_control_barcodes":len(matched),
            "one_to_one_matched_barcodes":len(matched),"deposited_control_unmatched":0,
            "released_filtered_without_author_metadata":len(ids)-len(matched),
            "join":"Exact 16-base barcode; all original filtered HDF5 and query barcodes have one reversible -1 suffix.",
            "archived_subclass_names":len(refcounts),"deposited_subclass_probability_values":sorted({v["probability"] for v in metadata.values()}),
            "matched_subclass_name":equal_class,"matched_subclass_probability":equal_prob,"matched_both":both,
            "subclass_name_agreement_fraction":equal_class/len(matched),
            "mean_absolute_probability_difference":float(np.mean(abs_diffs)),
            "maximum_absolute_probability_difference":float(max(abs_diffs)),
            "same_reconstructed_subclass_and_probability_on_both_software_routes":True,
            "qc_raw_activity_total_vs_nCount_RNA":qc_field(historical_total,computed_total),
            "qc_nonzero_activity_features_vs_nFeature_RNA":qc_field(historical_features,computed_features),
            "scope":"Historical label and confidence concordance on the complete deposited control subset. Released metadata contain summary QC measures, not the historical gene-level matrix. Differences are preserved."}
    a.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("metadata","peaks","query","original","native","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--alternate-query", type=Path, required=True)
    compare(p.parse_args())
