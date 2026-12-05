"""Compare original, packaged and native real-fragment QC and the independently published mouse sample."""
import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd


def read(path):
    data=pd.read_csv(path,sep="\t",dtype={"barcode":str,"keep":str},float_precision="round_trip")
    if data["barcode"].duplicated().any():
        raise ValueError("Barcode table contains duplicate IDs")
    data["keep"]=data["keep"].str.lower().map({"true":True,"false":False})
    if data["keep"].isna().any():
        raise ValueError("Invalid QC decision")
    return data.set_index("barcode").sort_index()


def compare_values(left,right):
    d={}
    for name in ("n_fragment","tsse","frac_dup","frac_mito"):
        x=left[name].to_numpy(dtype=float)
        y=right[name].to_numpy(dtype=float)
        f=np.isfinite(x)&np.isfinite(y)
        diff=np.abs(x[f]-y[f])
        d[name]={"compared":len(x),"nonfinite_mismatches":int(np.sum(np.isnan(x)!=np.isnan(y))+np.sum(np.isposinf(x)!=np.isposinf(y))+np.sum(np.isneginf(x)!=np.isneginf(y))),
                 "exact_agreements_including_matching_nan":int(np.sum((x==y)|(np.isnan(x)&np.isnan(y)))),
                 "max_finite_absolute_difference":float(np.max(diff,initial=0))}
    return d


def analyze(root,jar):
    r=root/"raw"
    with h5py.File(root/"prepared/P043.h5ad") as f:
        grp=f["obs"]
        published=pd.DataFrame({col:grp[col][:] for col in ("n_fragment","tsse","frac_dup","frac_mito")},index=grp[grp.attrs["_index"]].asstr()[:])
    selection=published.loc[[hashlib.sha256(v.encode()).digest()[0]==0 for v in published.index]]
    source_counts=read(r/"direct-original-axis/qc.tsv")
    runs={}
    for name in ("v24-m16","v24-m25","legacy-m16"):
        direct=read(r/("direct-"+name)/"qc.tsv")
        result={"tested_barcodes":len(direct),"passing_original_qc":int(direct["keep"].sum())}
        for engine in ["qc","qc-native"]:
            target=r/(engine+"-"+name)/"results"
            data=read(target/"qc.tsv")
            if not direct.index.equals(data.index):
                raise ValueError("Packaged and original barcode axes differ")
            by_field=compare_values(direct,data)
            decisions=int((direct["keep"]!=data["keep"]).sum())
            status=json.loads((target/"run.json").read_text())["status"]
            result[engine]={"metrics":by_field,"keep_disagreements":decisions,"run_status":status,
                "all_metric_fields_exact":all(x["exact_agreements_including_matching_nan"]==len(direct) for x in by_field.values())}
        if name.startswith("v24"):
            common=selection.index.intersection(direct.index)
            a,b=selection.loc[common],direct.loc[common]
            f=np.isfinite(a["tsse"])&np.isfinite(b["tsse"])
            result["against_released_postfilter_library"]={"published_sample_hash_selected":len(selection),
                "matched_barcodes":len(common),"matched_that_pass_reanalysis":int(b["keep"].sum()),
                "additional_passing_barcodes_absent_from_published_survivors":int(direct.loc[~direct.index.isin(common),"keep"].sum()),
                "metrics":compare_values(a,b),
                "median_absolute_fragment_difference":float(np.median(np.abs(a["n_fragment"]-b["n_fragment"]))),
                "median_absolute_tsse_difference":float(np.median(np.abs(a.loc[f,"tsse"]-b.loc[f,"tsse"]))),
                "tsse_pearson":float(np.corrcoef(a.loc[f,"tsse"],b.loc[f,"tsse"])[0,1])}
        if name=="v24-m25":
            if not direct.index.equals(source_counts.index):
                raise ValueError("Original 21- and 22-contig input produced different cell axes")
            result["original_21_vs_22_contig_metrics"]=compare_values(source_counts,direct)
            result["original_21_vs_22_contig_qc_decision_differences"]=int(np.sum(direct["keep"]!=source_counts["keep"]))
        runs[name]=result
    with h5py.File(r/"doublets-direct/doublets.h5ad") as d,h5py.File(r/"doublets-packaged/results/doublets.h5ad") as packaged:
        labels=d["obs"][d["obs"].attrs["_index"]].asstr()[:]
        if not np.array_equal(labels,packaged["obs"][packaged["obs"].attrs["_index"]].asstr()[:]):
            raise ValueError("Raw doublet barcode axes differ")
        scores={}
        for key in ("obs/doublet_score","obs/doublet_probability","uns/scrublet_sim_doublet_score"):
            a,b=d[key][:],packaged[key][:]
            if not (np.isfinite(a).all() and np.isfinite(b).all()):
                raise ValueError("Incomplete raw doublet result")
            scores[key.split("/")[-1]]={"compared":len(a),"exact_matches":int((a==b).sum()),
                                         "maximum_absolute_difference":float(np.abs(a-b).max())}
        calls=d["obs/doublet_probability"][:]>0.5
        published_members=np.isin(labels,selection.index)
        raw_doublets={"cells":len(labels),"comparisons":scores,"direct_calls":int(calls.sum()),
                      "packaged_calls":int((packaged["obs/doublet_probability"][:]>0.5).sum()),
                      "call_disagreements":int((calls!=(packaged["obs/doublet_probability"][:]>0.5)).sum()),
                      "singlets_matching_published_survivors":int(np.sum((~calls)&published_members)),
                      "additional_singlets_absent_from_published_survivors":int(np.sum((~calls)&(~published_members))),
                      "context":"New small-sample scores on M25 QC survivors. Independent doublet truth was unavailable."}
    with jar.open("rb") as stream:
        h=hashlib.sha256()
        for block in iter(lambda:stream.read(4*2**20),b""):
            h.update(block)
    return {"qualified_jar_sha256":h.hexdigest(),"input":"one 9L hypothalamus mouse library, GSM7876880",
        "sampling":json.loads((r/"selection.json").read_text()),"fragments":json.loads((r/"fragment-check.json").read_text()),"qc":runs,"independent_raw_doublets":raw_doublets,
        "source_comparison_scope":"NEMO demultiplexed paired reads, a public UCSC mm10 BWA index and BWA 0.7.18. Exact laboratory index and historical aligner build were unavailable. The 1.99.99.3 fit uses genuine P043 mouse fragments to exercise the P099 threshold settings independently."}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("root","jar","out"):
        parser.add_argument(arg,type=Path)
    a=parser.parse_args()
    a.out.write_text(json.dumps(analyze(a.root,a.jar),indent=2,allow_nan=False)+"\n")
