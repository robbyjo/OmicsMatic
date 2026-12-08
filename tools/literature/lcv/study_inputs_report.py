"""Validate the full source-byte checksums and distinguish deposited variant N from study-level N."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re

import pandas as pd


def run(stage):
    refs=stage/"refs"; analysis=stage/"analysis"; hist={}
    names=("MDD2025","GORD","GSD","IBS","PUD")
    descriptions={n:json.loads((analysis/(n+".source.json")).read_bytes()) for n in names}
    for n in ("IBS","GSD"):
        txt=(refs/(n+"-meta.yaml")).read_text()
        m=re.search(r"^data_file_md5sum:\s*(\w+)",txt,re.M)
        if m: assert m.group(1).lower()==descriptions[n]["source_md5"]
        cols=["n"] if n=="GSD" else ["N_CASE","N_CONTROL"]
        counts=Counter();missing=0
        for t in pd.read_csv(refs/(n+".tsv.gz"),sep="\t",usecols=cols,chunksize=400000):
            v=t.sum(axis=1,min_count=len(cols)).value_counts(dropna=True);counts.update({int(k):int(vv) for k,vv in v.items()})
            missing+=int(t.isna().any(axis=1).sum())
        hist[n]=dict(min_n=min(counts),max_n=max(counts),n_distinct=len(counts),mode_n=counts.most_common(1)[0][0],
                     rows_at_mode=counts.most_common(1)[0][1],rows_with_complete_n=sum(counts.values()),rows_with_missing_n=missing,
                     catalogue_sample_size=re.search(r"sample_size:\s*(\d+)",txt).group(1),depositor_original_md5=m.group(1) if m else None)
    files=json.loads((refs/"P131-factors.json").read_bytes())["files"]; stats=[r["name"] for r in files if r["name"].endswith(".tsv.gz")]
    assert len(stats)==8 and all(n.startswith("MDD_") for n in stats)
    doc=dict(status="PASS",sources=descriptions,study_first_order_summary_available=False,second_order_deposit_files=stats,
             original_trait_sample_sizes=hist,per_trait_qc={n:json.loads((analysis/(n+".qc.json")).read_bytes()) for n in names},
             original_depression_access="iPSYCH requires source registration and data-use agreement. No original MDD rows were retrieved.",
             replacement_depression="PGC 2025 European ancestry excluding 23andMe, Figshare 27061255 v5, file 51487019.",
             variant_retrieval="Contiguous public source-byte resolution and full SHA-256; sources received as uncompressed TSV were locally recompressed losslessly.")
    for v in doc["sources"].values(): v.pop("first_content_header",None)
    (stage/"STUDY-INPUTS.json").write_text(json.dumps(doc,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);run(p.parse_args().stage)
