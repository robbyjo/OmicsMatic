"""Recover the six published SynDip EHdn v0.9.0 profiles and the pinned comparison sources."""
import argparse
import base64
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from urllib.parse import quote

import requests

BUCKET="str-truth-set"
API="https://storage.googleapis.com/storage/v1/b/"+BUCKET+"/o"
TRUTH_REV="972275cc5eb30c897806b022c412ea880ec11ce2"
CANON_REV="f9b2e63da86e98b54971e60bf32b68b8bb9c605c"
LEVELS={"40x":"", "30x":"_for_downsampled_30x_bam", "20x":"_for_downsampled_20x_bam",
        "10x":"_for_downsampled_10x_bam","5x":"_for_downsampled_5x_bam","exome":"_for_exome"}


def acquire(root):
    root.mkdir(exist_ok=True)
    objects={"truth.tsv.gz":"hg38/STR_truth_set.v1.variants.tsv.gz","published.tsv.gz":"hg38/combined.results.EHdn.tsv.gz",
             "confidence.bed.gz":"hg38/ref/full.38.bed.gz",
             "reference.bed.gz":"hg38/ref/other/repeat_specs_GRCh38_without_mismatches.sorted.trimmed.at_least_6bp.bed.gz"}
    for name,suffix in LEVELS.items():
        prefix="hg38/tool_results"+suffix+"/expansion_hunter_denovo/"
        res=requests.get(API,params={"prefix":prefix,"fields":"items(name)"},timeout=60);res.raise_for_status()
        for ending in ("locus.tsv","motif.tsv","str_profile.json","EHdn_command.log"):
            obj,=[i["name"] for i in res.json()["items"] if i["name"].endswith(ending)]
            objects[name+"/"+ending]=obj

    def fetch(item):
        local,obj=item;url=API+"/"+quote(obj,safe="");metadata=requests.get(url,timeout=60);metadata.raise_for_status()
        m=metadata.json();f=root/local;f.parent.mkdir(exist_ok=True,parents=True)
        if not f.exists():
            r=requests.get(url,params={"generation":m["generation"],"alt":"media"},timeout=180);r.raise_for_status();f.write_bytes(r.content)
        content=f.read_bytes()
        assert len(content)==int(m["size"]) and base64.b64encode(hashlib.md5(content).digest()).decode()==m["md5Hash"]
        return dict(path=local,uri="gs://"+BUCKET+"/"+obj,generation=m["generation"],bytes=len(content),sha256=hashlib.sha256(content).hexdigest(),md5=m["md5Hash"])
    with ThreadPoolExecutor(max_workers=8) as pool:items=dict(zip(objects,pool.map(fetch,objects.items())))
    files={"intersect.py":("broadinstitute/str-truth-set",TRUTH_REV,"tool_comparison/scripts/intersect_expansion_hunter_denovo_results_with_truth_set.py"),
           "pipeline.py":("broadinstitute/str-truth-set",TRUTH_REV,"tool_comparison/hail_batch_pipelines/expansion_hunter_denovo_pipeline.py"),
           "figure.py":("broadinstitute/str-truth-set",TRUTH_REV,"figures_and_tables/plot_expansion_hunter_denovo_results.py"),
           "str_analysis/utils/canonical_repeat_unit.py":("broadinstitute/str-analysis",CANON_REV,"str_analysis/utils/canonical_repeat_unit.py"),
           "str_analysis/utils/misc_utils.py":("broadinstitute/str-analysis",CANON_REV,"str_analysis/utils/misc_utils.py")}
    codes={}
    for local,(repo,rev,source) in files.items():
        url=f"https://raw.githubusercontent.com/{repo}/{rev}/{source}";r=requests.get(url,timeout=60);r.raise_for_status()
        p=root/local;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(r.content)
        codes[local]=dict(source=url,commit=rev,bytes=len(r.content),sha256=hashlib.sha256(r.content).hexdigest())
    for n in LEVELS:
        assert 'ExpansionHunter Denovo v0.9.0 profile' in (root/n/"EHdn_command.log").read_text()
    report=dict(status="PASS",objects=items,software=codes,biological_genomes=1,technical_profiles=list(LEVELS),
                source_object_count=len(items),source_object_bytes=sum(v["bytes"] for v in items.values()))
    (root/"REVIEW-SOURCES.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("root",type=Path)
    acquire(ap.parse_args().root)
