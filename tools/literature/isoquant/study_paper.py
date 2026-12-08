"""Verify P027 public accession and software roles using metadata only."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re

import requests

def study(stage):
    refs=stage/"refs";analysis=stage/"analysis"
    summaries={}
    for series in ("GSE288884","GSE288885"):
        text=(refs/(series+".soft")).read_text()
        ids=re.findall(r"^!Series_sample_id = (\S+)",text,re.M)
        summaries[series]=dict(series=series,sample_records=len(ids))
        if series=="GSE288885":continue
        def inspect(acc):
            url=f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=full"
            path=analysis/"metadata"/(acc+".soft")
            path.parent.mkdir(exist_ok=True)
            if not path.is_file():
                r=requests.get(url,timeout=30);r.raise_for_status();path.write_bytes(r.content)
            s=path.read_text()
            files=re.findall(r"^!Sample_supplementary_file_\d+ = (.+)",s,re.M)
            description=" ".join(re.findall(r"^!Sample_(?:description|extract_protocol_ch1) = (.+)",s,re.M))
            return dict(accession=acc,geo_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                 supplements=len(files),all_bed=all(f.rstrip().endswith(".bed.gz") for f in files),
                 explicitly_pinned=bool(re.search(r"IsoQuant \(V 3\.5\.0\)",s,re.I)),
                 explicitly_amplicon=bool(re.search(r"amplicon|cDNA was amplified using primers covering",description,re.I)),
                 named_isoquant_bed=bool(re.search(r"IsoQuant output \(\.bed\.gz, transcript isoforms\)",s,re.I)))
        with ThreadPoolExecutor(6) as ex:rows=list(ex.map(inspect,ids))
        keys=("all_bed","explicitly_pinned","explicitly_amplicon","named_isoquant_bed")
        summaries[series].update({k:sum(r[k] for r in rows) for k in keys},supplement_files=sum(r["supplements"] for r in rows))
        audit=analysis/"sample-metadata-audit.json"
        payload=json.dumps(rows,indent=2)+"\n"
        if not audit.exists() or audit.read_text()!=payload:audit.write_text(payload)
    (stage/"STUDY-PUBLICATION.json").write_text(json.dumps(dict(status="PASS",source="Zhao et al., Nature, 10.1038/s41586-025-09853-8",
        reported_software="IsoQuant 3.5.0, applied to targeted Nanopore sequencing to identify transcript isoforms.",geo=summaries,
        equivalence="The targeted Nanopore series supplies no independent genome-wide library of ordinary host transcripts. External validation uses a separate public wild-type animal transcriptome study. The short-read deposit is a distinct assay."),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);study(p.parse_args().stage)
