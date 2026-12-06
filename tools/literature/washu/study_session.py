"""Restore the P046 saved viewport and compare all four deposited PLAC-seq contact tracks."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess

import pysam


def run(refs,out,jar):
    out.mkdir(exist_ok=False,parents=True)
    session=json.loads((refs/"P046-session.json").read_text())
    hg=dict(row.split() for row in (refs/"hg38.chrom.sizes").read_text().splitlines())
    vp=session["viewInterval"]
    offset=0
    for chrom in [f"chr{x}" for x in range(1,23)]+["chrX","chrY","chrM"]:
        if offset<=vp["start"]<vp["end"]<=offset+int(hg[chrom]):
            break
        offset+=int(hg[chrom])
    lo,hi=vp["start"]-offset,vp["end"]-offset
    fields=["chrom1","start1","end1","chrom2","start2","end2"]
    rows=[]
    for i,track in enumerate(session["tracks"],1):
        if track["type"]!="longrange": continue
        key=track["name"]
        src=refs/track["url"].rsplit("/",1)[-1]
        dest=out/key
        subprocess.run(["java","-Xmx2g","-jar",str(jar),"washu","longrange","--genome","hg38","--bed",str(src),
                        "--region",f"{chrom}:{lo+1}-{hi}","--out",str(dest)],check=True)
        precise=Counter()
        with pysam.TabixFile(str(src)) as index:
            for line in index.fetch(chrom,lo,hi):
                a,b,c,mate,*_=line.rstrip().split("\t")
                contig,x,y,score=re.fullmatch(r"([^:]+):(\d+)-(\d+),(.+)",mate).groups()
                precise[(a,b,c,contig,x,y,float(score))]+=1
        native=Counter()
        with next(dest.rglob("contacts.tsv")).open() as handle:
            for row in csv.DictReader(handle,delimiter="\t"):
                native[(*[row[k] for k in fields],float(row["score"]))]+=1
        exact=Counter({k:v for k,v in native.items() if int(k[1])<hi and int(k[2])>lo})
        assert exact==precise
        rows.append(dict(original_track_index=i,track=key,all_visible_first_anchor_rows_scores_exact=True,
                         precise_visible_rows=precise.total(),native_index_candidate_rows=native.total(),
                         native_candidate_first_anchors_outside_view=native.total()-precise.total()))
    assert len(rows)==4
    with jar.open("rb") as source: digest=hashlib.file_digest(source,"sha256").hexdigest()
    (out/"aggregate.json").write_text(json.dumps(dict(status="PASS",jar_sha256=digest,assembly=session["genomeName"],
        global_view_interval=vp,chromosome_view_bed=[chrom,lo,hi],deposited_tracks=len(session["tracks"]),
        longrange=rows,scope="The original data-availability session shares the authors' deposited tracks. The browser fetches a wider interval than the exact visible first-anchor region."),indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ["refs","out","jar"]: parser.add_argument(k,type=Path)
    a=parser.parse_args()
    run(a.refs.resolve(),a.out.resolve(),a.jar.resolve())
