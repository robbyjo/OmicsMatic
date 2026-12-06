"""Compare all 127 public Roadmap tracks with tabix by complete interval, state and colour."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

import pysam
from study_materials import roadmap

POS=128323039
WINDOWS=[("rs147287548",POS-1,POS),("regional_inset_control",POS-601,POS+599),
         ("full_locus_control",POS-22001,POS+21999)]
HIGHLIGHT=["E026","E049","E025","E023"]


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def run(refs,out,jar):
    out.mkdir(parents=True,exist_ok=False)
    html=(refs/"roadmap.html").read_text()
    colors={k:dict(name=n,color="#%02x%02x%02x"%tuple(map(int,rgb.split(",")))) for k,n,rgb in
            re.findall(r"<tr><td>(\d+)</td><td>[^<]+</td><td>([^<]+)</td><td>[^<]+</td><td>([\d,]+)</td></tr>",html)}
    assert len(colors)==25
    entries=roadmap((refs/"data.js").read_text())
    hub=[dict(type="categorical",name=eid,url=url.split("/")[-1],options=dict(category=colors)) for eid,url in entries]
    (out/"hub.json").write_text(json.dumps(hub))
    (out/"highlight.json").write_text(json.dumps([next(t for t in hub if t["name"]==eid) for eid in HIGHLIGHT]))
    loci=out/"loci.bed"
    loci.write_text("".join(f"chr7\t{lo}\t{hi}\t{label}\n" for label,lo,hi in WINDOWS))
    subprocess.run(["java","-jar",str(jar),"washu","states","--genome","hg38","--loci",str(loci),
                    "--tracks",str(out/"hub.json"),"--track-root",str(refs),"--out",str(out/"native")], check=True)
    table=next((out/"native").rglob("states.tsv"))
    coverage=next((out/"native").rglob("coverage.tsv"))
    observed=Counter()
    with table.open() as handle:
        for row in csv.DictReader(handle,delimiter="\t"):
            observed[tuple(row[k] for k in ("query_id","track","chrom","query_start","query_end","feature_start",
                        "feature_end","overlap_start","overlap_end","state","state_name","color"))]+=1
    expected=Counter()
    counts={name:Counter() for name,_,_ in WINDOWS}
    per_eid={eid:[] for eid in HIGHLIGHT}
    expected_coverage={}
    for eid,url in entries:
        with pysam.TabixFile(str(refs/url.split("/")[-1])) as track:
            for label,lo,hi in WINDOWS:
                intervals=[]
                for row in track.fetch("chr7",lo,hi):
                    chrom,start,end,state=row.split("\t")[:4]
                    left,right=max(lo,int(start)),min(hi,int(end))
                    intervals.append((left,right))
                    expected[tuple(map(str,(label,eid,chrom,lo,hi,start,end,left,right,state,colors[state]["name"],colors[state]["color"])))]+=1
                    counts[label][state]+=1
                    if eid in HIGHLIGHT and label=="rs147287548":
                        per_eid[eid].append(int(state))
                bases=set()
                for x,y in intervals:
                    bases.update(range(x,y))
                expected_coverage[(label,eid)]=(len(intervals),len(bases),hi-lo-len(bases),sum(y-x for x,y in intervals))
    with coverage.open() as handle:
        native_coverage={(r["query_id"],r["track"]):tuple(int(r[k]) for k in ("feature_rows","covered_bp","uncovered_bp","summed_overlap_bp"))
                         for r in csv.DictReader(handle,delimiter="\t")}
    assert expected==observed and native_coverage==expected_coverage
    result=dict(status="PASS",jar_sha256=sha(jar),tracks=len(entries),independent_comparator="pysam.TabixFile and independent interval clipping/union",
                full_interval_state_palette_match=True,all_coverage_records_equal=True,comparison_rows=observed.total(),
                query_track_coverage_rows=len(expected_coverage),state_counts={k:dict(v) for k,v in counts.items()},
                highlighted_snp_states=per_eid,browser_version_reported=None,
                regions=[dict(label=n,chrom="chr7",start=x,end=y) for n,x,y in WINDOWS],
                region_basis="Reported GRCh38 SNP and independently centered 1,200 bp and 44,000 bp windows based on the published region scale.")
    (out/"aggregate.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("refs","out","jar"):
        ap.add_argument(key,type=Path)
    args=ap.parse_args()
    run(args.refs.resolve(),args.out.resolve(),args.jar.resolve())
