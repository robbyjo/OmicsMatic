"""Reconcile original paired-end validation counts and source-spot ordering across a complete RPE1 lane."""
import argparse
import hashlib
import json
from pathlib import Path
import re

def digest(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def endpoint(path):
    pat=rb"^@SRR30621812\.(\d+)\s"
    with path.open("rb") as f:
        first=re.search(pat,f.readline())
        f.seek(max(0,path.stat().st_size-2048));last=[re.match(pat,line) for line in f]
    return int(first[1]),int([m[1] for m in last if m][-1])
def check(stage):
    chunks=json.loads((stage/"trim-chunks.json").read_text())
    if len(chunks)!=17:raise ValueError("Incomplete contiguous RPE1 trimming run")
    total=0;removed=0;rows=[]
    for i,ch in enumerate(chunks):
        work=stage/"trim"/f"{i:02d}"; reports=sorted(work.glob("*trimming_report.txt"))
        a,b=[p.read_text() for p in reports];src=(work/"caller.log").read_text()
        counts=[int(re.search(r"Total reads processed:\s*([\d,]+)",s)[1].replace(",","")) for s in (a,b)]
        validated=int(re.search(r"Total number of sequences analysed for the sequence pair length validation: (\d+)",b)[1])
        discarded=int(re.search(r"Number of sequence pairs removed[^\n]+\): (\d+) ",b)[1])
        assert counts==[validated]*2 and validated==ch["expected_input_pairs"]
        bounds=[endpoint(stage/ch[k]) for k in ("read1","read2")]
        assert bounds[0]==bounds[1] and total<bounds[0][0]<=bounds[0][1]<=total+validated
        detected=re.search(r"Using (\S+) adapter for trimming \(count: (\d+)\)",src)
        params=[[line.strip() for line in text.splitlines() if line.startswith(("Trim Galore version:","Cutadapt version:","Adapter sequence:","Quality Phred score cutoff:","Maximum trimming error rate:","Minimum required adapter overlap","Minimum required sequence length"))] for text in (a,b)]
        if len(rows)==0:settings=params
        assert params==settings and detected[1]=="Nextera"
        rows.append(dict(chunk=i,input_pairs=validated,removed_pairs=discarded,retained_pairs=validated-discarded,
                         source_spot_range=[total+1,total+validated],first_and_last_retained_spots=bounds[0],
                         detected_adapter=detected[1],adapter_screen_perfect_matches=int(detected[2]),
                         report_sha256={p.name:digest(p) for p in reports}))
        total+=validated;removed+=discarded
    assert total==167915227
    return dict(status="PASS",accession="SRR30621812",input_pairs=total,retained_pairs=total-removed,removed_pairs=removed,
                retained_fraction=(total-removed)/total,report_settings_by_mate=settings,chunks=rows,shards_in_input_order=True,
                scope="Every cutadapt and Trim Galore source-count report reconciled. The two mates agree on the first and last retained source spot of each contiguous shard. All shards independently select the same default adapter as the first 1 million whole-lane read 1 records.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);a=p.parse_args()
    (a.stage/"STUDY-TRIM.json").write_text(json.dumps(check(a.stage),indent=2)+"\n")
