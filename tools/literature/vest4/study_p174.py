"""Verify the eleven VEST4 Table S2 numbers and PDF cell fills against the original Table S5 and Pejaver thresholds."""
import argparse
import collections
import json
import re
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"bayesdel"))
from study_extract import sheet,tsv

def classify(score):
    if score<=0.302:return "BP4_moderate"
    if score<=0.449:return "BP4_supporting"
    if score>=0.965:return "PP3_strong"
    if score>=0.861:return "PP3_moderate"
    if score>=0.764:return "PP3_supporting"
    return "indeterminate"

def direction(category):
    return "red" if category.startswith("PP3") else "green" if category.startswith("BP4") else "yellow"

def check(root,book,pdf):
    import pymupdf
    p=root/"P174";p.mkdir(exist_ok=True)
    rows=sheet(book,3);hdr={v:k for k,v in next(rows).items()};pg=pymupdf.open(pdf)[26];words=pg.get_text("words")
    assert sum("VEST4" in w[4] and 439<w[0]<496 for w in words)==1
    colors={(1.,0.,0.):"red",(1.,1.,0.):"yellow",(.573,.816,.314):"green"}
    cells=sorted([(a["rect"].y0,a["rect"].y1,colors[tuple(round(c,3) for c in a["fill"])]) for a in pg.get_drawings()
        if a["fill"] and tuple(round(c,3) for c in a["fill"]) in colors and abs(a["rect"].x0-439)<1 and 55<a["rect"].width<59])
    rows=list(rows);assert len(rows)==len(cells)==11
    data=[];lookup=[]
    for i,(r,(lo,hi,color)) in enumerate(zip(rows,cells),1):
        score=float(r[hdr["VEST4_score"]]);rank=float(r[hdr["VEST4_rankscore"]]);tx=r[hdr["Ensembl_transcriptid"]]
        assert re.fullmatch(r"ENST\d+(?:\.\d+)?",tx)
        lookup.append(dict(chrom=r[hdr["chr"]],pos=r[hdr["pos"]],ref=r[hdr["ref"]],alt=r[hdr["alt"]],transcript=tx,score=score))
        word=[w[4] for w in words if 439<w[0]<496 and lo<(w[1]+w[3])/2<hi]
        assert len(word)==1
        shown=float(word[0]); data.append(dict(row=i,score=score,rankscore=rank,displayed=shown,printed_color=color,raw_category=classify(score),rank_category=classify(rank),transcript=tx))
    tsv(p/"VEST4-score-evidence.tsv",list(data[0]),data)
    tsv(p/"GRCh38-transcript-lookup.tsv",list(lookup[0]),lookup)
    result=dict(status="PASS",variants=len(rows),transcript_slots_observed_per_allele=[1],MANE_RefSeq="NM_012308.3",unique_Ensembl_transcripts=len({r["transcript"] for r in data}),
          printed_value_matches_raw=sum(abs(r["displayed"]-r["score"])<1e-9 for r in data),
          printed_value_matches_rankscore=sum(abs(r["displayed"]-r["rankscore"])<1e-9 for r in data),
          printed_direction_matches_raw=sum(direction(r["raw_category"])==r["printed_color"] for r in data),
          printed_direction_matches_rankscore=sum(direction(r["rank_category"])==r["printed_color"] for r in data),
          rows_with_different_strength_if_rankscore_is_used=sum(r["raw_category"]!=r["rank_category"] for r in data),printed_fill_counts=dict(collections.Counter(r["printed_color"] for r in data)),raw_evidence_counts=dict(collections.Counter(r["raw_category"] for r in data)),
          rankscore_evidence_sensitivity=dict(collections.Counter(r["rank_category"] for r in data)),max_absolute_printed_vs_raw=max(abs(r["displayed"]-r["score"]) for r in data))
    (root/"STUDY-P174.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",required=True,type=Path);p.add_argument("--workbook",required=True,type=Path);p.add_argument("--pdf",required=True,type=Path);p.add_argument("--pymupdf",required=True,type=Path)
    a=p.parse_args();sys.path.insert(0,str(a.pymupdf.resolve()));check(a.root,a.workbook,a.pdf)
