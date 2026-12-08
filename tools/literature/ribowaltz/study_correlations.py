"""Evaluate prespecified coding-interval masks on all four original P001 figure count vectors."""
import argparse
import json
from pathlib import Path

import numpy as np


def main(stage):
    w=stage/"analysis";out=[]
    printed={"GSM8196131":(.995,.934),"GSM8196133":(.994,.921)}
    for s1,s2 in (("GSM8196131","GSM8196132"),("GSM8196133","GSM8196134")):
        lengths=np.load(w/(s1+".tx-lengths.npy")).astype(np.int64)
        assert np.array_equal(lengths,np.load(w/(s2+".tx-lengths.npy")))
        start=np.r_[0,np.cumsum(lengths)[:-1]]
        pos=np.arange(lengths.sum())-np.repeat(start,lengths)
        remaining=np.repeat(lengths,lengths)-1-pos
        x,y=(np.load(w/(s+".codon-counts.npy")) for s in (s1,s2))
        for key,padding in (("all_deposited_positions",0),("coding_region",7),("coding_region_without_first_and_last_five_codons",12)):
            valid=(pos>=padding)&(remaining>=padding)
            xc=np.add.reduceat(np.where(valid,x,0),start)
            yc=np.add.reduceat(np.where(valid,y,0),start)
            for unit,a,b,i in (("transcript",xc,yc,0),("codon",x[valid],y[valid],1)):
                value=float(np.corrcoef(a,b)[0,1])
                out.append(dict(sample_pair=[s1,s2],position_mask=key,unit=unit,rows=len(a),
                           pearson=value,printed=printed[s1][i],matches_three_decimal_rounding=round(value,3)==printed[s1][i]))
    (stage/"STUDY-CORRELATIONS.json").write_text(json.dumps(dict(status="PASS",comparisons=out,
        scope="Each whole-pair calculation includes all transcripts. The full deposit, CDS, and five-codon internal CDS are explicit coordinate sensitivities. Only the internal mask was stated for the separate pause-score normalization."),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);main(p.parse_args().stage)
