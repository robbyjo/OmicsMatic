"""Construct true-label HPRep stage-3 inputs and validate independent per-chromosome fits."""
import argparse
import gzip
import json
import math
from pathlib import Path


def transfer(source, output, chrom, header, check_rows=False):
    with source.open() as f:
        assert f.readline().split()==header
        for line in f:
            fields=line.split()
            assert fields[0]=="chr1"
            fields[0]=chrom
            if check_rows:
                count,mean,normalized=map(float,fields[-3:])
                if not math.isclose(math.log2(1+count/mean),normalized,rel_tol=1e-12,abs_tol=1e-12):
                    raise ValueError("Normalized contact does not match its observed/expected counts.")
            output.write("\t".join(fields)+"\n")


def build(fits, output):
    roster={chrom:json.loads((fits/chrom/"normalization.json").read_text()) for chrom in ["chr1","chr21"]}
    assert all(len(rows)==12 and all(i["status"]=="passed" for i in rows) for rows in roster.values())
    samples=sorted(i["sample"] for i in roster["chr1"])
    assert samples==sorted(i["sample"] for i in roster["chr21"])
    output.mkdir(parents=True,exist_ok=False)
    normalized_header=["Chr","Bin1","Bin2","Obs_count","Exp_count","Normalized_count"]
    anchor_header=["chr","start","end"]
    with (output/"samples.tsv").open("w") as m:
        m.write("sample\tnormalized\tanchors\n")
        for sample in samples:
            paths=[output/(sample+"."+ext+".txt.gz") for ext in ["normalized","anchors"]]
            with gzip.open(paths[0],"wt",compresslevel=1) as norm, gzip.open(paths[1],"wt",compresslevel=1) as anchors:
                norm.write("\t".join(normalized_header)+"\n")
                anchors.write("\t".join(anchor_header)+"\n")
                for chrom in ["chr1","chr21"]:
                    group=fits/chrom/"samples"
                    transfer(group/(sample+".normalized.txt"),norm,chrom,normalized_header,True)
                    transfer(group/(sample+".anchors.txt"),anchors,chrom,anchor_header)
            m.write(f"{sample}\t{paths[0].name}\t{paths[1].name}\n")
    return samples


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--fits",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    build(args.fits,args.out)
