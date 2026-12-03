"""Compare the complete donor BigWig import with pyBigWig, chromosome by chromosome."""
import argparse
import csv
import json
from pathlib import Path
import struct
import subprocess

import pyBigWig


def main(rscript):
    track=next(Path(".").glob("GSM*PolCTD.bigWig"))
    with Path("whole-track.log").open("x") as log:
        subprocess.run(["java","-jar","omicsmatic-0.4.1.jar","rtracklayer","--method","import",
                        "--bigwig",str(track),"--edition","1.62.0","--rscript",rscript,"--out","whole-track"],
                       stdout=log,stderr=subprocess.STDOUT,check=True)
    counts={}
    with pyBigWig.open(str(track)) as bw, Path("whole-track/results/signal.tsv").open() as source:
        rows=csv.reader(source,delimiter="\t")
        assert next(rows)==["chrom","start","end","score"]
        # rtracklayer can order chromosomes differently from the on-disk dictionary.
        current=None
        for chrom,start,end,value in rows:
            if chrom!=current:
                if current is not None: assert next(expected,None) is None,current
                assert chrom not in counts,chrom
                current=chrom
                expected=iter(bw.intervals(chrom) or ())
                counts[chrom]=0
            original=next(expected)
            assert int(start)==original[0]+1 and int(end)==original[1],(chrom,start,end,original)
            assert struct.pack("f",float(value))==struct.pack("f",original[2]),(chrom,start,value,original)
            counts[chrom]+=1
        if current is not None: assert next(expected,None) is None
        for chrom in set(bw.chroms())-set(counts): assert not bw.intervals(chrom),chrom
    q=dict(total=sum(counts.values()),records_by_chromosome=counts,
           original_reader="pyBigWig "+pyBigWig.__version__,all_coordinates_and_float32_scores_equal=True)
    Path("whole-track.json").write_text(json.dumps(q,indent=2)+"\n")
    print(q["total"],"records matched")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rscript",required=True)
    main(p.parse_args().rscript)
