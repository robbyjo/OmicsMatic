"""Audit fixed BED interval coverage independently using a complete CpG matrix."""
from argparse import ArgumentParser
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path
import gzip
import json
from compare_native_calls import read_calls

def lines(path):
    return gzip.open(path,"rt") if path.suffix == ".gz" else path.open()

def audit(matrix, bed, original, native, covered_bed=None):
    positions = defaultdict(list)
    with lines(matrix) as stream:
        header = next(stream).rstrip().split("\t")
        for line in stream:
            chrom, p, *samples = line.rstrip("\r\n").split("\t")
            if len(samples) != len(header)-2 or not all(0 <= float(x) <= 1 for x in samples):
                raise ValueError("A complete matrix of fractions is required for this coverage audit")
            vals = positions[chrom]
            if vals and int(p) <= vals[-1]:
                raise ValueError("Matrix positions must be strictly increasing within chromosome")
            vals.append(int(p))
    count, eligible = {}, []
    with lines(bed) as stream:
        for row in stream:
            if not row.strip() or row.startswith("#"):
                continue
            c, a, b, *_ = row.split()
            coords = c, int(a), int(b)
            if coords in count or not 0 <= int(a) < int(b):
                raise ValueError("Invalid or repeated BED interval")
            sites = positions[c]
            count[coords] = bisect_right(sites,int(b))-bisect_right(sites,int(a))
            if count[coords]:
                eligible.append(row.rstrip("\r\n"))
    if covered_bed:
        with covered_bed.open("x") as out:
            out.write("\n".join(eligible)+"\n")
    result = {"bed_intervals":len(count),"covered_intervals":len(eligible),
              "matrix_sites":sum(map(len,positions.values()))}
    for name,path in [("original",original),("native",native)]:
        calls = read_calls(path)
        mismatch = [{"chrom":k[0],"start":k[1],"end":k[2],"reported":int(v[5]),"observed":count.get(k)}
                    for k,v in calls.items() if int(v[5]) != count.get(k)]
        result[name] = {"reported":len(calls),"site_count_disagreements":mismatch}
    return result

if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for key in ["matrix","bed","original","native","out"]:
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--covered-bed",type=Path)
    args = parser.parse_args()
    result = audit(args.matrix,args.bed,args.original,args.native,args.covered_bed)
    with args.out.open("x") as stream:
        json.dump(result,stream,indent=2)
        stream.write("\n")
