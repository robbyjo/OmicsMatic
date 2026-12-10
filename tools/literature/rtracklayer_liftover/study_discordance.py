"""Write all public P201 target coordinates that disagree with a unique BLUEPRINT lift."""
import argparse
import csv
from pathlib import Path

def rows(p):
    with p.open() as f:
        yield from csv.DictReader(f,delimiter="\t")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage",type=Path,required=True)
    p.add_argument("--qualified",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    target={}
    ambiguous=set()
    both=set()
    for r in rows(a.stage/"panel/target.tsv"):
        key=r["rsid"]
        loc=(r["chrom"],int(r["start"]),int(r["end"]))
        if key in target:
            if loc!=target[key][1:]: ambiguous.add(key)
            elif target[key][0]!=r["table"]: both.add(key)
        else: target[key]=(r["table"],*loc)
    source={r["id"]:r for r in rows(a.stage/"panel/crosswalk.tsv") if r["rsid"] in target and r["rsid"] not in ambiguous}
    eligible={r["id"] for r in rows(a.qualified/"points-direct162/counts.tsv") if r["mappings"]=="1"}
    with a.out.open("w") as out:
        out.write("rsid\tP201_table\tBLUEPRINT_hg19_chrom\tBLUEPRINT_hg19_pos\tREF\tALT\tlifted_hg38_chrom\tlifted_hg38_pos\tchain_strand\tP201_hg38_chrom\tP201_hg38_pos\tP201_minus_lifted_bp\n")
        for r in rows(a.qualified/"points-direct162/ranges.tsv"):
            raw=source.get(r["id"])
            if raw is None or r["id"] not in eligible:continue
            key=raw["rsid"]
            table,ch,lo,hi=target[key]
            lifted=(r["chrom"],int(r["start"]),int(r["end"]))
            if lifted==(ch,lo,hi):continue
            vals=[key,"S4,S5" if key in both else table,raw["chrom"],raw["pos"],raw["ref_allele"],raw["alt_allele"],lifted[0],lifted[1],r["strand"],ch,lo,lo-lifted[1] if ch==lifted[0] else "NA"]
            out.write("\t".join(map(str,vals))+"\n")
if __name__=="__main__":
    main()
