"""Render tagged fgbio 1.3.0 adjacency regression inputs as neutral, coordinate-sorted SAM fixtures."""
import argparse
import json
from pathlib import Path

SOURCE = "https://github.com/fulcrumgenomics/fgbio/blob/e172300a9423b3afccb4ef4f69a58e55ba10b4d4/src/test/scala/com/fulcrumgenomics/umi/GroupReadsByUmiTest.scala"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir()
    seq, qual = "ACGT"*12+"AC", "I"*50
    header = ["@HD\tVN:1.6\tSO:coordinate","@SQ\tSN:chr17\tLN:83257441",
              "@RG\tID:r1\tSM:fixture\tLB:libA\tPL:ILLUMINA","@RG\tID:r2\tSM:fixture\tLB:libA\tPL:ILLUMINA",
              "@RG\tID:r3\tSM:fixture\tLB:libB\tPL:ILLUMINA"]
    records = []
    expected = {}
    def add(case, counts, pos, rg="r1", pair=False, mapq=30, extra_flag=0):
        width=sum(n for u,n in counts)
        offset=0
        for umi,n in counts:
            for k in range(n):
                offset+=1
                name=f"{case}-{offset:0{len(str(width))}d}"
                coords=[(99,pos,pos+73,123),(147,pos+73,pos,-123)] if pair else [(0,pos,0,0)]
                for flag,here,mate,tlen in coords:
                    fields=[name,str(flag|extra_flag),"chr17",str(here),str(mapq),"50M","=" if pair else "*",str(mate),str(tlen),seq,qual,
                            "RG:Z:"+rg,"RX:Z:"+umi]
                    if pair:fields+=["MC:Z:50M",f"MQ:i:{mapq}"]
                    records.append((here,fields))
    def original(case,umis,pos,expected_groups):
        add(case,umis,pos)
        expected[case]=[sorted(s) for s in expected_groups]
    original("singletons", [("AAAAAA",1),("AAAAAC",1),("AAAAAG",1)], 1000,
             [{"AAAAAA","AAAAAC","AAAAAG"}])
    original("counts", [("AAAAAA",3),("AAAAAC",2),("AAAAAG",1),("AAATAA",1)], 1500,
             [{"AAAAAA","AAAAAC","AAAAAG","AAATAA"}])
    original("observed-regression", [("CGGGGG",1),("GTGGGG",1),("GGGGGG",1),("CTCACA",1),("TGCAGT",1),("CTCACA",1),("CGGGGG",1)], 2000,
             [{"CGGGGG","GGGGGG","GTGGGG"},{"CTCACA"},{"TGCAGT"}])
    original("deep", [("AAAAAA",256),("TAAAAA",128),("TTAAAA",64),("TTTAAA",32),("TTTTAA",16)],3000,
             [{"AAAAAA","TAAAAA","TTAAAA","TTTAAA","TTTTAA"}])
    add("tied-child",[("AAAA",4),("AATT",4),("AAAT",2)],4000)
    add("same-library-a",[("GTGT",2)],4500,rg="r1",pair=True)
    add("same-library-b",[("GTGT",1)],4500,rg="r2",pair=True)
    add("different-library",[("GTGT",2)],4500,rg="r3",pair=True)
    add("below-mapq",[("ACAC",1)],5000,pair=True,mapq=29)
    add("at-mapq",[("ACAC",2)],5000,pair=True,mapq=30)
    add("qc-fail",[("GGGG",1)],6000,extra_flag=512)
    add("secondary",[("GTTT",1)],6000,extra_flag=256)
    add("supplementary",[("GGTT",1)],6000,extra_flag=2048)
    add("ambiguous-umi",[("GCNC",1)],6000)
    records.sort(key=lambda pair:pair[0])
    (args.out/"adjacency.sam").write_text("\n".join(header+["\t".join(r) for _,r in records])+"\n")
    (args.out/"group-expectations.json").write_text(json.dumps({"upstream":SOURCE,"expected_umi_families":expected},indent=2)+"\n")


if __name__ == "__main__":
    main()
