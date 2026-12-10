"""Make a deterministic paired-BAM control for clipping, BWA mapping, duplicate marking and unmapped reads."""
import argparse
from pathlib import Path
import random
import subprocess


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--bwa",required=True)
    args=parser.parse_args()
    root=args.directory
    root.mkdir()
    rng=random.Random(765)
    ref="".join(rng.choices("ACGT",k=20000))
    (root/"reference.fa").write_text(">synthetic\n"+ref+"\n")
    bwa=args.bwa
    subprocess.run([bwa,"index",root/"reference.fa"],check=True)
    records=[]
    for i,(start,length) in enumerate([(x,190) for x in range(150,18000,400)]+[(150,190)]*6+[(8000,55),(10000,55)]):
        fragment=ref[start:start+length]
        rc=fragment.translate(str.maketrans("ACGT","TGCA"))[::-1]
        for flag,seq in [(77,fragment),(141,rc)]:
            bases=(seq+"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC")[:75]
            records.append([f"fixture:1:1101:{i+100}:{i+200}",str(flag),"*","0","0","*","*","0","0",bases,"I"*len(bases),"RG:Z:library"])
    for flag in [77,141]:
        records.append(["fixture:1:1101:999:999",str(flag),"*","0","0","*","*","0","0","N"*75,"I"*75,"RG:Z:library"])
    header="@HD\tVN:1.6\tSO:unsorted\n@RG\tID:library\tSM:fixture\tLB:mock\tPL:ILLUMINA\n"
    raw=(header+"\n".join("\t".join(row) for row in records)+"\n").encode()
    subprocess.run(["samtools","view","--no-PG","-b","-o",root/"pairs.bam","-"],input=raw,check=True)
    print(len(records))


if __name__=="__main__":
    main()
