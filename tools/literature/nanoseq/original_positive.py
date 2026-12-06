"""Construct explicit software truth in the open human alignment example; both alternate positions are artificial."""
import argparse
from pathlib import Path
import subprocess
import pysam

SNV = 1002239
DELETION = 1002209


def edited(read, fasta):
    if read.is_unmapped or not read.has_tag("RB"):
        return False, False
    start, seq = read.reference_start, list(read.query_sequence)
    quals=list(read.query_qualities)
    q=0
    changes=[]
    new=[]
    def append(op,n):
        if n>0:
            if new and new[-1][0]==op:new[-1]=(op,new[-1][1]+n)
            else:new.append((op,n))
    for op,n in read.cigartuples:
        if op in (0,7,8):
            if start<=SNV<start+n:
                pos=q+SNV-start
                replacement={"A":"G","C":"T","G":"A","T":"C"}[fasta.fetch("1",SNV,SNV+1)]
                seq[pos]=replacement
                quals[pos]=40
                changes.append(("sub",pos))
            if start<DELETION<start+n-1:
                left=DELETION-start
                changes.append(("del",q+left))
                append(op,left);append(2,1);append(op,n-left-1)
            else:append(op,n)
        else:append(op,n)
        if op in (0,1,4,7,8):q+=n
        if op in (0,2,3,7,8):start+=n
    if not changes:return False,False
    for typ,pos in changes:
        if typ=="del":
            del seq[pos]
            del quals[pos]
    read.query_sequence="".join(seq)
    read.query_qualities=quals
    read.cigartuples=new
    return any(k=="sub" for k,_ in changes), any(k=="del" for k,_ in changes)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--in-bam",required=True,type=Path)
    p.add_argument("--fasta",required=True,type=Path)
    p.add_argument("--work",required=True,type=Path)
    a=p.parse_args();a.work.mkdir()
    temp=a.work/"unrecalculated.bam"
    out=a.work/"software-positive.bam"
    subs=dels=0
    with pysam.FastaFile(str(a.fasta)) as fa, pysam.AlignmentFile(str(a.in_bam),"rb") as src, pysam.AlignmentFile(str(temp),"wb",template=src) as f:
        for read in src.fetch(until_eof=True):
            ss,dd=edited(read,fa);subs+=ss;dels+=dd
            f.write(read)
    if min(subs,dels)<4:raise ValueError("Insufficient reads for the constructed positive")
    with out.open("xb") as f:
        subprocess.run(["samtools","calmd","-b",str(temp),str(a.fasta)],stdout=f,check=True)
    subprocess.run(["samtools","index",str(out)],check=True)
    temp.unlink()
    print(f"Artificial substitution in {subs} reads and deletion in {dels} reads")


if __name__=="__main__":
    main()
