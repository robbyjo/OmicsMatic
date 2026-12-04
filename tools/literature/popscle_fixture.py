"""Construct an independently labeled pooled-cell alignment control for popscle."""
from pathlib import Path
import random
import subprocess as sp

def construct(root):
    root.mkdir()
    rand=random.Random(193)
    names=["donor-%02d"%i for i in range(40)]
    cells=[(f"S{i}-{j}",(i,)) for i in range(3) for j in range(8)]
    cells.extend([("pair01",(0,1)),("pair02",(0,2)),("pair12",(1,2)),
                  ("sparse",(0,)),("low-mq",(2,)),("low-bq",(2,)),("below",(0,))])
    (root/"candidates.tsv").write_text("\n".join(names)+"\n")
    (root/"selected.tsv").write_text("".join(b+"\n" for b,_ in cells if b!="below"))
    (root/"rna.tsv").write_text("barcode\trna_umis\n"+"".join(f"{b}\t{999 if b=='below' else 1000 if b=='S0-0' else 1090}\n" for b,_ in cells))
    with (root/"gt.vcf").open("w") as v,(root/"reads.sam").open("w") as sam:
        v.write('##fileformat=VCFv4.2\n##contig=<ID=1,length=1000000>\n')
        for k,num,typ in [("AC","A","Integer"),("AN","1","Integer"),("AF","A","Float")]:
            v.write(f'##INFO=<ID={k},Number={num},Type={typ},Description="{k}">\n')
        for k,num,typ in [("GT","1","String"),("GP","G","Float"),("PL","G","Integer")]:
            v.write(f'##FORMAT=<ID={k},Number={num},Type={typ},Description="{k}">\n')
        v.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+"\t".join(names)+"\n")
        sam.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:1000000\n")
        for i in range(102):
            pos=1000+200*i;g=[rand.choice([0,0,1,2,2]) for _ in names]
            if i==100:g=[1]+[0]*39
            if i==101:g[36:]=[None]*4
            called=[x for x in g if x is not None]; ac=sum(called);an=2*len(called)
            def tag(x):
                if x is None:return "./.:.:."
                return ("0/0","0/1","1/1")[x]+":"+",".join("0.998" if j==x else "0.001" for j in range(3))+":"+",".join("0" if j==x else "30" for j in range(3))
            v.write(f"1\t{pos}\trs{i}\tA\tG\t.\tPASS\tAC={ac};AN={an};AF={ac/an:.7g}\tGT:GP:PL\t"+"\t".join(map(tag,g))+"\n")
            for b,grp in cells:
                if b=="sparse" and i!=0:continue
                copies=16 if b!="sparse" else 1
                alt=round(copies*sum(g[d] for d in grp)/(2*len(grp)))
                for j in range(copies):
                    seq="A"*7+("G" if j<alt else "A")+"A"*7
                    umi="".join("ACGT"[((i*16+j)>>(2*k))&3] for k in range(7))
                    qual=("0" if b=="low-bq" else "I")*15;mq=25 if b=="low-mq" else 60
                    sam.write(f"{b}_{i}_{j}\t0\t1\t{pos-7}\t{mq}\t15M\t*\t0\t0\t{seq}\t{qual}\tCB:Z:{b}\tUB:Z:{umi}\n")
    sp.run(["samtools","view","--no-PG","-bo",root/"reads.bam",root/"reads.sam"],check=True)
    sp.run(["samtools","index",root/"reads.bam"],check=True)
    with (root/"gt.vcf.gz").open("wb") as dest:sp.run(["bgzip","-c",root/"gt.vcf"],stdout=dest,check=True)
    sp.run(["tabix","-p","vcf",root/"gt.vcf.gz"],check=True)
    return cells,names
