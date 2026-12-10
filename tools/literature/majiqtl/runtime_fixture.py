"""Create a small deterministic numeric sQTL technical fixture. No individual-level study data."""
import argparse
from pathlib import Path
import numpy as np
import pysam

def prepare(out):
    out.mkdir(exist_ok=False)
    rng=np.random.RandomState(513)
    ids=[f"S{i:02d}" for i in range(60)]
    meta=["#chrom","start","end","id","gene","strand"]
    vcf=['##fileformat=VCFv4.2','##contig=<ID=chr22,length=10000000>',
         '##FORMAT=<ID=GT,Number=1,Type=String,Description="Synthetic genotype">',
         "\t".join(["#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",*ids])]
    bed={name:["\t".join(meta+ids)] for name in ("psi","junction","total")}
    for j in range(3):
        base=1000000 + j*20000
        gene="ENSG%011d"%(j+1)
        gmat=[rng.binomial(2,q,len(ids)) for q in (.18,.32,.41,.22)]
        for k,g in enumerate(gmat):
            gt=[("0/0","0/1","1/1")[x] for x in g]
            vcf.append("\t".join(["chr22",str(base+90*k-35),f"v{j+1}_{k+1}","A","G",".","PASS",".","GT",*gt]))
        for k in range(3):
            start=base+10*k
            bid=f"gene:{gene}:s:{start}-{start+50}:{start+50}-{start+100}"
            fields=["chr22",str(base),str(base+400),bid,gene,"+" if j!=1 else "-"]
            p=1/(1+np.exp(-(-.7+(.25+.25*k)*gmat[k]+rng.normal(0,.7,len(ids)))))
            n=rng.randint(20,101,len(ids))
            y=rng.binomial(n,p)
            for name,values in (("psi",y/n),("junction",y),("total",n)):
                bed[name].append("\t".join(fields+[str(x) for x in values]))
    for name,lines,ext in [("genotypes",vcf,"vcf")]+[(k,rows,"bed") for k,rows in bed.items()]:
        src=out/(name+"."+ext)
        src.write_text("\n".join(lines)+"\n")
        bgz=str(src)+".gz"
        pysam.tabix_compress(str(src),bgz,force=False)
        pysam.tabix_index(bgz,preset=ext,force=False)
    (out/"cov.tsv").write_text("\t".join(["factor",*ids])+"\n"+"\t".join(["batch",*[str(i%3) for i in range(len(ids))]])+"\n")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    prepare(parser.parse_args().out)
