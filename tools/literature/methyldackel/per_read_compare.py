"""Verify native per-alignment CpG fractions on human bisulfite data against release 0.5.2 and pysam."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import pysam

PROFILES = {
    "chr1-default": ("chr1", 10, 5, 0, 0, None),
    "chr21-default": ("chr21", 10, 5, 0, 0, None),
    "chr21-mapq0": ("chr21", 0, 5, 0, 0, None),
    "chr21-phred25": ("chr21", 10, 25, 0, 0, None),
    "chr21-flags": ("chr21", 0, 5, 192, 2304, None),
    "chr1-region": ("chr1", 0, 5, 0, 0, "chr1:10005-150000"),
    "chr1-cram-bgzf": ("chr1", 10, 5, 0, 0, None),
}

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def paths(name,inputs,work):
    chrom=PROFILES[name][0]
    fasta=inputs/(chrom+".fa"); bam=inputs/(chrom+".bam")
    if name=="chr1-cram-bgzf":
        fasta=work/"chr1.fa.gz";bam=work/"chr1.cram"
    return fasta,bam

def prepare(inputs,work,exe):
    work.mkdir(parents=True,exist_ok=True)
    with (work/"chr1.fa.gz").open("xb") as f:
        subprocess.run(["bgzip","-c",str(inputs/"chr1.fa")],stdout=f,check=True)
    subprocess.run(["samtools","faidx",str(work/"chr1.fa.gz")],check=True)
    subprocess.run(["samtools","view","-C","-T",str(inputs/"chr1.fa"),"-o",str(work/"chr1.cram"),str(inputs/"chr1.bam")],check=True)
    subprocess.run(["samtools","index",str(work/"chr1.cram")],check=True)
    for name,(_,mapq,qual,require,ignore,region) in PROFILES.items():
        fasta,bam=paths(name,inputs,work)
        cmd=[str(exe),"perRead","-q",str(mapq),"-p",str(qual),"-R",str(require),"-F",str(ignore)]
        if region:cmd+=["-r",region]
        with (work/(name+".upstream.tsv")).open("xb") as f:
            subprocess.run(cmd+[str(fasta),str(bam)],check=True,stdout=f)
    print("Original executable profiles finished")

def strict_rows(bam,fasta,profile):
    chrom,mapq,qual,required,ignored,region=profile
    with pysam.FastaFile(str(fasta)) as ref,pysam.AlignmentFile(str(bam),reference_filename=str(fasta)) as align:
        seq=ref.fetch(chrom).upper()
        first,last=0,len(seq)
        if region:
            left,right=region.split(":")[1].split("-")
            first,last=int(left)-1,int(right)
        for r in align.fetch(chrom,first,last):
            if r.reference_start<first or r.mapping_quality<mapq or (r.flag&ignored) or (required and not r.flag&required):continue
            xg=str(r.get_tag("XG")) if r.has_tag("XG") else ""
            if xg[:1] in ("C","G"):top=xg.startswith("C")
            elif not r.is_paired or r.is_read1:top=not r.is_reverse
            else:top=r.is_read2 and r.is_reverse
            m=u=0
            bases=r.query_sequence or "";qualities=r.query_qualities
            for q,pos in r.get_aligned_pairs(matches_only=True):
                if qualities is not None and qualities[q]<qual:continue
                if top and seq[pos:pos+2]=="CG":
                    m+=int(bases[q]=="C");u+=int(bases[q]=="T")
                if not top and pos>0 and seq[pos-1:pos+1]=="CG":
                    m+=int(bases[q]=="G");u+=int(bases[q]=="A")
            count=m+u
            yield (r.query_name,r.reference_name,str(r.reference_start),("%.6f"%(100.0*m/count)) if count else "0.0",str(count))

def compare(inputs,work,jar,new):
    new.mkdir(exist_ok=False)
    results={}
    for name,profile in PROFILES.items():
        _,mapq,qual,required,ignored,region=profile
        fa,bam=paths(name,inputs,work)
        upstream=(work/(name+".upstream.tsv")).read_bytes()
        strict="".join("\t".join(r)+"\n" for r in strict_rows(bam,fa,profile)).encode()
        report={}
        for mode,expected in (("source",upstream),("strict",strict)):
            out=new/(name+"-"+mode)
            cmd=["java","-jar",str(jar),"methyldackel","per-read","--reference",str(fa),"--bam",str(bam),
                 "--out",str(out),"--min-mapq",str(mapq),"--min-phred",str(qual),"--require-flags",str(required),
                 "--ignore-flags",str(ignored),"--quality-mode",mode,"--no-config"]
            if region:cmd+=["--region",region]
            subprocess.run(cmd,check=True)
            actual=(out/"reads.tsv").read_bytes()
            n=actual.count(b"\n")
            if actual!=expected:
                a,b=actual.splitlines(),expected.splitlines()
                diff=sum(x!=y for x,y in zip(a,b))+abs(len(a)-len(b))
                raise AssertionError(f"{name} {mode}: {n} observed rows, {len(b)} expected, {diff} differ")
            info=sum(int(r.rsplit(b"\t",1)[1]) for r in actual.splitlines())
            report[mode]={"rows":n,"informative_calls":info,"zero_informative":sum(r.endswith(b"\t0") for r in actual.splitlines()),
                          "sha256":hashlib.sha256(actual).hexdigest(),"byte_identical":True}
        report["source_vs_strict_rows_differing"]=sum(a!=b for a,b in zip(upstream.splitlines(),strict.splitlines()))
        results[name]=report
    out={"status":"PASS","jar_sha256":sha(jar),"release":"MethylDackel 0.5.2 / HTSlib 1.11","pysam":pysam.__version__,
         "scope":"Read-level CpG percentages on two public human GM12878 alignments; profiles overlap. The published KDM2A workflow used extract and mbias.",
         "profiles":results}
    (new/"PER-READ-COMPARISON.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(results))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("op",choices=["prepare","compare"])
    for name in ("inputs","work","engine"):p.add_argument(name,type=Path)
    p.add_argument("--new",type=Path)
    a=p.parse_args()
    if a.op=="prepare":prepare(a.inputs,a.work,a.engine)
    else:compare(a.inputs,a.work,a.engine,a.new)
