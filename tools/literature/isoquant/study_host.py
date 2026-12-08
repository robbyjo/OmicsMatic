"""Measure ordinary endogenous worm transcript isoforms in two independent public direct-RNA libraries."""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
from pathlib import Path
import re
import shutil
import subprocess

from study_inputs import GENOME,GTF,RUNS

GENES=("act-1","tba-1","unc-54","myo-3","eft-3","ama-1","rpl-12","myo-2","eft-4","tbb-2","rps-6","unc-60","egl-15","unc-52","unc-64")
CIGAR=re.compile(r"(\d+)([MIDNSHP=X])")


def chain(pos,cigar):
    junctions=[];start=pos
    parts=CIGAR.findall(cigar)
    assert "".join(n+c for n,c in parts)==cigar
    for n,code in parts:
        n=int(n)
        if code=="N":junctions.append((pos,pos+n-1))
        if code in "MDN=X":pos+=n
    return start,pos-1,tuple(junctions)


def run(stage,aligner,iq):
    a=stage/"analysis";refs=stage/"refs"
    genome=a/"WBcel235.fa"
    if not genome.exists():
        with gzip.open(refs/GENOME,"rb") as inp,genome.open("wb") as out:shutil.copyfileobj(inp,out)
        subprocess.run(["samtools","faidx",str(genome)],check=True)
    panel=a/"host-panel.gtf";bed=a/"host-panel.bed";intervals=defaultdict(list);exons=defaultdict(list)
    with gzip.open(refs/GTF,"rt") as g,panel.open("w") as out:
        for line in g:
            if line.startswith("#"):out.write(line);continue
            c=line.rstrip("\n").split("\t");attr=dict(re.findall(r'(\w+) "([^"]+)"',c[8]))
            gene=attr.get("gene_name")
            if gene not in GENES:continue
            assert attr["gene_biotype"]=="protein_coding";out.write(line)
            if c[2]=="gene":intervals[c[0]].append((int(c[3]),int(c[4]),gene,c[6],attr["gene_id"]))
            if c[2]=="exon":exons[gene,attr["transcript_id"]].append((int(c[3]),int(c[4])))
    present={x[2] for rows in intervals.values() for x in rows}
    missing=sorted(set(GENES)-present)
    assert missing==["eft-3","eft-4"],missing
    annot=defaultdict(set)
    for (gene,tx),parts in exons.items():
        parts.sort();annot[gene].add(tuple((l[1]+1,r[0]-1) for l,r in zip(parts,parts[1:])))
    with bed.open("w") as out:
        for chrom,ls in intervals.items():
            for s,e,g,_,_ in ls:out.write(f"{chrom}\t{s-1}\t{e}\t{g}\n")
    def align(sample):
        bam=a/(sample+".bam");counts=Counter();qc=Counter();entries=[]
        cmd=[str(aligner),"-t","3","-ax","splice","-uf","-k14",str(genome),str(refs/(sample+".first-50000.fastq.gz"))]
        with (a/(sample+".mapping.log")).open("w") as err,(a/(sample+".panel.sam")).open("w") as sam,subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=err,text=True) as proc:
            for line in proc.stdout:
                if line.startswith("@"):sam.write(line);continue
                f=line.rstrip().split("\t")
                if int(f[1])&(4|256|2048) or int(f[4])<20:continue
                chrom=f[2];position=int(f[3])
                possible=[i for i in intervals.get(chrom,[]) if i[0]<=position<=i[1]]
                if not possible:continue
                s,e,introns=chain(position,f[5])
                possible=[i for i in possible if e<=i[1]]
                if len(possible)!=1:continue
                gene=possible[0][2]
                sam.write(line);counts[gene]+=1
                if introns:
                    qc["spliced"]+=1
                    if introns in annot[gene]:qc["exact_full_annotated_intron_chain"]+=1
                    elif all(any(j in chain_ for chain_ in annot[gene]) for j in introns):qc["all_junctions_annotated_without_full_chain_match"]+=1
                    else:qc["at_least_one_junction_outside_annotation"]+=1
                entries.append((f[0],gene,s,e,";".join(f"{l}-{r}" for l,r in introns)))
            assert proc.wait()==0
        with (a/(sample+".raw-host-chains.tsv")).open("w") as out:
            w=csv.writer(out,delimiter="\t");w.writerow(["read","gene","start","end","introns"]);w.writerows(entries)
        subprocess.run(["samtools","sort","-@", "1","-o",str(bam),str(a/(sample+".panel.sam"))],check=True)
        subprocess.run(["samtools","index",str(bam)],check=True)
        assert int(subprocess.check_output(["samtools","view","-c",str(bam)]))==len(entries)
        return dict(sample=sample,reads=len(entries),genes=dict(sorted(counts.items())),raw_chain_counts=dict(qc))
    with ThreadPoolExecutor(2) as ex:ops=list(ex.map(align,RUNS))
    (stage/"STUDY-HOST.json").write_text(json.dumps(dict(status="PASS",design="Two Roach young-adult technical replicate libraries. All reads compete against the full WBcel235 genome; only primary MAPQ>=20 reads contained in exactly one named host gene enter scientific comparisons.",
          method="minimap2 -ax splice -uf -k14 for direct RNA; annotation release 104; primary genomic coordinates one-based inclusive",
          aligner_version=subprocess.check_output([str(aligner),"--version"],text=True).strip(),prespecified_genes=list(GENES),exact_annotation_symbols=sorted(present),missing_exact_symbols=missing,results=ops),indent=2)+"\n")
    def fit(acc):
        out=a/("direct-"+acc)
        cmd=[str(iq),"--data_type","nanopore","--reference",str(genome),"--genedb",str(panel),"--bam",str(a/(acc+".bam")),
             "--output",str(out),"--prefix",acc,"--threads","2","--check_canonical"]
        with (a/("direct-"+acc+".log")).open("w") as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
    with ThreadPoolExecutor(2) as ex:list(ex.map(fit,RUNS))


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("--aligner",required=True,type=Path);p.add_argument("--isoquant",required=True,type=Path)
    x=p.parse_args();run(x.stage.resolve(),x.aligner,x.isoquant)
