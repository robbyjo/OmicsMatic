"""Prepare a bounded, labeled, real study chromosome for painting or other haplotype summaries."""
import argparse
from bisect import bisect_right
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import subprocess



def sample_names(path):
    return subprocess.check_output(["bcftools","query","-l",str(path)],text=True).splitlines()

def genotypes(path):
    proc=subprocess.Popen(["bcftools","query","-f","%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n",str(path)],stdout=subprocess.PIPE,text=True)
    for line in proc.stdout:
        row=line.rstrip().split("\t")
        yield (row[0],int(row[1]),row[2],row[3]),row[4:]
    if proc.wait():raise ValueError("bcftools query failed")

def digest(path):
    h=sha256()
    with path.open("rb") as stream:
        while part:=stream.read(1<<20):h.update(part)
    return h.hexdigest()

def prepare(root, chromosome=22):
    src=root/"arm-shared.bcf";out=root/"arm-phased.bcf"
    ids=sample_names(src);assert ids==sample_names(out) and len(ids)==36
    positions=[];hap=[bytearray() for _ in range(2*len(ids))];counts=Counter()
    for (key,a),(other,b) in zip(genotypes(src),genotypes(out),strict=True):
        if key!=other or len(a)!=len(ids) or len(b)!=len(ids):raise ValueError("Allele or subject axis changed")
        if key[0]!=str(chromosome) or (positions and positions[-1]>=key[1]):raise ValueError("Wrong marker order")
        positions.append(key[1])
        for i,(unphased,phased) in enumerate(zip(a,b,strict=True)):
            x=unphased.replace("|","/").split("/");y=phased.split("|")
            if len(y)!=2 or set(y)-{"0","1"}:raise ValueError("Incomplete phased result")
            if sorted(x)!=sorted(y):raise ValueError("Genotype dosage changed")
            counts["exact_genotypes"]+=1
            if x[0]!=x[1]:
                counts["heterozygotes"]+=1
                counts["locally_phased_input_heterozygotes" if "|" in unphased else "unphased_input_heterozygotes"]+=1
            for j in (0,1):hap[2*i+j].append(ord(y[j]))
    with (root/f"armenia-chr{chromosome}.phase").open("w") as f:
        print(len(hap),len(positions),"P "+" ".join(map(str,positions)),sep="\n",file=f)
        for z in hap:print(z.decode(),file=f)
    (root/"armenia.ids").write_text("".join(f"AM{i:02} Armenian 1\n" for i in range(1,len(ids)+1)))
    (root/"private-original-id-map.tsv").write_text("surrogate\tsource\n"+"".join(f"AM{i:02}\t{s}\n" for i,s in enumerate(ids,1)))
    marker_map=[line.split() for line in (root/"source.map").read_text().splitlines()]
    coords=[int(r[3]) for r in marker_map]
    cm=[float(r[2]) for r in marker_map]
    if any(b<=a for a,b in zip(coords,coords[1:])) or any(b<a for a,b in zip(cm,cm[1:])):
        raise ValueError("Unordered genetic map")
    def interpolate(pos):
        i=bisect_right(coords,pos)
        if i==0:return cm[0]
        if i==len(coords):return cm[-1]
        return cm[i-1]+(cm[i]-cm[i-1])*(pos-coords[i-1])/(coords[i]-coords[i-1])
    distances=[interpolate(pos) for pos in positions]
    rate=[(end-start)/100/(p2-p1) for start,end,p1,p2 in zip(distances,distances[1:],positions,positions[1:])]
    with (root/f"armenia-chr{chromosome}.recomb").open("w") as f:
        print("start.pos recom.rate.perbp",file=f)
        for pos,r in zip(positions,[*rate,0],strict=True):print(pos,format(r,".16g"),file=f)
    # Show only aggregate contents, counts and checksums in the public record.
    return dict(status="PASS",study="P180",genome_reference="GRCh37/hs37d5",chromosome=chromosome,samples=len(ids),haplotypes=len(hap),
        input_chromosome_records=sum(1 for _ in genotypes(root/"arm-source.bcf")),passed_within_study_filters=sum(1 for _ in genotypes(root/"arm-filtered.bcf")),
        reference_panel_samples=len(sample_names(root/"reference.bcf")),allele_matched_sites=len(positions),first_position=positions[0],last_position=positions[-1],
        haplotype_source="Independent SHAPEIT5 5.1.1 phase_common (one thread, seed 15052011); full study chromosome filtered before exact 1000 Genomes phase 3 intersection.",
        preexisting_partial_phase="GATK local diploid phase appears in a subset of input genotypes. The released VCF is not a complete study-painted haplotype matrix.",
        genotype_comparison=dict(counts),zero_rate_intervals=sum(r==0 for r in rate),map_morgans=(distances[-1]-distances[0])/100,
        phase_sha256=digest(root/f"armenia-chr{chromosome}.phase"),recomb_sha256=digest(root/f"armenia-chr{chromosome}.recomb"),
        historical_panel=dict(samples=926,variants=482117,chromosomes="autosomes"),
        historical_panel_reconstructed=False)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("directory",type=Path);parser.add_argument("receipt",type=Path)
    parser.add_argument("--chromosome",type=int,choices=range(1,23),default=22)
    args=parser.parse_args();args.receipt.write_text(json.dumps(prepare(args.directory,args.chromosome),indent=2)+"\n")
