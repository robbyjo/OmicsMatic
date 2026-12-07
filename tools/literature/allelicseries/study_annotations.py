"""Extract VEP-classified coding alleles from gnomAD for the reported human lipid genes."""
import argparse
import csv
import gzip
import hashlib
import json
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import re

VERSION = "3.1.2"
VCF = "https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1.2/vcf/genomes/gnomad.genomes.v3.1.2.sites.{}.vcf.bgz"
GENCODE = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeCompV35.txt.gz"
PTV = {"splice_acceptor_variant","splice_donor_variant","stop_gained","frameshift_variant"}
MISSENSE = {"missense_variant","inframe_deletion","inframe_insertion","stop_lost","start_lost","protein_altering_variant"}


def classify(vep):
    con = set(vep["Consequence"].split("&"))
    if con & PTV and vep["LoF"] == "HC":
        return 3
    if not con & MISSENSE:
        return 0
    pp = vep["PolyPhen"].split("(")[0]
    sift = vep["SIFT"].split("(")[0]
    if pp in {"probably_damaging","possibly_damaging"} and sift in {"deleterious","deleterious_low_confidence"}:
        return 2
    if pp == "benign" and sift in {"tolerated","tolerated_low_confidence"}:
        return 1
    return 0


def regions(genes, gencode):
    windows = defaultdict(list)
    located = set()
    with gzip.open(gencode,"rt") as stream:
        for line in stream:
            row = line.rstrip().split("\t")
            if row[12] not in genes or row[2] not in {"chr"+str(c) for c in range(1,23)}:
                continue
            located.add(row[12])
            starts = map(int,row[9].strip(",").split(","))
            ends = map(int,row[10].strip(",").split(","))
            windows[row[2]].extend((start-2,end+2,row[12]) for start,end in zip(starts,ends))
    if located != genes:
        raise ValueError(f"Unmapped gene symbols: {genes-located}")
    return windows


def process_chrom(args, chrom, exons, genes):
    targets = args.out / (chrom + ".bed")
    merged = []
    for start,end,_ in sorted(exons):
        if merged and start <= merged[-1][1]+500:
            merged[-1][1] = max(merged[-1][1],end)
        else:
            merged.append([start,end])
    targets.write_text("".join(f"{chrom}\t{s}\t{e}\n" for s,e in merged))
    url = VCF.format(chrom)
    header = subprocess.check_output([args.tabix,"-H",url],text=True,cwd=args.out)
    vep_header = next(line for line in header.splitlines() if line.startswith("##INFO=<ID=vep,"))
    fields = vep_header.split("Format: ")[1].split('"')[0].split("|")
    if not {"Consequence","SYMBOL","PolyPhen","SIFT","LoF"} <= set(fields):
        raise ValueError(vep_header)
    rows = {}
    with subprocess.Popen([args.tabix,"-R",str(targets.resolve()),url],cwd=args.out,stdout=subprocess.PIPE,text=True) as process:
        for line in process.stdout:
            c,pos,rs,ref,alt,qual,filt,inf = line.rstrip().split("\t")[:8]
            if "," in alt or filt != "PASS":
                continue
            value = next((v[4:] for v in inf.split(";") if v.startswith("vep=")),None)
            # LOFTEE auxiliary values may contain commas inside one transcript.
            for item in re.split(r",(?=[^,|]*\|[a-z_&0-9]+\|(?:HIGH|MODERATE|LOW|MODIFIER)\|)",value or ""):
                if item in {"","."}:
                    continue
                v = dict(zip(fields,item.split("|")))
                gene = v["SYMBOL"]
                cat = classify(v) if gene in genes else 0
                if not cat:
                    continue
                key = (c,int(pos),ref,alt,gene)
                previous = rows.get(key)
                if previous is None or cat>previous[0]:
                    rows[key] = (cat,v["Consequence"],v["SIFT"],v["PolyPhen"],v["LoF"],v["Feature"])
        if process.wait():
            raise RuntimeError("tabix failed for "+chrom)
    return chrom,rows


def main(args):
    args.out.mkdir(parents=True,exist_ok=True)
    genes = {r["gene"] for r in csv.DictReader(args.figure.open(),delimiter="\t")}
    windows = regions(genes,args.gencode)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        pending = [pool.submit(process_chrom,args,chrom,exons,genes) for chrom,exons in windows.items()]
        data = dict(f.result() for f in pending)
    with (args.out/"gnomad-annotations.tsv").open("w") as out:
        w=csv.writer(out,delimiter="\t",lineterminator="\n")
        w.writerow(["chrom","pos","genomic_ref","genomic_alt","gene","anno","consequence","SIFT","PolyPhen","LoF","transcript"])
        for c in sorted(data,key=lambda c:int(c[3:])):
            for k,v in sorted(data[c].items()):
                w.writerow([*k,*v])
    print(json.dumps({"genes":len(genes),"allele_gene_annotations":sum(map(len,data.values())),"assembly":"GRCh38","gnomAD_genomes":VERSION,"GENCODE_v35":GENCODE,"GENCODE_sha256":hashlib.sha256(args.gencode.read_bytes()).hexdigest()}))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["figure","gencode","out"]: p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--tabix",default="tabix")
    p.add_argument("--workers",type=int,default=4)
    main(p.parse_args())
