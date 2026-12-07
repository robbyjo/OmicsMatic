"""Harmonize actual public MVP mean lipid GWAS to GRCh38 gnomAD coding alleles."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from decimal import Decimal
import gzip
import hashlib
import json
import math
from pathlib import Path


TRAITS = {"Cholesterol":"TotChol","HDL":"HDLC","LDL":"LDLC","Triglycerides":"Trig"}
CUTOFF = Decimal("0.001")
ZERO = Decimal(0)
ONE = Decimal(1)
REGION_FIELDS = ["gene","id","anno","beta","se","maf","source_snp","source_ref","source_alt","source_ea","source_af","source_beta","n","imputation_r2","flipped"]


def process(figure,annotation,mvp,out,trait):
    targets = {r["gene"] for r in csv.DictReader(figure.open(),delimiter="\t") if r["trait"] == trait}
    annot = defaultdict(list)
    with annotation.open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            if r["gene"] in targets:
                annot[(r["chrom"][3:],r["pos"])].append(r)
    tallies = Counter()
    collected = defaultdict(list)
    seen = set()
    gwas = mvp / (TRAITS[trait]+".tsv.gz")
    with gzip.open(gwas,"rt") as fin:
        header = fin.readline().strip().split("\t")
        if header[:12] != ["SNP_ID","chrom","pos","ref","alt","ea","af","num_samples","beta","sebeta","pval","r2"]:
            raise ValueError("Unexpected MVP columns")
        for line in fin:
            tallies["GWAS_rows"] += 1
            fields = line.split("\t",3)
            matches = annot.get((fields[1],fields[2]))
            if not matches:
                continue
            tallies["rows_at_classified_position"] += 1
            snp,chrom,pos,a1,a2,ea,af,n,beta,se,pval,r2 = line.split("\t")[:12]
            if ea not in {a1,a2} or a1==a2:
                raise ValueError("Invalid effect allele "+snp)
            for v in matches:
                ref,alt = v["genomic_ref"],v["genomic_alt"]
                if {a1,a2}!={ref,alt}:
                    tallies["allele_gene_pairs_different_alleles"] += 1
                    continue
                tallies["matched_allele_gene_pairs"] += 1
                flipped = ea==ref
                alt_af = ONE-Decimal(af) if flipped else Decimal(af)
                if not ZERO < alt_af <= CUTOFF:
                    tallies["allele_gene_pairs_outside_annotated_alt_frequency"] += 1
                    continue
                if not math.isfinite(float(beta)) or not math.isfinite(float(se)) or float(se)<=0:
                    tallies["invalid_effect_or_se"] += 1
                    continue
                key = (v["gene"],chrom,pos,ref,alt)
                if key in seen:
                    raise ValueError(f"Repeated original variant-gene pair {key}")
                seen.add(key)
                tallies["accepted_allele_gene_pairs"] += 1
                tallies["accepted_effect_on_genomic_reference" if flipped else "accepted_effect_on_genomic_alternate"] += 1
                tallies["accepted_same_allele_strings_swapped_in_source"] += int(a1==alt)
                row=[v["gene"],f"chr{chrom}:{pos}:{ref}:{alt}",v["anno"],str(-Decimal(beta)) if flipped else beta,se,str(alt_af),snp,a1,a2,ea,af,beta,n,r2,int(flipped)]
                collected[v["gene"]].append(row)
    out.mkdir(parents=True,exist_ok=True)
    runs=[]
    with (out/(trait+"-source.tsv")).open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n"); w.writerow(REGION_FIELDS)
        for g in sorted(targets):
            data=sorted(collected[g],key=lambda row:(int(row[1].split(":")[1]),row[1]))
            w.writerows(data)
            bycat=Counter(int(r[2]) for r in data)
            record=dict(trait=trait,gene=g,variants=len(data),annotations=dict(sorted(bycat.items())),
                        status="testable" if len(data)>=3 else "fewer_than_3_variants")
            if len(data)>=3:
                dest=out/"inputs"/trait/g
                dest.mkdir(parents=True,exist_ok=True)
                with (dest/"sumstats.tsv").open("w") as temp:
                    writer=csv.writer(temp,delimiter="\t",lineterminator="\n")
                    writer.writerow(["id","anno","beta","se","maf"])
                    writer.writerows(r[1:6] for r in data)
                with (dest/"ld.tsv").open("w") as temp:
                    writer=csv.writer(temp,delimiter="\t",lineterminator="\n")
                    ids=[r[1] for r in data]
                    writer.writerow(["id",*ids])
                    for i,id_ in enumerate(ids):writer.writerow([id_,*[int(i==j) for j in range(len(ids))]])
            runs.append(record)
    return dict(trait=trait,checksum=hashlib.file_digest(gwas.open("rb"),"sha256").hexdigest(),bytes=gwas.stat().st_size,filter_counts=dict(tallies),studies=runs)


def main(a):
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        jobs=[pool.submit(process,a.figure,a.annotation,a.mvp,a.out,t) for t in TRAITS]
        result=[j.result() for j in jobs]
    (a.out/"preparation.json").write_text(json.dumps(result,indent=2)+"\n")
    print([(r["trait"],len(r["studies"]),sum(row["status"]=="testable" for row in r["studies"])) for r in result])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["figure","annotation","mvp","out"]:p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--workers",type=int,default=4)
    main(p.parse_args())
