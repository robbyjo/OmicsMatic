"""Create an independent human LDLR expression benchmark from released GEUVADIS and 1000 Genomes data."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def write(path,head,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(head)
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--references",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    o = p.parse_args()
    r = o.references
    with gzip.open(r/"expression.gz","rt") as f:
        t = csv.reader(f,delimiter="\t")
        samples = next(t)[4:]
        matched = [row for row in t if row[0].split(".")[0]=="ENSG00000130164"]
    assert len(samples)==len(set(samples))==462 and len(matched)==1
    expression = dict(zip(samples,matched[0][4:]))
    with (r/"samples.panel").open() as f:
        metadata={x["sample"]:x for x in csv.DictReader(f,delimiter="\t")}
    vep=json.loads((r/"vep-full-ldlr.json").read_bytes())
    classes={}
    class_map=Counter()
    for v in vep:
        a = v["allele_string"].split("/")
        key = (v["seq_region_name"],int(v["start"]),*a)
        canonical=[t for t in v.get("transcript_consequences",[]) if t.get("canonical") and t.get("gene_id")=="ENSG00000130164"]
        assert len(canonical)<=1
        if not canonical:
            continue
        c=canonical[0]
        terms=c["consequence_terms"]
        pred=c.get("polyphen_prediction")
        if any(t in terms for t in ("stop_gained","splice_acceptor_variant","splice_donor_variant","frameshift_variant")):
            category=3
        elif "missense_variant" in terms and pred in ("possibly_damaging","probably_damaging"):
            category=2
        elif "missense_variant" in terms and pred=="benign":
            category=1
        else:
            continue
        classes[key]=(category,c["transcript_id"],pred or "NA",";".join(terms))
        class_map[category]+=1
    variants=[]
    genotypes=[]
    annotation=[]
    with gzip.open(r/"LDLR.b37.1kg.vcf.gz","rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            x=line.rstrip("\n").split("\t")
            if x[0]=="#CHROM":
                keep=[j for j,s in enumerate(x[9:]) if s in expression and s in metadata]
                names=[x[j+9] for j in keep]
                continue
            key=(x[0],int(x[1]),x[3],x[4])
            if key not in classes:
                continue
            alleles=[x[j+9].split(":")[0].replace("|","/").split("/") for j in keep]
            if any("." in a for a in alleles):
                continue
            dose=[sum(map(int,a)) for a in alleles]
            mac=sum(dose)
            # The VEP request contains every observed biallelic SNP passing this prespecified cohort-frequency cutoff.
            if not 0<mac/(2*len(dose))<=0.05:
                continue
            k=f"{key[0]}:{key[1]}:{key[2]}:{key[3]}"
            variants.append(k)
            category,transcript,pred,terms=classes[key]
            annotation.append((k,category,mac,transcript,pred,terms))
            genotypes.append(dose)
    assert len(names)==len(set(names))==445 and len(variants)==len(set(variants))>1
    o.work.mkdir(parents=True,exist_ok=False)
    write(o.work/"annotations.tsv",["id","anno"],[r[:2] for r in annotation])
    write(o.work/"variant-audit.tsv",["id","anno","mac","transcript","polyphen","consequence"],annotation)
    write(o.work/"genotypes.tsv",["id"]+variants,[[s]+list(v) for s,v in zip(names,zip(*genotypes))])
    write(o.work/"phenotypes.tsv",["id","pheno"],[[s,expression[s]] for s in names])
    populations=sorted({metadata[s]["pop"] for s in names})
    # Explicit intercept gives both historical releases the same covariate column space.
    write(o.work/"covariates.tsv",["id","intercept","male"]+populations[1:],
          [[s,1,int(metadata[s]["gender"]=="male")]+[int(metadata[s]["pop"]==p) for p in populations[1:]] for s in names])
    summary=dict(status="PASS",expression_target=matched[0][0],participants=len(names),expression_release_samples=len(samples),
                 observed_rare_snps_submitted_for_vep=len(vep),population_counts=dict(Counter(metadata[s]["pop"] for s in names)),variants=len(variants),
                 variant_counts_by_category=dict(Counter(a[1] for a in annotation)),predictor_columns=["intercept","male"]+populations[1:],
                 variants_with_observed_effect_alleles=[dict(id=a[0],category=a[1],mac=a[2],transcript=a[3],polyphen=a[4],consequence=a[5]) for a in annotation],
                 source_sha256={name:digest(r/name) for name in ("expression.gz","LDLR.b37.1kg.vcf.gz","samples.panel","vep-full-ldlr.json","vep-full-request.json")})
    (o.work/"summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
