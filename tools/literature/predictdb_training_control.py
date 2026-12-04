"""Prepare a matched 445-donor chromosome 18 training control from public tensorQTL inputs."""
import csv
import gzip
import json
import subprocess
from pathlib import Path

BFILE = "GEUVADIS.445_samples.GRCh38.20170504.maf01.filtered.nodup.chr18"
GENES = {"ENSG00000101557.14": ("USP14", 158383), "ENSG00000079134.11": ("THOC1", 268050)}

def write(path, header, rows):
    with Path(path).open("w", newline="") as out:
        w=csv.writer(out,delimiter="\t",lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)

def main():
    with gzip.open("GEUVADIS.445_samples.expression.bed.gz","rt") as inp:
        rows=csv.reader(inp,delimiter="\t")
        samples=next(rows)[4:]
        expr=[r for r in rows if r[3] in GENES]
    assert len(samples)==len(set(samples))==445 and len(expr)==2
    for r in expr:
        assert r[0]=="chr18" and int(r[2])==GENES[r[3]][1] and int(r[1])+1==int(r[2])
    write("expression.tsv",["gene",*samples],([r[3],*r[4:]] for r in expr))
    write("genes.tsv",["chr","gene_id","gene_name","gene_type","tss"],([18,g,n,"protein_coding",pos] for g,(n,pos) in GENES.items()))
    with open("GEUVADIS.445_samples.covariates.txt") as f:
        rows=csv.reader(f,delimiter="\t");head=next(rows)
        assert head[0]=="" and head[1:]==samples
        write("covariates.tsv",["covariate",*head[1:]],rows)
    data=json.loads(Path("dbsnp150-chr18.json").read_text())["snp150Common"]
    anno={}
    for r in data:
        if r["strand"]!="+" or r["class"]!="single" or r["chromEnd"]!=r["chromStart"]+1:continue
        observed=r["observed"].split("/")
        if len(observed)!=2 or r["refUCSC"] not in observed:continue
        alt=next((a for a in observed if a!=r["refUCSC"]),None)
        if alt and {alt,r["refUCSC"]}<={"A","C","G","T"}:
            anno.setdefault((r["chromEnd"],r["refUCSC"],alt),set()).add(r["name"])
    with open(BFILE+".pvar") as f:
        candidates=[]
        for r in csv.DictReader((l for l in f if not l.startswith("##")),delimiter="\t"):
            ids=anno.get((int(r["POS"]),r["REF"],r["ALT"]),set())
            if len(ids)==1:candidates.append((r,next(iter(ids))))
    # Thin by source order for a reproducible validation panel. Retain palindromes for upstream filtering.
    selected=candidates[::16]
    Path("variant-list.txt").write_text("".join(r["ID"]+"\n" for r,_ in selected))
    Path("alt-alleles.tsv").write_text("".join(r["ID"]+"\t"+r["ALT"]+"\n" for r,_ in selected))
    subprocess.run(["plink2","--pfile",BFILE,"--extract","variant-list.txt","--export","A-transpose",
                    "--export-allele","alt-alleles.tsv","--out","panel"],check=True)
    chosen={r["ID"]:(r,rs) for r,rs in selected}
    with open("panel.traw") as inp:
        rows=csv.reader(inp,delimiter="\t");header=next(rows)
        assert [s.removeprefix("0_") for s in header[6:]]==samples
        geno=[];ann=[]
        for r in rows:
            v,rs=chosen[r[1]]
            assert r[4:6]==[v["ALT"],v["REF"]]
            if "NA" in r[6:]:continue
            geno.append([r[1],*r[6:]])
            ann.append([18,v["POS"],v["ID"],rs,v["REF"],v["ALT"]])
    write("variants.tsv",["chr","pos","varID","rsid_dbSNP150","ref_vcf","alt_vcf"],ann)
    write("genotypes.tsv",["varID",*samples],geno)
    print("DONORS",len(samples),"COMPLETE VARIANTS",len(geno),"GENES",len(expr))

if __name__=="__main__":
    main()
