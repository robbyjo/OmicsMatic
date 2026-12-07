"""Prepare the GEUVADIS LDLR expression locus with signed LD from the same donors and dosage alleles."""
import argparse,csv,gzip,hashlib,io,json,os,subprocess,tarfile
from pathlib import Path
import numpy as np
from scipy import stats
p=argparse.ArgumentParser(description=__doc__)
for k in ["work","expression-archive","reference-receipt"]:p.add_argument("--"+k,required=True,type=Path)
a=p.parse_args();w=a.work.resolve();w.mkdir(parents=True,exist_ok=True)
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def emit(path,header,rows):
    with path.open("w",newline="") as f:
        out=csv.writer(f,delimiter="\t",lineterminator="\n")
        if header:out.writerow(header)
        out.writerows(rows)
ref,=[x for x in json.loads(a.reference_receipt.read_bytes())["reused_references"] if x["name"]=="LDLR.b37.1kg.vcf.gz"]
v=w/ref["name"]
if not v.exists():subprocess.run(["gcloud","--quiet","storage","cp",ref["uri"]+"#"+ref["generation"],str(v)],check=True,env={k:val for k,val in os.environ.items() if k not in ("PYTHONHOME","PYTHONPATH")})
assert sha(v)==ref["sha256"] and v.stat().st_size==ref["bytes"]
with tarfile.open(a.expression_archive,"r:gz") as archive:
    rows=list(csv.DictReader(io.TextIOWrapper(archive.extractfile("expression/samples.tsv")),delimiter="\t"))
assert len(rows)==445 and len({r["sample_id"] for r in rows})==len(rows)
cov=["male","FIN","GBR","TSI","YRI"]; X=np.array([[1]+[float(r[k]) for k in cov] for r in rows])
Y=np.array([float(r["phenotype"]) for r in rows]); Q=np.linalg.qr(X)[0];y=Y-Q@(Q.T@Y)
df=len(y)-X.shape[1]-1; alleles=[]; geno=[]; normalized=[]
with gzip.open(v,"rt") as f:
    for line in f:
        if line.startswith("##"):continue
        r=line.rstrip().split("\t")
        if r[0]=="#CHROM":
            samples=r[9:]; order=[samples.index(x["sample_id"]) for x in rows];continue
        if len(r[3])!=1 or len(r[4])!=1:continue
        calls=[r[9+i].split(":")[0] for i in order]
        if any("." in gt for gt in calls):continue
        g=np.array([sum(map(int,gt.replace("/","|").split("|"))) for gt in calls],dtype=float)
        af=g.mean()/2
        if min(af,1-af)<.05:continue
        residual=g-Q@(Q.T@g);norm=residual/np.linalg.norm(residual)
        if any(abs(old@norm)**2>=.95 for old in normalized):continue
        geno.append(g);normalized.append(norm);alleles.append([":".join((r[0],r[1],r[3],r[4])),r[0],r[1],r[4],r[3]])
G=np.array(geno).T; assert len(set(r[0] for r in alleles))==len(alleles)>=2
R=G-Q@(Q.T@G);ss=(R**2).sum(0);beta=R.T@y/ss
se=np.sqrt(((y[:,None]-R*beta)**2).sum(0)/df/ss);t=beta/se;pvalue=2*stats.t.sf(abs(t),df)
z=np.sign(t)*stats.norm.isf(pvalue/2);ld=np.corrcoef(R.T)
assert np.isfinite(z).all() and np.isfinite(ld).all()
out=w/"inputs";out.mkdir(exist_ok=True);h=["rsid","chromosome","position","allele1","allele2"]
emit(out/"ld-variants.tsv",h,alleles);emit(out/"z.tsv",h+["z"],[r+[format(s,".17g")] for r,s in zip(alleles,z)])
emit(out/"associations.tsv",h+["beta","se","t","df","p","signed_z"],[r+[format(x,".17g") for x in (beta[i],se[i],t[i],df,pvalue[i],z[i])] for i,r in enumerate(alleles)])
emit(out/"locus.z",None,[[r[0],format(s,".17g")] for r,s in zip(alleles,z)])
np.savetxt(out/"locus.ld",ld,fmt="%.17g",delimiter="\t")
emit(out/"keyed-ld.tsv",["rsid"]+[r[0] for r in alleles],[[r[0]]+[format(n,".17g") for n in x] for r,x in zip(alleles,ld)])
i=int(np.argmax(abs(z)));receipt=dict(status="PASS",dataset="Measured E-GEUV-1 lymphoblastoid cell LDLR expression and 1000 Genomes phase 3 GRCh37 genotypes.",
    samples=len(y),variants=len(z),covariates=cov,definition="All complete biallelic SNPs with MAF >=0.05. In genomic order retain each SNP with covariate-adjusted r-squared <0.95 to every retained SNP. LD correlates residualized ALT dosage. Signed Z uses the two-sided Student t P from the same regression.",
    df=df,max_abs_z=float(abs(z[i])),lead_variant=alleles[i][0],minimum_p=float(pvalue[i]),ld_min_eigenvalue=float(np.linalg.eigvalsh(ld)[0]),reference=ref,input_sha256={k.name:sha(k) for k in sorted(out.iterdir()) if k.is_file()})
(w/"ADAPTER-LOCUS.json").write_text(json.dumps(receipt,indent=2)+"\n");print({k:receipt[k] for k in ["samples","variants","df","max_abs_z","lead_variant","minimum_p"]})
