"""Recover a measured high-coverage genotyping panel for IBDseq r1206 validation."""
from pathlib import Path
import gzip, hashlib, itertools, json, subprocess, sys, urllib.request

VCF = "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr22.recalibrated_variants.vcf.gz"
PED = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt"
REGION = "chr22:20000001-20250000"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def main(root):
    out=root/"panel"
    out.mkdir()
    ped=out/"pedigree.txt"
    ped.write_bytes(urllib.request.urlopen(PED,timeout=60).read())
    rows=[s.split() for s in ped.read_text().splitlines()[1:]]
    ids={r[0] for r in rows}
    trios=sorted((c,f,m) for c,f,m,s in rows if f in ids and m in ids)
    named=[next(t for t in trios if t[0]==c) for c in ("NA12878","NA19240")]
    chosen=[]; used=set()
    for trio in itertools.chain(named,(trios[i*(len(trios)-1)//19] for i in range(20))):
        if not used.intersection(trio):
            chosen.append(trio);used.update(trio)
    assert len(chosen)>=19
    ids=list(itertools.chain.from_iterable(chosen))
    (out/"samples.txt").write_text("\n".join(ids)+"\n")
    (out/"selected-pedigrees.tsv").write_text("child\tfather\tmother\n"+"".join("\t".join(t)+"\n" for t in chosen))
    tmp=out/"subset.vcf.gz"
    subprocess.run(["bcftools","view","--no-version","-S",out/"samples.txt","-r",REGION,"-Oz","-o",tmp,VCF],cwd=out,check=True)
    panel=out/"measured.vcf.gz";gt=out/"genotypes.vcf.gz"
    subprocess.run(["bcftools","annotate","--no-version","-x","INFO,^FORMAT/GT,FORMAT/GQ","-Oz","-o",panel,tmp],check=True)
    subprocess.run(["bcftools","annotate","--no-version","-x","FORMAT/GQ","-Oz","-o",gt,panel],check=True)
    assert subprocess.check_output(["bcftools","query","-l",panel],text=True).splitlines()==ids
    counts=dict(records=0,multiallelic_sites=0,carried_multiallelic_sites=0,genotypes=0,missing_or_partial=0,called_GQ_below_20=0)
    with gzip.open(panel,"rt") as f:
        for l in f:
            if l.startswith("#"):continue
            a=l.rstrip().split("\t");fmt=a[8].split(":");gi=fmt.index("GT");qi=fmt.index("GQ")
            assert a[0]=="chr22" and 20000001<=int(a[1])<=20250000
            counts["records"]+=1;counts["genotypes"]+=len(a)-9
            carried=set()
            for c in a[9:]:
                x=c.split(":");g=x[gi].replace("|","/").split("/")
                assert len(g)==2
                if "." in g:counts["missing_or_partial"]+=1
                else:
                    carried.update(g)
                    if len(x)>qi and x[qi]!="." and float(x[qi])<20:counts["called_GQ_below_20"]+=1
            counts["multiallelic_sites"]+=int("," in a[4])
            counts["carried_multiallelic_sites"]+=int(len(carried)>=3)
    assert counts["carried_multiallelic_sites"]>0 and counts["called_GQ_below_20"]>0
    with urllib.request.urlopen(urllib.request.Request(VCF,method="HEAD")) as r:
        source={k:r.headers[k] for k in ("Content-Length","Last-Modified","ETag")}
    summary=dict(vcf_url=VCF,pedigree_url=PED,source_metadata=source,region=REGION,build="GRCh38",upstream_samples=3202,
                 selected_trios=len(chosen),selected_samples=len(ids),counts=counts,panel_sha256=sha(panel),genotypes_only_sha256=sha(gt),
                 pedigree_sha256=sha(ped),selected_pedigrees_sha256=sha(out/"selected-pedigrees.tsv"),
                 bcftools=subprocess.check_output(["bcftools","--version"],text=True).splitlines()[0])
    (out/"metadata.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(counts))


if __name__=="__main__":
    main(Path(sys.argv[1]).resolve())
