"""Run independent BAM-free BCFtools study controls against a public phased chromosome panel."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess as sp

VERSIONS = ("1.9","1.10","1.11","1.12","1.14","1.15.1","1.16","1.20","1.21")
REGION = "22:20000001-21500000"
SAMPLES = ["HG00096","HG00097","HG00099","HG00100"]


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def fasta(path):
    return "".join(line.strip() for line in path.read_text().splitlines() if not line.startswith(">"))


def main(jar, runtime, reference, out):
    out.mkdir()
    panel=reference/"phase3.chr22.vcf.gz"
    ref=reference/"chr22-region.fa"
    metrics={}
    def binary(v):
        return str(runtime/v/"bin/bcftools")
    def original(v,*args):
        return sp.check_output([binary(v),*map(str,args)],stderr=sp.PIPE).decode()
    def cli(name,v,method,args,status=0):
        folder=out/name
        cmd=["java","-jar",str(jar),"bcftools-study","--version",v,"--method",method,
             "--executable",binary(v),"--out",str(folder),"--no-config",*map(str,args)]
        proc=sp.run(cmd,capture_output=True,text=True)
        (out/(name+".log")).write_text(proc.stdout+proc.stderr)
        if proc.returncode!=status:
            raise ValueError(name+" exit "+str(proc.returncode)+": "+proc.stderr[-1200:])
        if status:
            assert (folder/"WARNINGS.md").is_file() and "result_admitted: false" in (folder/"manifest.yaml").read_text()
        return folder
    # Use real sample genotypes at unique biallelic SNVs. Stagger coverage to exercise union and intersection.
    with gzip.open(panel,"rt") as stream:
        headers=[];records=[];positions=set()
        for line in stream:
            if line.startswith("##"):headers.append(line);continue
            if line.startswith("#"):continue
            f=line.rstrip().split("\t");pos=int(f[1])
            if len(f[3])!=1 or len(f[4])!=1 or f[4] not in "ACGT" or pos in positions:continue
            positions.add(pos);records.append(f)
            if len(records)==400:break
    vcfs=[];keys=[]
    for i in range(2):
        vcf=out/f"cohort-{i}.vcf";vcfs.append(vcf)
        keep={r[1]:r for j,r in enumerate(records) if j%3!=i};keys.append(keep)
        with vcf.open("w") as w:
            w.writelines(headers)
            w.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+"\t".join(SAMPLES[i*2:i*2+2])+"\n")
            for r in keep.values():w.write("\t".join(r[:9]+r[9+i*2:11+i*2])+"\n")
    manifest=out/"cohorts.txt";manifest.write_text("\n".join(str(f) for f in vcfs)+"\n")
    for v,kind in (("1.9","union"),("1.20","union"),("1.9","exact-shared")):
        folder=cli("merge-"+v+"-"+kind,v,"merge",["--inputs",manifest,"--sites",kind])
        text=original(v,"query","-f","%POS[\\t%GT]\\n",folder/"variants.vcf.gz")
        got={f[0]:f[1:] for f in (line.split("\t") for line in text.splitlines())}
        expected=keys[0].keys()|keys[1].keys() if kind=="union" else keys[0].keys()&keys[1].keys()
        assert got.keys()==expected
        for pos,values in got.items():
            for i,g in enumerate(values):
                if pos in keys[i//2]:assert g==keys[i//2][pos][9+i].split(":")[0],(v,kind,pos,i)
                else:assert g in (".","./.",".|.")
        metrics[folder.name]=dict(variants=len(got),samples=4,genotypes_checked=4*len(got))
    # Independently apply all phased SNP substitutions in the requested reference interval.
    for v,hap in (("1.12",1),("1.21",2)):
        flags=["--input",panel,"--reference",ref,"--sample",SAMPLES[0],"--haplotype",hap,"--region",REGION,"--snps-only","true"]
        folder=cli("consensus-"+v,v,"consensus",flags)
        bases=list(fasta(ref));changes=0
        with gzip.open(panel,"rt") as stream:
            for line in stream:
                if line.startswith("#"):continue
                f=line.rstrip().split("\t");pos=int(f[1]);alleles=[f[3]]+f[4].split(",")
                if not 20000001<=pos<=21500000 or any(len(a)!=1 or a not in "ACGT" for a in alleles):continue
                gt=f[9].split(":")[0].replace("/","|").split("|")[hap-1]
                if gt=="." or gt=="0":continue
                assert bases[pos-20000001]==alleles[0]
                bases[pos-20000001]=alleles[int(gt)];changes+=1
        assert fasta(folder/"haplotype.fa")=="".join(bases)
        metrics[folder.name]=dict(bases=len(bases),substitutions=changes,sequence_exact=True)
    vcf=out/"controls.vcf"
    header=("##fileformat=VCFv4.2\n##contig=<ID=1,length=40>\n"
            '##INFO=<ID=R2,Number=1,Type=Float,Description="imputation">\n'
            '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations. Format: Allele|Consequence|Gene|Feature|BIOTYPE">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n")
    data=[
        ("1",2,".","A","C","60","PASS","R2=0.3;CSQ=C|missense_variant|G|T1|protein_coding,C|synonymous_variant|G|T2|protein_coding","GT:PL","0|1:90,0,90","1|1:90,90,0"),
        ("1",3,".","A","T","60","PASS","R2=0.8;CSQ=T|missense_variant|G|T2|protein_coding,T|missense_variant|H|T3|protein_coding","GT:PL","0|0:0,90,90","1|1:90,90,0"),
        ("1",4,".","A","G","60","PASS","R2=0.8005","GT:PL","1|0:90,0,90","1|1:90,90,0"),
        ("1",5,".","A","C,G","60","PASS","R2=0.99","GT:PL","1|2:99,99,99,99,0,99","0|0:0,99,99,99,99,99"),
        ("1",10,".","AA","A","60","PASS",".","GT:PL","0|1:90,0,90","1|1:90,90,0")]
    vcf.write_text(header+"".join("\t".join(map(str,r))+"\n" for r in data))
    for v,minr,want in (("1.11","0.8",["4"]),("1.15.1","0.3",["3","4"]),("1.16","0.3",["3","4"])):
        folder=cli("filter-"+v,v,"filter",["--input",vcf,"--biallelic","true","--snps-only","true","--r2-tag","R2","--min-r2",minr,"--id-format","%CHROM:%POS:%REF:%FIRST_ALT"])
        obs=original(v,"query","-f","%POS\\t%ID\\n",folder/"variants.vcf.gz").splitlines()
        assert [line.split("\t")[0] for line in obs]==want
        assert all(line.split("\t")[1]=="1:"+line.split("\t")[0]+":A:"+("G" if line.startswith("4") else "T") for line in obs)
        metrics[folder.name]=dict(retained_positions=want,ids_exact=True)
    refsmall=out/"ref.fa";refsmall.write_text(">1\n"+"A"*40+"\n");sp.run(["samtools","faidx",str(refsmall)],check=True)
    for v in ("1.10","1.14"):
        folder=cli("normalize-"+v,v,"normalize",["--input",vcf,"--reference",refsmall])
        content=original(v,"query","-f","%POS:%REF:%ALT\\n",folder/"variants.vcf.gz").splitlines()
        assert content==["1:AA:A","2:A:C","3:A:T","4:A:G","5:A:C","5:A:G"],content
        metrics[folder.name]=dict(alleles=content)
    # Test a full indexed FASTA and a pre-extracted FASTA through the same region entry point.
    regional=cli("indexed-region","1.21","consensus",["--input",vcf,"--reference",refsmall,
                 "--sample","A","--haplotype",2,"--region","1:2-4","--snps-only","true"])
    assert fasta(regional/"haplotype.fa")=="CAA"
    reverse=cli("negative-strand","1.21","consensus",["--input",panel,"--reference",ref,"--sample",SAMPLES[0],
                 "--haplotype","2","--region",REGION,"--strand","-","--snps-only","true"])
    forward=fasta(out/"consensus-1.21"/"haplotype.fa")
    assert fasta(reverse/"haplotype.fa")==forward.translate(str.maketrans("ACGTN","TGCAN"))[::-1]
    metrics["negative-strand"]=dict(bases=len(forward),reverse_complement_exact=True)
    indel=out/"indel.vcf"
    indel.write_text(header+"1\t5\t.\tA\tATG\t60\tPASS\t.\tGT\t0|1\t0|0\n"+
                     "1\t10\t.\tAAA\tA\t60\tPASS\t.\tGT\t1|0\t0|0\n")
    for v,hap,want in (("1.12",1,"A"*38),("1.21",2,"A"*5+"TG"+"A"*35)):
        folder=cli("phased-indel-"+v,v,"consensus",["--input",indel,"--reference",refsmall,"--sample","A","--haplotype",hap])
        assert fasta(folder/"haplotype.fa")==want
        metrics[folder.name]=dict(bases=len(want),known_sequence_exact=True)
    bed=out/"sites.bed";bed.write_text("1\t2\t4\n")
    limited=cli("gene-interval","1.15.1","filter",["--input",vcf,"--snps-only","true","--regions",bed])
    assert original("1.15.1","query","-f","%POS\\n",limited/"variants.vcf.gz").splitlines()==["3","4"]
    metrics["gene-interval"]=dict(retained_positions=[3,4])
    # Preserve tetraploid genotype tokens for a two-sample wheat-like merge control.
    poly=[]
    for i,(sample,gt) in enumerate((("W1","0/1/1/1"),("W2","1/1/0/0"))):
        f=out/("poly"+str(i)+".vcf")
        f.write_text(header.replace("\tA\tB\n","\t"+sample+"\n")+"1\t2\t.\tA\tC\t60\tPASS\t.\tGT\t"+gt+"\n")
        poly.append(f)
    plist=out/"poly.txt";plist.write_text("\n".join(map(str,poly))+"\n")
    tet=cli("tetraploid","1.20","merge",["--inputs",plist])
    assert original("1.20","query","-f","[%GT\\t]\\n",tet/"variants.vcf.gz").strip()=="0/1/1/1\t1/1/0/0"
    metrics["tetraploid"]=dict(samples=2,ploidy=4,source_genotypes_exact=True)
    for v,source,opts,origopts in (("1.11",panel,["--gt-phred","30","--af-tag","AF"],["-G","30","--AF-tag","AF"]),
                                   ("1.14",vcf,["--threads","1","--default-af","0.4"],["--threads","1","--AF-dflt","0.4"])):
        folder=cli("roh-"+v,v,"roh",["--input",source,"--min-bp","0","--min-quality","20",*opts])
        direct=original(v,"roh","-O","sr",*origopts,source)
        records=[line for line in direct.splitlines() if not line.startswith("#")]
        assert records==[line for line in (folder/"roh.txt").read_text().splitlines() if not line.startswith("#")]
        selected=[line[3:] for line in records if line.startswith("RG\t") and float(line.split("\t")[7])>=20]
        assert selected==(folder/"regions.tsv").read_text().splitlines()[1:]
        for r in rows(folder/"roh-summary.tsv"):
            group=[line.split("\t") for line in selected if line.split("\t")[0]==r["sample"]]
            count=sum(line.startswith("ST\t"+r["sample"]+"\t") for line in records)
            assert int(r["state_sites"])==count
            if count:assert int(r["total_bp"])==sum(int(g[4]) for g in group) and int(r["regions"])==len(group)
        metrics[folder.name]=dict(state_rows=sum(r.startswith("ST\t") for r in records),regions_selected=len(selected),direct_records_exact=True)
    lookup=out/"transcripts.tsv"
    lookup.write_text("gene\ttranscript\tpriority\nG\tT1\tMANE_SELECT\nG\tT2\tGENCODE_CANONICAL\nH\tT3\tGENCODE_CANONICAL\n")
    folder=cli("split-vep","1.21","split-vep",["--input",vcf,"--transcripts",lookup])
    selected=rows(folder/"selected-transcripts.tsv")
    assert [(x["pos"],x["transcript"],x["priority"]) for x in selected]==[("2","T1","MANE_SELECT"),("3","T3","GENCODE_CANONICAL")]
    metrics["split-vep"]=dict(input_consequences=4,selected=2,gene_level_priority_exact=True)
    dup=out/"duplicate.txt";dup.write_text(str(vcfs[0])+"\n"+str(vcfs[0])+"\n")
    cli("duplicate","1.9","merge",["--inputs",dup],2)
    unphased=out/"unphased.vcf";unphased.write_text(vcf.read_text().replace("0|1:90","0/1:90"))
    cli("unphased","1.21","consensus",["--input",unphased,"--reference",refsmall,"--sample","A","--haplotype","1"],2)
    panel_records=int(original("1.21","index","-n",panel).strip())
    assert panel_records==38083
    result=dict(operations=metrics,raw_panel_records=panel_records,jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),
                controls={"repeated_cohort":2,"unphased_heterozygote":2})
    (out/"qualification.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(metrics,indent=2))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for n in ("jar","runtime","reference","out"):cli.add_argument(n,type=Path)
    args=cli.parse_args()
    main(*(p.resolve() for p in (args.jar,args.runtime,args.reference,args.out)))
