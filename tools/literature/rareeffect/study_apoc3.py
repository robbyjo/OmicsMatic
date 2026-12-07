"""Prepare and independently score a public high-coverage APOC3 expression-independent genotype panel."""
import argparse
import csv
from collections import Counter
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import re
import statistics
import subprocess
import urllib.request
import zipfile

REGION="chr11:116827019-116835254"
VCF="APOC3.GRCh38.3202.vcf.gz"
UPSTREAM="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr11.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
VEP="https://rest.ensembl.org/vep/human/region?canonical=1"
GROUPS=["lof","missense","synonymous"]
FALLBACK={"lof":"lof_UR","missense":"mis_UR","synonymous":"syn_UR"}
TR="ENST00000227667"
LOF={"stop_gained","frameshift_variant","splice_acceptor_variant","splice_donor_variant"}


def download(url,file):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"Accept":"application/json"}),timeout=120) as r:
        file.write_bytes(r.read())


def genotypes(path):
    samples=None
    records=[]
    with gzip.open(path,"rt") as src:
        for line in src:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples=line.rstrip().split("\t")[9:]
                continue
            c,pos,id_,ref,alt,qual,fil,info,fmt,*calls=line.rstrip().split("\t")
            assert c=="chr11" and len(calls)==len(samples) and "," not in alt
            if not re.fullmatch("[ACGT]+",ref+alt): continue
            assert fmt.split(":")[0]=="GT"
            marker=":".join(["11",pos,ref,alt])
            gt=[g.split(":")[0] for g in calls]
            assert all(re.fullmatch(r"[01][|/][01]",g) for g in gt)
            records.append((marker,gt))
    assert len(samples)==len(set(samples))==3202 and len(records)==296
    return samples,records


def prepare(root):
    work=root/"apoc3"
    work.mkdir(exist_ok=True)
    if not (work/VCF).exists():
        subprocess.run(["bcftools","view","--no-version","-r",REGION,"-Oz","-o",VCF,UPSTREAM],cwd=work,check=True)
    samples,records=genotypes(work/VCF)
    for name,url in [("apoc3-gene.json","https://rest.ensembl.org/lookup/symbol/homo_sapiens/APOC3?expand=1;content-type=application/json"),
                     ("apoc3-ensembl-releases.json","https://rest.ensembl.org/info/data?species=homo_sapiens;content-type=application/json")]:
        if not (work/name).exists():download(url,work/name)
    gene=json.loads((work/"apoc3-gene.json").read_bytes())
    releases=json.loads((work/"apoc3-ensembl-releases.json").read_bytes())
    assert gene["assembly_name"]=="GRCh38" and gene["canonical_transcript"]==TR+".8" and 116 in releases["releases"]
    calls={}
    for b in range(0,len(records),100):
        path=work/f"apoc3-vep-{b:03}.json"
        if not path.exists():
            entries=[]
            for marker,_ in records[b:b+100]:
                chrom,pos,ref,alt=marker.split(":")
                entries.append(f"{chrom} {pos} {marker} {ref} {alt} . . .")
            req=urllib.request.Request(VEP,data=json.dumps({"variants":entries}).encode(),
                                       headers={"Content-Type":"application/json","Accept":"application/json"})
            with urllib.request.urlopen(req,timeout=120) as response:
                path.write_bytes(response.read())
        for row in json.loads(path.read_bytes()):
            marker=row["id"]
            assert marker not in calls and row["assembly_name"]=="GRCh38"
            tx=[a for a in row.get("transcript_consequences",[]) if a["transcript_id"]==TR and a["gene_id"]=="ENSG00000110245"]
            assert len(tx)<=1
            terms=set(tx[0]["consequence_terms"]) if tx else set()
            kind="lof" if terms&LOF else "missense" if "missense_variant" in terms else "synonymous" if "synonymous_variant" in terms else None
            calls[marker]=(kind,sorted(terms))
    assert calls.keys()=={k for k,_ in records}
    with zipfile.ZipFile(root/"RareEffect_effect_size.zip") as z, z.open("RareEffect_variant_effect_continuous.txt") as f:
        effects={r["variant"]:float(r["beta"]) for r in csv.DictReader(io.TextIOWrapper(f),delimiter="\t") if r["pheno"]=="30870" and r["gene"]=="APOC3"}
    gt_rows=[]
    audit=[]
    common=[]
    scores=[[0.]*4 for k in samples]
    direct_only=[0. for k in samples]
    with (work/"study-rare.vcf").open("w") as f:
        f.write('##fileformat=VCFv4.2\n##contig=<ID=11,length=135086622>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("\t".join(["#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",*samples])+"\n")
        for marker,gt in records:
            group,terms=calls[marker]
            if group is None: continue
            dosages=[g.count("1") for g in gt]
            ac=sum(dosages);af=ac/(2*len(samples));maf=min(af,1-af)
            if maf>=0.01:
                common.append(dict(variant=marker,panel_alt_ac=ac,panel_maf=maf,consequences=terms))
                continue
            assert af<0.01 and ac>0
            c,p,ref,alt=marker.split(":")
            f.write("\t".join([c,p,marker,ref,alt,".","PASS",".","GT",*gt])+"\n")
            ref_key=marker if marker in effects else FALLBACK[group]
            weight=effects.get(ref_key,0)
            src="direct" if marker in effects else "fallback" if ref_key in effects else "zero"
            i=GROUPS.index(group)
            for j,dosage in enumerate(dosages):
                scores[j][i]+=dosage*weight
                if src=="direct":direct_only[j]+=dosage*weight
            audit.append(dict(variant=marker,annotation=group,consequences=terms,alt_ac=ac,alt_af=af,
                              weight=weight,source=src,weight_key=ref_key))
            gt_rows.append((marker,group))
    prefix=work/"apoc3"
    subprocess.run(["plink2","--vcf",str(work/"study-rare.vcf"),"--make-bed","--out",str(prefix)],check=True,
                   stdout=subprocess.DEVNULL)
    alleles={}
    for line in prefix.with_suffix(".bim").read_text().splitlines():
        _,marker,_,pos,a1,a2=line.split()
        _,p,ref,alt=marker.split(":")
        assert pos==p and a1==alt and a2==ref
        alleles[marker]=True
    assert set(alleles)=={v for v,_ in gt_rows}
    (work/"groups.txt").write_text("APOC3 var "+" ".join(v for v,_ in gt_rows)+"\nAPOC3 anno "+" ".join(k for _,k in gt_rows)+"\n")
    with (work/"MarkerID-BETA.tsv").open("w") as f:
        f.write("MarkerID\tBETA\n")
        for k,v in effects.items():f.write(f"{k}\t{v:.17g}\n")
    with (work/"independent-scores.tsv").open("w") as f:
        f.write("IID\tPRS_lof\tPRS_mis\tPRS_syn\tPRS\n")
        for sample,s in zip(samples,scores):
            s[3]=sum(s[:3])
            f.write("\t".join([sample,*[format(v,".17g") for v in s]])+"\n")
    result=dict(scope="Public 1000 Genomes/NYGC GRCh38 genotypes. This is an external genotype-times-weight comparison. No serum triglyceride phenotypes were available.",
                gene="APOC3",pheno="30870",genotype_source=UPSTREAM,region=REGION,samples=len(samples),
                regional_biallelic_alleles=len(records),ensembl_release=116,transcript=gene["canonical_transcript"],
                included= audit,excluded_maf_above_1_percent=common,measured_nonzero_score=sum(s[3]!=0 for s in scores),
                direct_only_nonzero=sum(v!=0 for v in direct_only),changed_by_class_fallback=sum(s[3]!=v for s,v in zip(scores,direct_only)),
                range_all=[min(s[3] for s in scores),max(s[3] for s in scores)],
                interpretation="The Zenodo table lacks an explicit effect-allele field. Direct estimates are interpreted per ALT, consistent with the archived source output. All scored ALT alleles were minor in this panel. Novel alleles inherit their class's published collapsed coefficient; changing the direction convention for all direct coefficients reverses their direct component.")
    (root/"STUDY-APOC3.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    prepare(p.parse_args().root.resolve())
