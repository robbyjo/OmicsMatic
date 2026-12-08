"""Prepare diploid GT controls and a precise P078-style reference-panel filter oracle."""
import argparse
import collections
from decimal import Decimal
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

PANEL_NAMES=("hazelton-gt","hazelton-gp99","negative-diploid")
OLD=Path.home()/".local/share/omicsmatic/study-results/ibis/P078-20261208"
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def write_json(path,value):
    with path.open("x") as f:json.dump(value,f,indent=2);f.write("\n")

def check_custody():
    rows=json.loads((OLD/"PRIVATE-MANIFEST.json").read_bytes())["objects"]
    for row in rows:
        path=OLD/row["path"]
        assert path.stat().st_size==row["bytes"] and sha(path)==row["sha256"]
    assert len(rows)==93

def header(out,samples):
    out.write("##fileformat=VCFv4.2\n##contig=<ID=3,length=198022430>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
    out.write("\t".join(["#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",*samples])+"\n")

def prepare_plink(root):
    check_custody()
    report={}
    for name in PANEL_NAMES:
        samples=[r.split()[1] for r in (OLD/(name+".fam")).read_text().splitlines()]
        assert len(samples)==len(set(samples)) and len(samples)==(5 if name=="negative-diploid" else 6)
        calls=("0/0","./.","0/1","1/1");per_row=(len(samples)+3)//4
        counter=collections.Counter();n=0;previous=0
        with (OLD/(name+".bed")).open("rb") as bed,(OLD/(name+".bim")).open() as bim,(root/(name+".vcf")).open("x") as out:
            assert bed.read(3)==bytes([108,27,1])
            header(out,samples)
            for line in bim:
                chrom,marker,cm,bp,a1,a2=line.split()
                assert chrom=="3" and int(bp)>previous and a1!=a2 and len(a1)==len(a2)==1
                previous=int(bp);v=bed.read(per_row);assert len(v)==per_row
                gt=[calls[(v[i//4]>>(2*(i%4)))&3] for i in range(len(samples))]
                counter.update(gt);n+=1
                out.write("\t".join((chrom,bp,marker,a1,a2,".",".",".","GT",*gt))+"\n")
            assert not bed.read(1)
        assert n==(81416 if name=="negative-diploid" else 77013)
        report[name]=dict(markers=n,samples=len(samples),genotype_totals=dict(counter),sha256=sha(root/(name+".vcf")))
    write_json(root/"source-panels.json",report)

def records(path):
    op=gzip.open if path.suffix==".gz" else open
    with op(path,"rt") as f:
        for line in f:
            if line.startswith("##"):continue
            yield line.rstrip("\n").split("\t")

def build_expected(root):
    source=OLD/"source-hazelton.ch3.vcf"
    reference=root/"eur-matched.vcf.gz"
    inp=records(source);names=next(inp)[9:]
    study={}
    total=0;excluded=collections.Counter()
    for r in inp:
        total+=1
        if len(r[3])!=1 or len(r[4])!=1 or r[3] not in "ACGT" or r[4] not in "ACGT" or r[3]==r[4]:
            excluded["nonbiallelic_or_non_snp"]+=1;continue
        d=dict(x.split("=",1) for x in r[7].split(";") if "=" in x)
        if d.get("AF",".")==".":excluded["missing_frequency"]+=1;continue
        if d.get("INFO",".")==".":excluded["missing_quality"]+=1;continue
        a,q=Decimal(d["AF"]),Decimal(d["INFO"])
        if min(a,1-a)<=Decimal(".01"):excluded["frequency_at_or_below_cutoff"]+=1;continue
        if q<=Decimal(".8"):excluded["quality_at_or_below_cutoff"]+=1;continue
        gt=r[8].split(":").index("GT");key=(r[0],r[1],r[3],r[4])
        assert key not in study
        study[key]=(r[2],[v.split(":")[gt] for v in r[9:]])
    modern=records(reference);eur_names=next(modern)[9:];assert len(eur_names)==503 and len(names)==6 and set(names).isdisjoint(eur_names)
    nref=0;matches=set();loci=set();n_tv=0
    with (root/"eur-merged.vcf").open("x") as all_out,(root/"eur-transversions.vcf").open("x") as tv_out:
        for out in (all_out,tv_out):header(out,names+eur_names)
        for r in modern:
            nref+=1;pos=(r[0],r[1]);loci.add(pos);key=(*pos,r[3],r[4])
            if key not in study:continue
            assert key not in matches;matches.add(key)
            sid,gt=study[key];idx=r[8].split(":").index("GT")
            data=[x.split(":")[idx] for x in r[9:]];assert len(data)==503
            gtline="\t".join([r[0],r[1],sid,r[3],r[4],".",".",".","GT",*gt,*data])+"\n"
            all_out.write(gtline)
            if r[3]+r[4] not in {"AG","GA","CT","TC"}:tv_out.write(gtline);n_tv+=1
    meta=dict(study_records=total,study_samples=6,reference_samples=503,reference_records=nref,filtered_study=len(study),
              filtered_reasons=excluded,matched_variants=len(matches),matched_transversions=n_tv,
              allele_mismatch=sum(k[:2] in loci for k in study.keys()-matches),missing_locus=sum(k[:2] not in loci for k in study.keys()-matches))
    write_json(root/"merged-source.json",meta)
    print(json.dumps(meta))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("mode",choices=["plink","merge"]);p.add_argument("root",type=Path)
    a=p.parse_args();(prepare_plink if a.mode=="plink" else build_expected)(a.root)
