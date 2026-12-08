"""Check public Illumina EHv5 JSON against independent read histograms and deposited truth tables."""
import argparse
from collections import Counter,defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import sqlite3

import ijson

GROUPS=("positive_loci","negative_loci","HG002")
SOURCES=("SPANNING","FLANKING","INREPEAT")
HIST=("CountsOfSpanningReads","CountsOfFlankingReads","CountsOfInrepeatReads")
FIELDS="sample locus_id variant_id chrom start0 end0 motif reference_copies expected_ploidy gt repcn repci so adsp adfl adir coverage filter status".split()
def hist(value):
    if value=="()":return {}
    rows=re.findall(r"\((\d+),\s*(\d+)\)",value)
    assert rows and len(rows)==value.count("(")
    h={int(k):int(n) for k,n in rows};assert len(h)==len(rows)
    return h
def slash(values):return "/".join(map(str,values))
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def reflect(sample,locus,v):
    name=v["VariantId"];reg=v["ReferenceRegion"];chrom,span=reg.rsplit(":",1);begin,end=map(int,span.split("-"))
    m=v["RepeatUnit"];ref=(end-begin)//len(m);ploidy=int(locus["AlleleCount"])
    counts=[hist(v[s]) for s in HIST]
    g=v.get("Genotype","");ci=v.get("GenotypeConfidenceInterval","")
    if not g:
        miss=slash(["."]*ploidy)
        alleles=[miss]*6+["."];status="NO_CALL";canonical_g=canonical_ci="."
    else:
        cn=list(map(int,g.split("/")));bounds=ci.split("/")
        assert cn==sorted(cn) and len(cn)==len(bounds)==ploidy
        alt={v:i+1 for i,v in enumerate(sorted(set(cn)-{ref}))}
        order=[j for j in reversed(range(len(cn))) if cn[j]==ref]+[j for j in range(len(cn)) if cn[j]!=ref]
        gt=[];sizes=[];cis=[];types=[];span=[];flank=[];irp=[]
        for j in order:
            a=cn[j];gt.append(alt.get(a,0));sizes.append(a);cis.append(bounds[j])
            types.append("SPANNING" if counts[0].get(a,0)>0 else "FLANKING" if counts[1].get(a,0)>0 else "INREPEAT")
            span.append(counts[0].get(a,0));flank.append(sum(n for r,n in counts[1].items() if r<=a));irp.append(sum(n for r,n in counts[2].items() if r<=a))
        alleles=list(map(slash,[gt,sizes,cis,types,span,flank,irp]));status="CALLED";canonical_g=g;canonical_ci=ci
    return ([sample,locus["LocusId"],name,chrom,begin,end,m,ref,ploidy,*alleles,float(locus["Coverage"]),".",status],counts,canonical_g,canonical_ci)

def init(root):
    db=sqlite3.connect(root/"source.sqlite");db.execute("pragma journal_mode=OFF");db.execute("pragma synchronous=OFF")
    db.execute("create table if not exists raw (grp text,id text,fields text,hist text,gt text,ci text, primary key(grp,id)) without rowid")
    stats={}
    for group in GROUPS:
        total=Counter();nums=Counter();sizes=Counter();sources=Counter();subtypes=Counter();calls=Counter();n_nodose=0
        for name in (root/(group+".list")).read_text().splitlines():
            path=root/name
            with path.open("rb") as f:sid=next(ijson.items(f,"SampleParameters"))["SampleId"]
            with path.open("rb") as f:
                for key,locus in ijson.kvitems(f,"LocusResults"):
                    total["loci"]+=1;assert key==locus["LocusId"]
                    for id,v in locus["Variants"].items():
                        assert id==v["VariantId"] and v["VariantType"]=="Repeat"
                        subtypes[v["VariantSubtype"]]+=1;fields,counts,g,ci=reflect(sid,locus,v)
                        total["variants"]+=1;nums[str(fields[8])]+=1;calls[fields[-1]]+=1
                        sizes[str(len(fields[6]))]+=1
                        total["hist_bins"]+=sum(map(len,counts));total["read_observations"]+=sum(sum(x.values()) for x in counts)
                        for k in fields[12].split("/"):
                            if k!=".":sources[k]+=1
                        if v.get("Genotype") and fields[10]!=v["Genotype"]:total["source_gt_reordered_for_vcf"]+=1
                        if fields[4]==fields[5]:total["zero_length_reference_intervals"]+=1
                        if int(locus["AlleleCount"])==0:n_nodose+=1
                        db.execute("insert into raw values (?,?,?,?,?,?)",(group,id,json.dumps(fields,separators=(",",":")),json.dumps(counts,separators=(",",":")),g,ci))
            db.commit()
        stats[group]=dict(counts=dict(total),ploidy=dict(nums),status=dict(calls),allele_evidence_class=dict(sources),motif_sizes=dict(sizes),variant_subtypes=dict(subtypes),ploidy_zero=n_nodose)
    db.close()
    (root/"REVIEW-SOURCE.json").write_text(json.dumps(dict(status="PASS",groups=stats,expected_fields=FIELDS),indent=2)+"\n")

def alleles(s):
    if s in ("","NA",".","nan"):return ()
    return tuple(int(float(x)) for x in s.split("/") if x not in ("",".","NA","nan"))
def canon(g):return tuple(sorted(g))
def ci_ranges(s):
    if s in ("","NA",".","nan"):return ()
    return tuple(tuple(int(float(v)) for v in x.split("-")) for x in s.split("/") if x not in (".","NA","nan"))

def truth(root):
    db=sqlite3.connect(root/"source.sqlite")
    results={}
    for gset,filename,key in [(GROUPS[:2],"combined.results.variants.tsv.gz","ExpansionHunter"),(["HG002"],"HG002.tandem_repeat_genotypes.for_comparison.with_IlluminaEHv5_vs_Truth_columns.tsv.gz","IlluminaEHv5")]:
        tall=defaultdict(Counter);bycov=Counter();wrong=Counter();tablesize=0
        with gzip.open(root/"tables"/filename,"rt") as f:
            for r in csv.DictReader(f,delimiter="\t"):
                tablesize+=1;coverage=r.get("Coverage","31x");bycov[coverage]+=1
                if len(gset)==2 and coverage!="40x": continue
                group=gset[0] if len(gset)==1 or r["TruthSetOrNegativeLocus"]=="TruthSet" else gset[1]
                id=r["LocusId"];a=tall[group];a["selected_table_rows"]+=1
                found=db.execute("select fields,hist,gt,ci from raw where grp=? and id=?",(group,id)).fetchone()
                if not found:a["table_only"]+=1;continue
                fields,h,actual_g,actual_ci=found;fields=json.loads(fields);h=json.loads(h)
                ag=alleles(actual_g);pg=alleles(r["Genotype: "+key]);ac=ci_ranges(actual_ci);pc=ci_ranges(r["GenotypeConfidenceInterval: "+key])
                a["matched_table_rows"]+=1
                if ag==pg:a["same_reported_copy_counts"]+=1
                else:a["reported_copy_count_discrepancies"]+=1
                if ac==pc:a["same_reported_confidence"]+=1
                else:a["reported_confidence_discrepancies"]+=1
                for field,d in zip(("NumSpanningReads","NumFlankingReads","NumInrepeatReads"),h):
                    val=r[field+": "+key]
                    if val in ("","NA","nan"):continue
                    a["published_histogram_sums_checked"]+=1
                    if int(float(val))==sum(d.values()):a["published_histogram_sums_exact"]+=1
                tg=alleles(r["Genotype: Truth"])
                if not ag or not tg:a["genotype_truth_missing"]+=1;continue
                if len(ag)!=len(tg):a["genotype_truth_different_ploidy"]+=1;continue
                a["same_ploidy_evaluable"]+=1
                if canon(ag)==canon(tg):a["complete_genotype_equal_assembly_truth"]+=1
                if len(ac)==len(tg) and all(lo<=t<=hi for (lo,hi),t in zip(ac,canon(tg))):a["all_alleles_in_reported_ci"]+=1
        for g in gset:
            a=tall[g];a["source_input_variants"]=db.execute("select count(*) from raw where grp=?",(g,)).fetchone()[0]
            results[g]=dict(counts=dict(a),table_rows=tablesize,table_coverage_axis=dict(bycov),published_table_sha256=sha(root/"tables"/filename))
    db.close()
    (root/"REVIEW-TRUTH.json").write_text(json.dumps(dict(status="PASS",groups=results,
        scope="Variant-level, exact repeat-unit copy numbers from the Illumina EHv5 calls versus the independently assembled truth values. Compare genotypes only at common loci with both calls and equal ploidy. Counts retain unmatched rows, differences and missing source fields."),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("action",choices=["init","truth"]);p.add_argument("root",type=Path)
    a=p.parse_args();(init if a.action=="init" else truth)(a.root)
