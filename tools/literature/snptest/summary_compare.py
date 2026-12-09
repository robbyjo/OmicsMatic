"""Compare allele-oriented P107 summary statistics with published Tables 1 and 2."""
import argparse
import csv
import hashlib
import json
import math
import re
import statistics
from decimal import Decimal
from pathlib import Path

from summary_sources import MD5, read_article

GROUPS = dict(e44="GCST90861026", e43="GCST90861027", carriers="GCST90861028", e33="GCST90861029",
              e2="GCST90861030", carrier_model="GCST90861031")


def number(text):
    return Decimal(text.strip().replace("−","-").replace(" ","").replace("×10","E"))


def radius(v):
    return Decimal("0.5").scaleb(v.as_tuple().exponent)


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def release_inputs(folder):
    manifest=json.loads((folder/"sources.json").read_bytes())
    records={r["accession"]:r for r in manifest["datasets"]}
    if set(records)!=set(MD5):
        raise ValueError("Incomplete six-file release")
    datasets={}
    for group,acc in GROUPS.items():
        r=records[acc]
        for suffix,key in ((".leads.tsv","subset_sha256"),(".yaml","metadata_sha256")):
            if checksum(folder/(acc+suffix))!=r[key] or r["source_md5"]!=MD5[acc]:
                raise ValueError(f"Source checksum mismatch for {acc}{suffix}")
        by_key={}
        with (folder/(acc+".leads.tsv")).open(encoding="utf8",newline="") as f:
            for row in csv.DictReader(f,delimiter="\t"):
                alleles=tuple(sorted((row["effect_allele"],row["other_allele"])))
                key=(row["chromosome"],row["base_pair_location"],alleles)
                if key in by_key:
                    raise ValueError(f"Ambiguous row in {acc} at {key}")
                by_key[key]=row
        datasets[group]=by_key
    return datasets, manifest


def identity(cells):
    chrom,pos,ref,effect=cells[0].replace(" ","").replace(",","").split(":")
    chrom=chrom.removeprefix("Chr")
    if len(cells)==16:
        # Table 1 supplies separate integer coordinates and alleles in addition to its formatted identifier.
        if (chrom,pos.replace(".",""),ref,effect)!=(cells[1],cells[2],cells[3],cells[4]):
            raise ValueError("Conflicting Table 1 coordinate or alleles")
        pos=cells[2]
    if not pos.isdigit():
        raise ValueError("Invalid GRCh38 coordinate")
    return (chrom,pos,tuple(sorted((ref,effect)))),effect


def value(row,field,allele):
    v=float(row[field])
    if row["effect_allele"]==allele:
        return v
    if row["other_allele"]!=allele:
        raise ValueError("Incompatible allele")
    if field in ("beta","beta_SNPxAPOEe4c"):
        return -v
    return 1-v if field=="effect_allele_frequency" else v


def associations(rows,datasets):
    measurements={key:[] for key in ("odds_ratio","ci_lower","ci_upper","eaf","p_value")}
    missing=[]; calls=[]; reversed_count=0
    def compare(field,label,x,uncertainty,ref):
        ref=number(ref)
        compatible=abs(Decimal(str(x))-ref)<=Decimal(str(uncertainty))+radius(ref)
        measurements[field].append((label,x,float(ref),compatible))
    for cells in rows:
        key,alt=identity(cells)
        for group,offset in (("e33",8),("carriers",12)):
            label=cells[5]+"/"+group
            raw=datasets[group].get(key)
            if raw is None:
                missing.append(label)
                continue
            reversed_count+=raw["effect_allele"]!=alt
            b,s=(value(raw,f,alt) for f in ("beta","standard_error"))
            rb,rs=(float(radius(number(raw[f]))) for f in ("beta","standard_error"))
            interval=re.fullmatch(r"([\d.]+)\s*\(([\d.]+)[–-]([\d.]+)\)",cells[offset+1])
            if interval is None:
                raise ValueError("Unrecognized OR and CI: "+cells[offset+1])
            for field,t,dr,ref in zip(("odds_ratio","ci_lower","ci_upper"),
                                       (b,b-1.96*s,b+1.96*s),(rb,rb+1.96*rs,rb+1.96*rs),interval.groups()):
                compare(field,label,math.exp(t),math.exp(t)*math.expm1(dr),ref)
            for field,source,ref in (("eaf","effect_allele_frequency",cells[offset]),
                                     ("p_value","p_value",cells[offset+2])):
                compare(field,label,value(raw,source,alt),float(radius(number(raw[source]))),ref)
            calls.append((label,float(raw["p_value"])<2.5e-8,float(number(cells[offset+2]))<2.5e-8))
    results={}
    for field,vs in measurements.items():
        results[field]={"compared":len(vs),"compatible_printed_precision":sum(v[3] for v in vs),
                        "outside_precision":[v[0] for v in vs if not v[3]],
                        "max_absolute_difference":max(abs(v[1]-v[2]) for v in vs),
                        "discrepancies":[{"variant_and_stratum":label,"released_or_reconstructed":x,"paper":ref}
                                         for label,x,ref,compatible in vs if not compatible]}
        if field=="p_value":
            results[field]["max_absolute_log10_difference"]=max(abs(math.log10(v[1]/v[2])) for v in vs)
    return {"expected":2*len(rows),"matched":len(calls),"missing":missing,"reversed_rows":reversed_count,
            "measurements":results,"genomewide_threshold":2.5e-8,
            "same_genomewide_decision":sum(a==b for _,a,b in calls),
            "different_decisions":[label for label,a,b in calls if a!=b]}


def wald(b,s):
    if not s>0:
        raise ValueError("Nonpositive standard error")
    return math.erfc(abs(b/s)/math.sqrt(2))


def slope(points):
    weights=[1/(s*s) for _,_,s in points]
    mean=sum(w*x for w,(x,_,_) in zip(weights,points))/sum(weights)
    denom=sum(w*(x-mean)**2 for w,(x,_,_) in zip(weights,points))
    beta=sum(w*(x-mean)*b for w,(x,b,_) in zip(weights,points))/denom
    return beta,math.sqrt(1/denom)


def interactions(rows,datasets):
    comparisons={}
    def add(model,rs,b,s,p,cells,offset):
        rb,rse,rp=map(lambda a:float(number(a)),cells[offset:offset+3])
        comparisons.setdefault(model,[]).append((rs,b,s,p,rb,rse,rp))
    for cells in rows:
        key,alt=identity(cells); rs=cells[1]
        r={k:d.get(key) for k,d in datasets.items()}
        def pair(group):
            return value(r[group],"beta",alt),float(r[group]["standard_error"])
        if r["carriers"] and r["e33"]:
            bc,sc=pair("carriers");br,sr=pair("e33");b,s=bc-br,math.hypot(sc,sr)
            add("difference_of_pooled_strata_vs_dominant",rs,b,s,wald(b,s),cells,4)
        if r["carrier_model"]:
            v=r["carrier_model"]
            add("individual_interaction_meta_vs_dominant",rs,value(v,"beta_SNPxAPOEe4c",alt),
                float(v["SE_SNPxAPOEe4c"]),float(v["pvalue_SNPxAPOEe4c"]),cells,4)
        if all(r[k] for k in ("e33","e43","e44")):
            b,s=slope([(x,*pair(g)) for x,g in enumerate(("e33","e43","e44"))])
            add("pooled_copy_count_slope_vs_cohort_adjusted_additive",rs,b,s,wald(b,s),cells,9)
    output={}
    for model,vs in comparisons.items():
        diff=[abs(x[1]-x[4]) for x in vs]
        output[model]={"compared":len(vs),"expected":len(rows),
                       "direction_agreements":sum((x[1]>0)==(x[4]>0) for x in vs),
                       "effect_correlation":statistics.correlation([x[1] for x in vs],[x[4] for x in vs]),
                       "median_absolute_beta_difference":statistics.median(diff),"max_absolute_beta_difference":max(diff),
                       "max_absolute_se_difference":max(abs(x[2]-x[5]) for x in vs),
                       "largest_beta_difference_variant":vs[diff.index(max(diff))][0],
                       "published_significant":sum(x[6]<.0017 for x in vs),
                       "alternative_significant":sum(x[3]<.0017 for x in vs),
                       "decision_disagreements":[x[0] for x in vs if (x[3]<.0017)!=(x[6]<.0017)],
                       "missing_variants":[r[1] for r in rows if r[1] not in {x[0] for x in vs}],
                       "variants":[{"rsid":rs,"beta":b,"se":s,"p":p,"paper_beta":rb,"paper_se":rsd,"paper_p":rp}
                                   for rs,b,s,p,rb,rsd,rp in vs]}
    return output


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--article-xml-gz",type=Path,required=True)
    p.add_argument("--sources",type=Path,required=True)
    args=p.parse_args()
    tables,xml_hash=read_article(args.article_xml_gz)
    datasets,manifest=release_inputs(args.sources)
    if xml_hash!=manifest["article_xml_sha256"]:
        raise ValueError("Publication XML changed")
    keys={identity(row)[0] for table in tables.values() for row in table}
    punctuation=[]
    for cells in tables["Table 1"]:
        literal=cells[0].split(":")[1].strip().replace(",","")
        if literal!=cells[2]:
            confirmations=[x for x in tables["Table 2"] if x[1]==cells[5] and identity(x)==identity(cells)]
            if len(confirmations)!=1:
                raise ValueError("Source identifier needs independent corroboration")
            punctuation.append({"rsid":cells[5],"table1_literal":cells[0],"structured_position":cells[2],
                                "table2_identifier":confirmations[0][0]})
    output={"paper":"P107","stage":"European cross-cohort summary statistics","xml_sha256":xml_hash,
            "source_identifier_punctuation":punctuation,
            "coverage":{k:{"eligible_leads":len(keys),"matched":len(keys.intersection(v))} for k,v in datasets.items()},
            "association_table":associations(tables["Table 1"],datasets),
            "interaction_table":interactions(tables["Table 2"],datasets),
            "comparator_sha256":checksum(Path(__file__)),"source_reader_sha256":checksum(Path(__file__).with_name("summary_sources.py"))}
    print(json.dumps(output,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
