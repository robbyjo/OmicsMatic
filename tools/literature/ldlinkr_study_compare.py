"""Compare author LDlinkR pairs with phased haplotype counts in the public 1000 Genomes GRCh37 panel."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from ldlinkr_study_inputs import dump


PANEL_SHA = "b4023dc6ee2d62ee89c8d4d347db4d348e65518d66d346574cdae7a4bbd76858"


def simplified(ref, alt):
    while ref and alt and ref[0]==alt[0]:
        ref,alt=ref[1:],alt[1:]
    while ref and alt and ref[-1]==alt[-1]:
        ref,alt=ref[:-1],alt[:-1]
    return ref or "-",alt or "-"


def panel_vcf(path, panel):
    if hashlib.sha256(panel.read_bytes()).hexdigest()!=PANEL_SHA:
        raise ValueError("Expected the IGSR phase 3 v3 population panel")
    sample_group={line.split()[0]:line.split()[2] for line in panel.read_text().splitlines()[1:]}
    records=defaultdict(list)
    with gzip.open(path,"rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            cols=line.rstrip("\n").split("\t")
            if cols[0]=="#CHROM":
                if len(cols[9:])!=2504 or set(cols[9:])!=set(sample_group):
                    raise ValueError("Public VCF and panel participants differ")
                groups={k:[i for i,s in enumerate(cols[9:]) if sample_group[s]==k] for k in ("EUR","EAS")}
                if (len(groups["EUR"]),len(groups["EAS"])) != (503,504):
                    raise ValueError("Public ancestry group denominators differ")
                continue
            c,pos,marker,ref,alt=cols[:5]
            record={"id":marker,"ref":ref,"alt":alt,"pos":int(pos),"codes":{}}
            records[int(c),int(pos)].append(record)
            if "," in alt or alt.startswith("<"):
                continue
            gt_col=cols[8].split(":").index("GT")
            for k,iis in groups.items():
                g=[cols[i+9].split(":")[gt_col] for i in iis]
                if any(v not in ("0|0","0|1","1|0","1|1") for v in g):
                    raise ValueError("Non-biallelic, missing, or unphased input genotypes at "+marker)
                record["codes"][k]=np.array([int(a) for v in g for a in (v[0],v[2])],dtype=np.int8)
    return records


def resolve(records, chrom, pos, marker, allele_string=""):
    if not pos:
        return None,"missing_published_coordinate"
    pos=int(pos)
    here=records.get((int(chrom),pos),[])
    allele_set=set(allele_string.strip("()").split("/")) if allele_string else set()
    if marker!=".":
        by_id=[x for x in here if marker in x["id"].split(";")]
        if len(by_id)==1:
            candidate=by_id[0]
            if not candidate["codes"]:
                return None,"named_multiallelic_or_symbolic"
            if allele_set and allele_set not in [set([candidate["ref"],candidate["alt"]]),set(simplified(candidate["ref"],candidate["alt"]))]:
                return None,"named_alleles_disagree"
            return candidate,"rsid_and_coordinate"
        if by_id or not allele_set:
            return None,"ambiguous_named_record" if by_id else "named_record_absent"
        # dbSNP identifiers can differ between releases. Keep coordinate/allele
        # matches distinct from a verified rsID match and never infer a merge.
        fallback=[v for v in here if v["codes"] and
                  allele_set in ({v["ref"],v["alt"]},set(simplified(v["ref"],v["alt"])))]
        if len(fallback)==1:
            return fallback[0],"coordinate_and_alleles_different_rsid"
        return None,"ambiguous_named_fallback" if fallback else "named_record_absent"
    candidates=[]
    for pp in [pos,pos-1]:
        for x in records.get((int(chrom),pp),[]):
            if not x["codes"]:
                continue
            if pp==pos and allele_set in ({x["ref"],x["alt"]},set(simplified(x["ref"],x["alt"]))):
                candidates.append(x)
            elif pp==pos-1 and x["ref"][0]==x["alt"][0] and set(simplified(x["ref"],x["alt"]))==allele_set:
                candidates.append(x)
    if len(candidates)==1:
        return candidates[0],"unique_coordinate_and_alleles"
    return None,"ambiguous_unnamed_record" if candidates else "unnamed_record_absent"


def compare(population, left, right):
    x,y=left["codes"][population],right["codes"][population]
    counts=np.bincount(2*x+y,minlength=4)
    n00,n01,n10,n11=map(int,counts)
    margin=(n00+n01)*(n10+n11)*(n00+n10)*(n01+n11)
    delta=n00*n11-n10*n01
    r2=delta*delta/margin if margin else None
    xa=[left["ref"],left["alt"]]
    ya=[right["ref"],right["alt"]]
    if delta < 0:
        ya.reverse()
    correlation=",".join(a+"="+b for a,b in zip(xa,ya)) if delta else ""
    return (n00,n01,n10,n11,r2,correlation)


def run(args):
    with args.rows.open() as f:
        source=list(csv.DictReader(f,delimiter="\t"))
    paper=source[0]["paper"]
    records=panel_vcf(args.reference,args.panel)
    cutoff={"P072":0.8,"P035":0.6}[paper]
    cache={}
    evaluated=[]
    for r in source:
        key=tuple(r[name] for name in ("population","lead","query_pos","proxy","chrom","pos","reported_alleles"))
        if key not in cache:
            population,marker,qpos,other,chrom,position,alleles=key
            query,qstatus=resolve(records,chrom,qpos,marker)
            proxy,pstatus=resolve(records,chrom,position,other,alleles)
            row={"query_lookup":qstatus,"proxy_lookup":pstatus,"status":"unresolved","n00":"","n01":"","n10":"","n11":"",
                 "r2":"","r2_4dp":"","gt_threshold_raw":"","gt_threshold_4dp":"","alleles":"","other_panel_r2_4dp":"","source_query_id":"","source_proxy_id":""}
            if query and proxy:
                a,b,c,d,r2,corr=compare(population,query,proxy)
                row.update(n00=a,n01=b,n10=c,n11=d,source_query_id=query["id"],source_proxy_id=proxy["id"],status="monomorphic" if r2 is None else "compared")
                if r2 is not None:
                    r2txt=f"{r2:.4f}"
                    if paper=="P072":
                        alternate="EAS" if population=="EUR" else "EUR"
                        alternative=compare(alternate,query,proxy)[4]
                        if alternative is not None:
                            row["other_panel_r2_4dp"]=f"{alternative:.4f}"
                    row.update(r2=r2,r2_4dp=r2txt,gt_threshold_raw=int(r2>cutoff),
                               gt_threshold_4dp=int(float(r2txt)>cutoff),alleles=corr)
            cache[key]=row
        vals=cache[key]
        rec={**r,**vals,"author_minus_reference":"","author_4dp_equal":"","allele_mapping_equal":"","alternate_4dp_equal":""}
        if vals["status"]=="compared" and r["reported_r2"]:
            rec.update(author_minus_reference=float(r["reported_r2"])-vals["r2"],
                       author_4dp_equal=int(float(r["reported_r2"])==float(vals["r2_4dp"])))
            if vals["other_panel_r2_4dp"]:
                rec["alternate_4dp_equal"]=int(float(r["reported_r2"])==float(vals["other_panel_r2_4dp"]))
            if r["correlated_alleles"]:
                rec["allele_mapping_equal"]=int(set(vals["alleles"].split(","))==set(r["correlated_alleles"].split(",")))
        evaluated.append(rec)
    args.out.mkdir(exist_ok=True,parents=True)
    dump(args.out/(paper+"-rows-compared.tsv"),list(evaluated[0]),evaluated)
    def aggregate(rows):
        comp=[r for r in rows if r["status"]=="compared"]
        errors=[abs(r["author_minus_reference"]) for r in comp if r["author_minus_reference"]!=""]
        signed=[r["allele_mapping_equal"] for r in comp if r["allele_mapping_equal"]!=""]
        return {"rows":len(rows),"compared":len(comp),"unresolved":sum(r["status"]=="unresolved" for r in rows),
                "monomorphic":sum(r["status"]=="monomorphic" for r in rows),
                "threshold_exceeded_raw":sum(r["gt_threshold_raw"]==1 for r in comp),
                "threshold_exceeded_4dp":sum(r["gt_threshold_4dp"]==1 for r in comp),
                "published_r2_available":len(errors),"published_r2_matches_4dp":sum(r["author_4dp_equal"]==1 for r in comp),
                "labeled_mismatch_but_alternate_panel_matches_4dp":sum(r["author_4dp_equal"]==0 and r["alternate_4dp_equal"]==1 for r in comp),
                "both_panels_match_4dp":sum(r["author_4dp_equal"]==1 and r["alternate_4dp_equal"]==1 for r in comp),
                "neither_panel_matches_4dp":sum(r["author_4dp_equal"]==0 and r["alternate_4dp_equal"]==0 for r in comp),
                "mean_absolute_r2_error":float(np.mean(errors)) if errors else None,
                "max_absolute_r2_error":max(errors) if errors else None,
                "allele_mapping_compared":len(signed),"allele_mapping_equal":sum(signed),
                "self_rows":sum(r["lead"]==r["proxy"] for r in rows)}
    unique={}
    author_observations=defaultdict(set)
    unique_measurements={}
    for r in evaluated:
        key=tuple(r[k] for k in ("population","lead","query_pos","proxy","chrom","pos","reported_alleles"))
        measurement=(r["reported_r2"],r["correlated_alleles"])
        author_observations[key].add(measurement)
        unique_measurements[key+measurement]=r
        unique[key]=r
    if paper=="P072":
        columns="source_row method population lead proxy chrom pos reported_distance reported_r2 r2_4dp other_panel_r2_4dp gt_threshold_4dp author_4dp_equal correlated_alleles alleles n00 n01 n10 n11".split()
        compact=evaluated
    else:
        columns="lead proxy chrom pos reported_alleles source_query_id source_proxy_id query_lookup proxy_lookup status r2 gt_threshold_4dp".split()
        compact=list(unique.values())
    dump(args.out/(paper+"-COMPARISON.tsv"),columns,[{k:r[k] for k in columns} for r in compact])
    result={"paper":paper,"build":"GRCh37","phase3_populations":{"EUR":503,"EAS":504},"strict_cutoff":cutoff,
            "workbook_rows":aggregate(evaluated),"unique_population_query_proxy_alleles":len(unique),
            "distinct_population_pair_and_published_measurements":aggregate(list(unique_measurements.values())),
            "repeated_pairs_with_distinct_published_measurements":sum(len(v)>1 for v in author_observations.values()),
            "rows_by_method_and_population":{m+"/"+pop:aggregate([r for r in evaluated if (r["method"],r["population"])==(m,pop)]) for m,pop in sorted({(r["method"],r["population"]) for r in evaluated})} if paper=="P072" else {},
            "resolution_combinations":dict(Counter(r["query_lookup"]+"/"+r["proxy_lookup"] for r in evaluated)),
            "rows_by_population":{pop:aggregate([v for v in evaluated if v["population"]==pop]) for pop in sorted({r["population"] for r in evaluated})},
            "rows_by_source_table":{table:aggregate([v for v in evaluated if v["source_table"]==table]) for table in sorted({r["source_table"] for r in evaluated})},
            "unresolved_combinations":dict(Counter(r["query_lookup"]+"/"+r["proxy_lookup"] for r in evaluated if r["status"]=="unresolved")),
            "source_inputs_sha256":{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in [args.rows,args.reference,args.panel]}}
    (args.out/(paper+"-RESULTS.json")).write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result["workbook_rows"]),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ["rows","reference","panel","out"]:
        p.add_argument("--"+flag,type=Path,required=True)
    run(p.parse_args())
