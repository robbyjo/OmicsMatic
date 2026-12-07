"""Validate all 108 published eligibility records and 68 original/packaged MVP results."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path

THRESHOLD=.05/17503
NOVEL={"BAHCC1","CREB3L3","GYS2","HBB","ROCK2"}


def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def compare(left,right,columns,keys,stats,case):
    if len(left)!=len(right) or [[r[k] for k in keys] for r in left]!=[[r[k] for k in keys] for r in right]:
        raise ValueError("Output axes differ: "+case)
    for i,(r,s) in enumerate(zip(left,right)):
        for col in columns:
            x,y=float(r[col]),float(s[col])
            if not math.isfinite(x) or not math.isfinite(y):raise ValueError("Unexpected nonfinite: "+case)
            entry=stats.setdefault(col,{"comparisons":0,"max_absolute_error":0.,"max_scaled_error":0.})
            entry["comparisons"]+=1
            for m,v in [("max_absolute_error",abs(x-y)),("max_scaled_error",abs(x-y)/max(1,abs(x),abs(y)))]:
                if v>entry[m]:entry[m]=v;entry[m+"_at"]=[case,r[keys[0]],i+1]
            if col=="pval":
                if not (0<=x<=1 and 0<=y<=1) or (x==0)!=(y==0):raise ValueError("Incomparable P values "+case)
                log=abs(math.log10(x)-math.log10(y)) if x else 0
                if log>entry.get("max_log10_error",0.):entry["max_log10_error"]=log;entry["max_log10_error_at"]=[case,r[keys[0]]]
                if (x<THRESHOLD)!=(y<THRESHOLD):raise ValueError("Genome-wide call disagreement "+case)


def main(a):
    fig=table(a.figure)
    inputs=json.loads((a.study/"preparation.json").read_bytes())
    statuses=json.loads((a.packaged/"statuses.json").read_bytes())
    direct_adapter={};native_adapter={};traits={};novel={}
    expected=set();all_gene_traits=set()
    for result in inputs:
        trait=result["trait"];scientific=set()
        count=Counter(); src=table(a.study/(trait+"-source.tsv"))
        for r in src:
            chrom,pos,ref,alt=r["id"].split(":")
            af=Decimal(r["source_af"]);eff=Decimal(r["source_beta"])
            assert {r["source_ref"],r["source_alt"]}=={ref,alt}
            if r["source_ea"]==ref:
                af=1-af;eff=-eff
            else: assert r["source_ea"]==alt
            assert af==Decimal(r["maf"]) and 0<af<=Decimal(".001") and eff==Decimal(r["beta"])
        for row in result["studies"]:
            gene=row["gene"];key=(trait,gene);case=trait+"/"+gene
            all_gene_traits.add(key)
            report_novel=key[0]=="HDL" and key[1] in NOVEL
            if row["variants"]<3:
                count["below_3"]+=1
                if report_novel:novel[gene]={"status":"below_3","variants":row["variants"]}
                continue
            scientific.add(key);expected.add(key);count["tested"]+=1
            files=[a.direct/trait/gene,a.packaged/"original-summary"/trait/gene,a.packaged/"summary"/trait/gene]
            for filename,columns,keys in [("pvalues.tsv",["pval"],["test","type"]),("betas.tsv",["beta","se"],["test"])]:
                rr,aa,jj=[table(d/filename) for d in files]
                compare(rr,aa,columns,keys,direct_adapter,case)
                compare(aa,jj,columns,keys,native_adapter,case)
                if filename=="pvalues.tsv":
                    assert [x["test"] for x in rr]==["baseline","sum_count","allelic_skat","omni"]
                    position=float(rr[-1]["pval"])<THRESHOLD
                    count["omnibus_pass"]+=int(position);count["omnibus_nominal"]+=int(float(rr[-1]["pval"])<.05)
                    if report_novel:novel[gene]={"status":"passes_original_screen_threshold" if position else "does_not_meet_original_screen_threshold","variants":row["variants"]}
            missing=len(row["annotations"])<3
            warn=(files[0]/"warnings.txt")
            if missing and (not warn.exists() or "no variants are assigned" not in warn.read_text()):raise ValueError("Expected warning missing "+case)
            count["one_or_more_missing_categories"]+=int(missing)
            if missing:
                for d in files[1:]:
                    if not (d/"WARNINGS.md").is_file():raise ValueError("Packaged warning missing "+case)
        counts=result["filter_counts"]
        traits[trait]={"study_pairs":len(result["studies"]),"tested":count["tested"],"below_three":count["below_3"],
            "MVP_only_omnibus_at_paper_threshold":count["omnibus_pass"],"MVP_only_omnibus_P_below_0.05":count["omnibus_nominal"],
            "missing_one_or_more_annotation_categories":count["one_or_more_missing_categories"],"complete_GWAS_file_rows":counts["GWAS_rows"],
            "matched_allele_gene_pairs_before_MAF":counts["matched_allele_gene_pairs"],"qualified_trait_gene_alleles":len(src),
            "qualified_effects_recoded_to_genomic_ALT":sum(r["flipped"]=="1" for r in src)}
    assert all_gene_traits=={(r["trait"],r["gene"]) for r in fig}
    assert {(q["trait"],q["gene"],q["operation"],q["exit_code"]) for q in statuses}=={(*k,op,0) for k in expected for op in ["original-summary","summary"]}
    assert len(statuses)==2*len(expected)
    if native_adapter["pval"]["max_absolute_error"]>1e-11 or native_adapter["pval"]["max_log10_error"]>1e-4:raise ValueError("P error exceeds prespecified scientific precision")
    if any(native_adapter[k]["max_scaled_error"]>1e-11 for k in ["beta","se"]):raise ValueError("Effect/SE mismatch")
    if any(v["max_scaled_error"]>1e-12 for v in direct_adapter.values()):raise ValueError("Original direct and packaged inputs differ")
    report={"status":"PASS","jar_sha256":hashlib.file_digest(a.jar.open("rb"),"sha256").hexdigest(),
        "source_profile":"AllelicSeries 0.1.1.2; publication gives v1.1.2","annotated_reference":"gnomAD genomes 3.1.2, GRCh38, PASS; GENCODE v35 capture targets",
        "author_genome_wide_threshold":THRESHOLD,"reported_UKB_MVP_pairs":len(all_gene_traits),"pairs_testable_on_public_MVP_only":len(expected),
        "packaged_executions":len(statuses),"independent_direct_R_executions":len(expected),
        "MVP_only_significant_at_paper_threshold":sum(x["MVP_only_omnibus_at_paper_threshold"] for x in traits.values()),
        "traits":traits,"published_potentially_novel_HDL_genes_MVP_only":novel,"direct_R_vs_packaged_original":direct_adapter,
        "packaged_original_vs_native":native_adapter,"component_threshold_decision_disagreements":0,
        "public_source_effect_orientation":"All retained effect alleles in this regional extraction were genomic REF. AF was complemented and beta negated to refer to the annotated genomic ALT; SE remained unchanged.",
        "limits":"Study-selected gene-trait pairs, public MVP EUR inverse-normal mean longitudinal traits, identity LD, alternative transcript annotation. The original longitudinal choice, UKB variant inputs and in-sample LD were unavailable."}
    a.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["jar","figure","study","packaged","direct","out"]:p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
