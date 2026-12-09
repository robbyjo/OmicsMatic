"""Check reference orientation, numerical effects and missingness on real released MS results."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

from study_genomewide import GROUPS, dump

NUMBERS=("beta","z_score","odds_ratio","effect_allele_frequency","standard_error","p_value")
SCIENTIFIC=("chromosome","base_pair_location","effect_allele","other_allele","rsid",*NUMBERS)
MISSING={"","#NA","NA","NaN","nan","."}


def read_table(p,key):
    with p.open() as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    result={r[key]:r for r in rows}
    if len(result)!=len(rows):
        raise ValueError("More than one row for the same input in "+str(p))
    return result


def full_mode(summary):
    votes=summary["informative_nonpalindromic"]
    if not votes:
        return "drop"
    forward=summary["classes"].get("forward_keep",0)+summary["classes"].get("forward_swap",0)
    if 100*forward>=99*votes:
        return "forward"
    return "reverse" if 100*(votes-forward)>=99*votes else "drop"


def run_native(args,report):
    identity=hashlib.sha256(args.jar.read_bytes()).hexdigest()
    if args.require_jar_sha256 and args.require_jar_sha256!=identity:
        raise ValueError("Executable SHA-256 differs from the qualified package")
    args.native.mkdir(mode=0o700)
    dump(args.native/"package.json",dict(sha256=identity))
    for group in GROUPS:
        mode=full_mode(report["groups"][group])
        subprocess.run([args.java,"-jar",args.jar,"gwas-sumstats-harmoniser","harmonise",
            "--sumstats",args.panel/(group+".tsv"),
            "--reference",args.panel/"panel-reference.vcf.gz","--palin-mode",mode,
            "--out",args.native/group],check=True)


def expectation(row,match,mode):
    """Values expected from source alleles, reference ALT/REF and full-cohort palindrome vote."""
    cls=match["class"]
    status=cls.partition("_")[0]
    accepted=status in {"forward","reverse","palindromic"}
    if status=="palindromic" and mode=="drop":
        accepted=False
    swap=cls.endswith("_swap")
    if status=="palindromic" and mode=="reverse":
        swap=not swap
    common={k:row[k] for k in ("standard_error","p_value","variant_id","source_row","study_group")}
    if not accepted:
        exp={k:"#NA" for k in SCIENTIFIC}
        exp.update(common)
        codes={9} if status=="palindromic" else {15,16} if cls=="multiple_compatible" else {15}
        return exp,codes,False
    exp=dict(row,**{"other_allele":match["reference_ref"],"effect_allele":match["reference_alt"],
                    "rsid":match["reference_rsid"]})
    for n in ("beta","z_score","odds_ratio","effect_allele_frequency"):
        if exp[n] in MISSING:
            exp[n]="#NA"
        elif swap:
            x=float(exp[n])
            exp[n]=str((1/x if n=="odds_ratio" else (1-x if x else 0) if n=="effect_allele_frequency" else -x))
    base={"forward":10,"reverse":12,"palindromic":5 if mode=="forward" else 7}[status]
    return exp,{base+int(swap)},True


def equal(field,a,b):
    if a in MISSING or b in MISSING:
        return a in MISSING and b in MISSING
    if field not in NUMBERS:
        return a==b
    return math.isclose(float(a),float(b),rel_tol=2e-12,abs_tol=0)


def check_group(args,group,study):
    mode=full_mode(study)
    rows=read_table(args.panel/(group+".tsv"),"source_row")
    exp=read_table(args.panel/(group+"-expected.tsv"),"source_row")
    java=read_table(args.native/group/"harmonised.tsv","source_row")
    upstream=read_table(args.original/group/"harmonised.tsv","source_row")
    if not set(rows)==set(exp)==set(java)==set(upstream):
        raise ValueError("Study row identities changed for "+group)
    metrics=defaultdict(Counter)
    differences=Counter()
    examples=[]
    for k,row in rows.items():
        wanted,codes,accepted=expectation(row,exp[k],mode)
        expected_class=exp[k]["class"]
        n=java[k];o=upstream[k]
        for key,good in (("original_code",int(o["hm_code"]) in codes),
                         ("native_code",int(n["hm_code"]) in codes),
                         ("native_original_code",n["hm_code"]==o["hm_code"])):
            metrics[key]["checked"]+=1
            metrics[key]["matched"]+=good
            if not good:
                differences[key]+=1
                if len(examples)<16:
                    examples.append(dict(source_row=k,expected_class=expected_class,field=key,native=n["hm_code"],
                                         original=o["hm_code"],expected=sorted(codes)))
        for field in (*SCIENTIFIC,"source_row","variant_id","study_group"):
            predicted=wanted[field]
            observed=(n[field],o[field])
            for label,val in zip(("native","original","native_original"),(n[field],o[field],n[field])):
                target=o[field] if label=="native_original" else predicted
                good=equal(field,target,val)
                # v1.1.12 safe_float changes exact zero beta/Z to the smallest normal double.
                if not good and accepted and field in {"beta","z_score"} and target not in MISSING and val not in MISSING:
                    if float(target)==0 and abs(float(val))==float.fromhex("0x1.0000000000000p-1022"):
                        metrics[label+"."+field]["upstream_zero_replacements"]+=1
                        good=True
                counter=metrics[label+"."+field]
                counter["checked"]+=1
                counter["matched"]+=good
                counter["expected_missing"]+=target in MISSING
                counter["observed_missing"]+=val in MISSING
                if not good:
                    differences[label+"."+field]+=1
                    if len(examples)<16:
                        examples.append(dict(source_row=k,expected_class=expected_class,field=label+"."+field,
                                             expected=target,native=observed[0],original=observed[1]))
    with (args.native/group/"counts.tsv").open() as f:
        counts=dict(csv.reader(f,delimiter="\t"))
    counts.pop("metric",None)
    with (args.original/group/"full-counts.tsv").open() as f:
        original_counts=dict(csv.reader(f,delimiter="\t"))
    for key in ("Forward strand variant","Reverse strand variant","Palindromic variant","No VCF record found",
                "Invalid variant for harmonisation","palin_mode","Full_ratio"):
        if key=="Full_ratio":
            same=math.isclose(float(counts[key]),float(original_counts[key]),rel_tol=1e-12)
        else:
            same=counts[key]==original_counts[key]
        if not same:
            differences["counts."+key]+=1
    expected_votes=Counter()
    for r in exp.values():
        status=r["class"].partition("_")[0]
        expected_votes[status if status in {"forward","reverse","palindromic"} else "unmatched"]+=1
    for category,metric in (("forward","Forward strand variant"),("reverse","Reverse strand variant"),
                            ("palindromic","Palindromic variant"),("unmatched","No VCF record found")):
        if int(counts[metric])!=expected_votes[category]:
            differences["source_counts."+category]+=1
    return dict(rows=len(rows),panel_classes=study["panel_classes"],expected_panel_votes=expected_votes,
                native_panel_votes=counts,original_panel_votes=original_counts,
                applied_palindrome_mode_from_all_released_rows=mode,
                harmonisation_codes=dict(Counter(r["hm_code"] for r in upstream.values())),
                comparisons=dict(sorted(metrics.items())),discrepancies=differences,first_discrepancies=examples)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",type=Path,required=True)
    p.add_argument("--native",type=Path,required=True)
    p.add_argument("--original",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--jar",type=Path)
    p.add_argument("--java",default="java")
    p.add_argument("--require-jar-sha256",help="Optionally require an exact release or validation package.")
    a=p.parse_args()
    scan=json.loads((a.panel/"STUDY-GENOMEWIDE.json").read_bytes())
    if a.jar:
        run_native(a,scan)
    if a.original:
        if not a.out: p.error("--out is required with --original")
        results={g:check_group(a,g,scan["groups"][g]) for g in GROUPS}
        complete=all(not r["discrepancies"] for r in results.values())
        identity=json.loads((a.native/"package.json").read_bytes())["sha256"]
        dump(a.out,dict(status="PASS" if complete else "DIFFERENCES",jar_sha256=identity,groups=results,
             total_panel_rows=sum(g["rows"] for g in results.values()),relative_numeric_tolerance=2e-12,
             absolute_numeric_tolerance=0,source_release="gwas-catalog/sumstats-harmoniser v1.1.12",
             scope="Stratified single-base rows in the four public post-meta-analysis releases. Reference alleles independently determine ALT effects and coordinate/allele exclusions. The full study orientation sets the policy for palindromic rows. The panel votes describe the ascertained sample."))
        if not complete: raise SystemExit("Comparison reported differences")
