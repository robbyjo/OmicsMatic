"""Compare all published P123 lead odds ratios, P values and intervals to the four releases."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import re
import statistics
import zipfile

from study_genomewide import ARCHIVE, GROUPS, dump, sheet_rows


JAPANESE = {
    "rs80079921":dict(pos=(6,32371887),a2="GA",alleles={"G","GA"},ci=(2.28,3.23),case_af=.169,control_af=.075),
    "rs2199759":dict(pos=(11,127543772),a2="T",alleles={"A","T"},ci=(1.35,1.86),case_af=.164,control_af=.112),
}


def japanese_rows(refs):
    found={}
    with zipfile.ZipFile(refs/ARCHIVE) as z:
        member,=[n for n in z.namelist() if n.endswith("/MS_GWAS_sumstats.Japanese_meta.hg19.tsv.gz")]
        with z.open(member) as stream,gzip.open(stream,"rt") as f:
            header=next(f).rstrip().split("\t")
            wanted={v["pos"]:k for k,v in JAPANESE.items()}
            for line in f:
                c,p,_,ea,other,_=line.split("\t",5)
                k=int(c),int(p)
                rs=wanted.get(k)
                if rs and {ea,other}==JAPANESE[rs]["alleles"]:
                    if rs in found:
                        raise ValueError("Repeated Japanese lead row")
                    found[rs]=dict(zip(header,line.rstrip().split("\t")))
                if k>max(wanted):break
    if set(found)!=set(JAPANESE):
        raise ValueError("Japanese lead missing in deposited data")
    return found


def source_cis(refs,g):
    if g=="Japanese": return {k:v["ci"] for k,v in JAPANESE.items()}
    result={}
    for r in sheet_rows(refs/"supplement.xlsx",{"European":2,"African":3,"CrossPop":4}[g]):
        if not re.fullmatch(r"rs[0-9]+",r.get("A","")): continue
        nums=re.findall(r"[0-9]+(?:\.[0-9]+)?",r["D"])
        if len(nums)!=3: raise ValueError("Unexpected published confidence interval")
        result[r["A"]]=tuple(map(float,nums[1:]))
    return result


def assess(refs,panel,g,japanese):
    leads=json.loads((panel/(g+"-leads.json")).read_bytes())
    with (panel/(g+".tsv")).open() as f:
        data={r["source_row"]:r for r in csv.DictReader(f,delimiter="\t")}
    cis=source_cis(refs,g)
    or_delta,p_delta,ci_delta=[],[],[]
    exceptions,case_control=[],{}
    for r in leads:
        rs=r["rsid"]
        source=japanese[rs] if g=="Japanese" else data[str(r["source_row"])]
        sign=1 if r["effect_is_table_A2"] else -1
        beta=sign*float(source["BETA" if g=="Japanese" else "beta"])
        se=float(source["SE" if g=="Japanese" else "standard_error"])
        predicted_ci=(math.exp(beta-1.959963984540054*se),math.exp(beta+1.959963984540054*se))
        ci_errors=tuple(abs(a-b) for a,b in zip(predicted_ci,cis[rs]))
        or_delta.append(r["absolute_or_difference"])
        p_delta.append(r["relative_p_difference"])
        ci_delta.extend(ci_errors)
        if r["absolute_or_difference"]>.0051 or r["relative_p_difference"]>.025 or max(ci_errors)>.0055:
            exceptions.append(dict(rsid=rs,reported_odds_ratio=r["reported_odds_ratio"],released_odds_ratio_in_A2=r["aligned_odds_ratio"],
                    reported_p=r["reported_p"],released_p=r["released_p"],reported_ci=cis[rs],ci_from_rounded_release=predicted_ci))
        if g=="Japanese":
            val=JAPANESE[rs]
            frequencies={}
            for key,field in (("case_af","EAF_case"),("control_af","EAF_ctrl")):
                x=float(source[field])
                af=x if sign==1 else 1-x
                frequencies[key]=dict(published=val[key],released_in_A2=af,absolute_difference=abs(af-val[key]))
            case_control[rs]=dict(table_effect_allele=val["a2"],released_effect_allele=source["EA"],reported_ci=cis[rs],
                                 reconstructed_ci=predicted_ci,published_odds_ratio=r["reported_odds_ratio"],
                                 released_odds_ratio_in_A2=r["aligned_odds_ratio"],published_p=r["reported_p"],released_p=r["released_p"],
                                 case_control_frequencies=frequencies)
    def summary(values,tol):
        return dict(checked=len(values),within_tolerance=sum(d<=tol for d in values),absolute_or_relative_tolerance=tol,
                    maximum_difference=max(values,default=None),median_difference=statistics.median(values) if values else None)
    return dict(published_leads=len(cis),matched_leads=len(leads),released_effect_allele_is_published_A2=sum(r["effect_is_table_A2"] for r in leads),
                absent_from_release=sorted(set(cis)-{r["rsid"] for r in leads}),
                odds_ratio=summary(or_delta,.0051),relative_p_difference=summary(p_delta,.025),ci_limits=summary(ci_delta,.0055),
                p_values_within_1e_12_relative=sum(x<=1e-12 for x in p_delta),exceptions=exceptions,japanese_table1=case_control)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--panel",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    jap=japanese_rows(a.refs)
    groups={g:assess(a.refs,a.panel,g,jap) for g in GROUPS}
    dump(a.out,dict(groups=groups,scope="Article Table 1 and Supplementary Tables 2–4 compared by hg19 position and unordered allele pair. The association effect is reported for A2. The full release supplies the reference effect allele, regression beta, SE, odds ratio and P value. Published confidence limits are independently reconstructed from the rounded beta and SE using a two-sided 95% Wald interval.",total_published=sum(r["published_leads"] for r in groups.values()),total_matched=sum(r["matched_leads"] for r in groups.values())))
