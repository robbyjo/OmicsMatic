#!/usr/bin/env python3
"""Audit CC-GWAS Supplementary Tables 39–43 and export aligned, rounded effect-only inputs."""
import argparse
import csv
import hashlib
import json
import math
import re
import statistics
from collections import Counter
from decimal import Decimal
from pathlib import Path

import openpyxl

SOURCE_SHA = "fd849f24da3744d8a57c40b16fb5afb6e1968d33a68544aa1c548c1509a6d765"
EXPECTED_OLS = 5e-8 / 91
EXACT_CUTOFF = 1e-4


def rows(book, table, start, stop):
    sheet = book["Suppl. Table " + str(table)]
    return [(i, row) for i, row in enumerate(sheet.values, 1) if start <= i <= stop]


def half_unit(value):
    """Half the final displayed place in a printed numerical string."""
    return float(Decimal(1).scaleb(Decimal(str(value)).as_tuple().exponent)) / 2


def parse_trait(value):
    match = re.fullmatch(r"([A-Z0-9]+) \(([\d,]+)/([\d,]+)\)", value)
    return match[1], int(match[2].replace(",", "")), int(match[3].replace(",", ""))


def correlation(x, y):
    a, b = statistics.mean(x), statistics.mean(y)
    xx, yy = [v - a for v in x], [v - b for v in y]
    return sum(u*v for u, v in zip(xx, yy)) / math.sqrt(sum(u*u for u in xx) * sum(v*v for v in yy))


def h2_observed(h2, prevalence):
    # Probit threshold density at 50/50 ascertainment, from CCGWAS 0.1.0.
    lo, hi = 0., 9.
    for _ in range(100):
        mid = (lo+hi) / 2
        if math.erfc(mid / math.sqrt(2)) / 2 > prevalence:
            lo = mid
        else:
            hi = mid
    z = math.exp(-mid**2 / 2) / math.sqrt(2*math.pi)
    return h2 * .25 * (z / (prevalence*(1-prevalence)))**2


def summarize(values):
    return {"n": len(values), "minimum": min(values), "median": statistics.median(values), "maximum": max(values)}


def effect_check(a, b, wa, wb, weight_half_unit, reported):
    beta = wa*float(a) + wb*float(b)
    observed = float(reported)
    # Each printed input and printed target may differ from the full-precision source
    # by half its final displayed place. K is the published chosen prevalence.
    uncertainties = [weight_half_unit*(abs(float(t))+half_unit(t)) + abs(w)*half_unit(t)
                     for w, t in [(wa, a), (wb, b)]]
    tolerance = half_unit(reported) + sum(uncertainties)
    return beta, abs(beta-observed), tolerance


def tsv(path, names, values):
    with path.open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(names)
        writer.writerows(values)


def audit(workbook, out):
    if hashlib.sha256(workbook.read_bytes()).hexdigest() != SOURCE_SHA:
        raise ValueError("Unexpected P035 supplement SHA-256")
    out.mkdir(exist_ok=False, parents=True)
    book = openpyxl.load_workbook(str(workbook), read_only=True, data_only=True)
    traits, pairs = {}, {}
    for i, r in rows(book, 39, 6, 80):
        a, na, ca = parse_trait(r[0])
        b, nb, cb = parse_trait(r[1])
        ka, kb = float(r[4])/100, float(r[7])/100
        for trait, values in [(a, (na,ca,ka)), (b, (nb,cb,kb))]:
            assert traits.setdefault(trait, values) == values
        pair = a+"_"+b
        assert pair not in pairs
        w1, w2 = map(float,r[11].split("/"))
        pairs[pair] = dict(row=i, n_snps=int(r[2].replace(",","")), k_a=ka, k_b=kb,
                           reported_rg=float(r[10]), ols_weights=[w1,w2],
                           loci=int(r[15]), specific=int(r[16]))
    matrix = rows(book, 40, 2, 15)
    names = matrix[0][1][1:14]
    excluded = []
    for i,(number, line) in enumerate(matrix[1:]):
        assert line[0]==names[i]
        for j in range(i+1, len(names)):
            pair = names[i]+"_"+names[j]
            if pair in pairs:
                assert int(line[j+1])==pairs[pair]["loci"]
                assert abs(float(matrix[j+1][1][i+1])-pairs[pair]["reported_rg"])<1e-12
            else:
                assert line[j+1]=="rg>0.8"
                excluded.append(pair)
    counter, specific, overlap = Counter(), Counter(), Counter()
    inputs, details, lead_keys = [], [], {}
    ols, exact, op, ep = [], [], [], []
    intervals = []
    trait_examples = {}
    for i,r in rows(book,41,4,415):
        pair, snp, pos = r[0],r[7],int(r[8])
        q = pairs[pair]
        beta_a,beta_b = r[12],r[15]
        wa,wb = q["ols_weights"]
        a,b = effect_check(beta_a,beta_b,wa,wb,.0005,r[18]), effect_check(beta_a,beta_b,1-q["k_a"],q["k_b"]-1,0,r[21])
        ols.append(a);exact.append(b);op.append(float(r[19]));ep.append(float(r[22]))
        intervals.append((int(r[1]),int(r[2]),int(r[3]),pair+"_"+str(r[1])+"_"+str(pos)))
        counter[pair]+=1; specific[pair]+= r[5]=="specific";overlap[r[5]]+=1
        key="{}_{}_{}".format(pair,r[1],pos)
        assert key not in lead_keys
        lead_keys[key]=(i,r[5])
        inputs.append([pair,snp,beta_a,beta_b,wa,wb,q["k_a"],q["k_b"]])
        details.append([i,pair,snp,r[1],pos,r[9],r[10],r[18],r[19],r[21],r[22],a[0],a[2],b[0],b[2]])
        if pair in ("BIP_SCZ","ASD_TS","ADHD_AN"):
            trait_examples.setdefault(pair,[]).append(dict(snp=snp,chr=str(r[1]),bp=pos,ea=r[9],nea=r[10],
                beta_a=float(beta_a),p_a=float(r[13]),beta_b=float(beta_b),p_b=float(r[16]),ols_beta=float(r[18]),
                ols_p=float(r[19]),exact_beta=float(r[21]),exact_p=float(r[22])))
    assert all(q["loci"]==counter[p] and q["specific"]==specific[p] for p,q in pairs.items())
    group_items, group_sizes, group_keys = [], [], []
    n_specific_groups, n_exclusive = 0, 0
    for i,r in rows(book,42,3,111):
        members=[x.strip() for x in r[2].split(",")]
        group_sizes.append(len(members))
        assert all(x.split("_")[2]==str(r[0])for x in members)
        group_items.extend(members)
        group_keys.append(set(members))
        n_exclusive += all(lead_keys.get(x,(None,None))[1]=="specific" for x in members)
        n_specific_groups+=any(lead_keys.get(x,(None,None))[1]=="specific" for x in members)
    merged = []
    for chrom, left, right, key in sorted(intervals):
        if merged and merged[-1][0]==chrom and left <= merged[-1][2]+100000:
            merged[-1][2]=max(merged[-1][2],right)
            merged[-1][3].add(key)
        else:
            merged.append([chrom,left,right,{key}])
    group_map = [[i for i, (_,_,_,keys) in enumerate(merged) if keys.intersection(printed)]
                 for printed in group_keys]
    interval_match = dict(distance_bp=100000, count=len(merged),
        total_members=sum(len(keys) for _,_,_,keys in merged),
        unique_printed_groups_with_single_overlap=sum(len(x)==1 for x in group_map),
        printed_and_merged_sets_equal=sum(any(printed==row[3] for row in merged) for printed in group_keys),
        distinct_unions_hit=len(set(i for g in group_map for i in g)),
        all_specific=sum(all(lead_keys[k][1]=="specific" for k in keys) for _,_,_,keys in merged))
    distance, rg, inferred, per_pair = [], [], [], {}
    for i,r in rows(book,43,3,80):
        a,b=r[:2];ha,hb,ka,kb,c,f=map(float,r[2:8])
        oa=h2_observed(ha,ka)*(1-ka)**2;ob=h2_observed(hb,kb)*(1-kb)**2
        numerator=oa+ob-2*c*math.sqrt(oa*ob)
        distance.append(f);rg.append(c);inferred.append(numerator/f)
        p=a+"_"+b
        per_pair[p]=dict(row=i,h2_a=ha,h2_b=hb,k_a=ka,k_b=kb,rg=c,Fst=f,m_implied=numerator/f)
    assert len(per_pair)==78 and set(pairs)|set(excluded)==set(per_pair)
    assert set(names)==set(traits) and len(counter)==sum(q['loci']>0 for q in pairs.values())
    def concordance(x):
        return dict(printed_precision_agree=sum(d<=t+1e-16 for _,d,t in x),max_abs_difference=max(d for _,d,_ in x),
                    max_ratio_to_rounding_bound=max(d/t for _,d,t in x))
    result=dict(workbook_sha256=SOURCE_SHA,report="P035", genome_build="GRCh37/hg19", tested_pairs=len(pairs),
        eligible_diagnoses=len(traits),pair_matrix_compared=len(pairs),excluded_pairs=excluded,
        nonzero_pairs=len(counter),tested_zero_hit_pairs=len(pairs)-len(counter),source_39_pair_snps=summarize([q["n_snps"]for q in pairs.values()]),
        lead_rows=len(details),distinct_leads=len(set(row[2]for row in details)),scz_leads=sum(n for p,n in counter.items()if "SCZ" in p.split("_")),
        pair_specific_leads=sum(specific.values()),published_specificity_categories=dict(overlap),
        groups_42=len(group_sizes),group_sizes=dict(Counter(group_sizes)),group_mentions=len(group_items),
        unique_42_keys=len(set(group_items)),repeated_42_keys={k:v for k,v in Counter(group_items).items()if v>1},
        keys_41_absent_in_42=sorted(set(lead_keys)-set(group_items)),keys_42_absent_in_41=sorted(set(group_items)-set(lead_keys)),
        groups_containing_specific_rows=n_specific_groups,groups_exclusively_specific=n_exclusive,
        position_based_union=interval_match,threshold_test=dict(ols=EXPECTED_OLS, exact=EXACT_CUTOFF,
            ols_pass=sum(v<EXPECTED_OLS for v in op), exact_pass=sum(v<EXACT_CUTOFF for v in ep),
            joint_pass=sum(x<EXPECTED_OLS and y<EXACT_CUTOFF for x,y in zip(op,ep)),
            largest_ols_p=max(op),largest_exact_p=max(ep)), effect_agreement=dict(ols=concordance(ols),exact=concordance(exact)),
        table43=dict(rows=len(rg),pearson_r_fst_rg=correlation(distance,rg),implied_m_from_rounded_parameters=summarize(inferred),
                     estimated_m_method="Source 50:50 observed-scale SNP heritabilities; solve m from the printed Fst, rounded h2, K and rg. This is an inference.",
                     included_pairs_over_point_eight={p:q["rg"] for p,q in per_pair.items() if q["rg"]>.8 and p in pairs},
                     excluded_full_rg={p:per_pair[p]["rg"]for p in excluded}),
        representative_pairs={p:dict(table39=pairs[p],table43=per_pair[p],leads=v)for p,v in trait_examples.items()})
    tsv(out/"contrast-input.tsv",["pair","SNP","A1A0_beta","B1B0_beta","OLS_weight_A","OLS_weight_B","K_A1A0","K_B1B0"],inputs)
    tsv(out/"published-leads.tsv",["excel_row","pair","SNP","CHR","BP","EA","NEA","published_OLS","published_P_OLS","published_Exact","published_P_Exact","recalculated_OLS","OLS_rounding_bound","recalculated_Exact","Exact_rounding_bound"],details)
    tsv(out/"fst-input.tsv",["pair","h2_a","h2_b","k_a","k_b","rg","Fst","inferred_m"],[[p,*[q[k] for k in ("h2_a","h2_b","k_a","k_b","rg","Fst","m_implied")]]for p,q in per_pair.items()])
    (out/"workbook-results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:result[k]for k in ["lead_rows","groups_42","unique_42_keys","pair_specific_leads","threshold_test","effect_agreement","table43"]},indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    audit(args.workbook,args.out)
