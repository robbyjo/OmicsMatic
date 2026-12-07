"""Audit study-released matched curves, fixed-recall rows, pairwise tests and supplementary matches."""
import argparse
from collections import Counter,defaultdict
import csv
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile


def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def num(v):
    return float("nan") if v in {"NA","NaN",""} else float(v)


def s4(path):
    groups=defaultdict(set)
    with zipfile.ZipFile(path) as f:
        ss=["".join(v.text or "" for v in n.iter() if v.tag.endswith("}t")) for n in ET.fromstring(f.read("xl/sharedStrings.xml"))]
        for row in ET.fromstring(f.read("xl/worksheets/sheet4.xml")).findall(".//{*}row"):
            r={re.match(r"[A-Z]+",v.get("r")).group():(ss[int(v.findtext("{*}v"))] if v.get("t")=="s" else v.findtext("{*}v","")) for v in row.findall("{*}c")}
            if r.get("D") not in {"fine_grained","coarse_grained"}:continue
            groups[r["D"]].update((r["A"],t.strip()) for t in r["B"].split(","))
    return groups


def main(a):
    matches=s4(a.workbook);report={};overall=Counter()
    for scope in ["fine","coarse"]:
        root=a.records/(scope+"_grained_analysis")
        data=table(root/"allMatchedEnrichments.tsv")
        observed={(r["Biosample"],r["GTExTissue"]) for r in data}
        supplemental=matches[scope+"_grained"]
        stats=Counter();curves={}
        for file in sorted((root/"enrichmentRecall").glob("*.tsv")):
            tissue=file.stem.split(".GTExTissue")[-1];ls=table(file);curves[tissue]=defaultdict(list)
            stats["curve_tables"]+=1
            for r in ls:
                stats["curve_rows"]+=1;curves[tissue][r["key"]].append(r)
                n,over,link=[num(r[k]) for k in ["total.variants","nVariantGenePairsOverlappingEnhancers","nVariantsOverlappingEnhancersCorrectGene"]]
                for k,x,d in [("recall.total",over,n),("recall.linking",link,n),("correctGene.ifOverlap",link,over)]:
                    exp=x/d if d else math.nan;y=num(r[k])
                    if math.isfinite(exp) and math.isfinite(y):
                        if not math.isclose(exp,y,abs_tol=3e-15,rel_tol=3e-15):raise ValueError((k,r["key"],exp,y))
                        stats["finite_curve_recall_statistics"]+=1
                    elif math.isnan(exp) and math.isnan(y):stats["missing_curve_recall_statistics"]+=1
                    else:raise ValueError("Nonfinite class mismatch "+str((exp,y)))
        pair_max_abs=0;pair_max_adjust_abs=0;unavailable=[];divergent=[]
        for file in sorted((root/"enrichmentAtRecall").glob("enrichments.*.tsv")):
            target_text,tissue=re.match(r"enrichments.Recall(\d+[.]\d+).GTExTissue(.+)[.]tsv",file.name).groups()
            target=float(target_text); rows=table(file);stats["fixed_tables"]+=1
            if rows==[{"x":"Fewer than two predictors achieve this recall."}]:
                pairfile=file.with_name(file.name.replace("enrichments.","pairwiseComparisons.",1))
                assert table(pairfile)==rows
                stats["insufficient_predictors_placeholders"]+=1
                if tissue not in curves:unavailable.append([tissue,target,0])
                continue
            stats["fixed_rows"]+=len(rows)
            if tissue not in curves:unavailable.append([tissue,target,len(rows)])
            for r in rows:
                if tissue not in curves:continue
                candidates=[v for v in curves[tissue].get(r["key"],[]) if math.isfinite(num(v["recall.linking"]))]
                chosen=[v for v in candidates if v["threshold"]==r["threshold"]]
                if not chosen:
                    stats["fixed_rows_without_selected_threshold_in_curve"]+=1;continue
                diff=min(abs(num(v["recall.linking"])-target) for v in candidates)
                mine=abs(num(chosen[0]["recall.linking"])-target)
                if mine>diff+1e-13 or mine>0.1*target+1e-13:
                    divergent.append([tissue,target,r["key"]]);continue
                for k in ["enrichment","SE_log_enr","recall.linking","nVariantsOverlappingEnhancersCorrectGene"]:
                    if chosen[0][k]!=r[k]:raise ValueError("Curve point mismatched "+k)
                stats["fixed_rows_at_nearest_admissible_recall"]+=1
            pairfile=file.with_name(file.name.replace("enrichments.","pairwiseComparisons.",1))
            pairs=table(pairfile);groups={r["key"]:r for r in rows}
            assert len(groups)==len(rows) and len(pairs)==len(rows)*(len(rows)-1)//2
            stats["pairwise_tables"]+=1;stats["pairwise_tests"]+=len(pairs)
            for pair in pairs:
                v,w=groups[pair["group1"]],groups[pair["group2"]]
                z=(math.log(num(v["enrichment"]))-math.log(num(w["enrichment"])))/math.hypot(num(v["SE_log_enr"]),num(w["SE_log_enr"]))
                p=math.erfc(abs(z)/math.sqrt(2));padj=min(1,p*len(pairs))
                pair_max_abs=max(pair_max_abs,abs(p-num(pair["p"])))
                pair_max_adjust_abs=max(pair_max_adjust_abs,abs(padj-num(pair["p_adjust"])))
                if (padj<.05)!=(pair["significant"]=="TRUE"):raise ValueError("Pairwise conclusion mismatch")
        headline={}
        if scope=="fine":
            for model in ["scE2G_multiome","ScenicPlus"]:
                r=next(r for ls in curves["AllMatches"].values() for r in ls if r["method"]==model and r["threshold"]==r["score_threshold"])
                headline[model]={k:num(r[k]) for k in ["threshold","enrichment","recall.linking"]}
            top=sorted(table(root/"enrichmentAtRecall/enrichments.Recall0.1.GTExTissueAllMatches.tsv"),key=lambda r:-num(r["enrichment"]))
            p=next(r for r in table(root/"enrichmentAtRecall/pairwiseComparisons.Recall0.1.GTExTissueAllMatches.tsv") if {r["group1"],r["group2"]}=={top[0]["key"],top[1]["key"]})
            headline["fixed_10pct_best_vs_second"]={"methods":[r["method"] for r in top[:2]],"observed_recalls":[num(r["recall.linking"]) for r in top[:2]],"enrichments":[num(r["enrichment"]) for r in top[:2]],"published_adjusted_p":num(p["p_adjust"])}
        if max(pair_max_abs,pair_max_adjust_abs)>1e-10:raise ValueError("Large pairwise difference")
        report[scope]={"supplementary_cell_types":len({k[0] for k in supplemental}),"supplementary_tissues":len({k[1] for k in supplemental}),"supplementary_matches":len(supplemental),"published_matched_table_pairs":len(observed),"supplement_only_pairings":sorted(supplemental-observed),"published_only_pairings":sorted(observed-supplemental),
                     "counts":dict(stats),"fixed_table_curve_unavailable":unavailable,"nonnearest_or_outside_tolerance":divergent,"pvalues_max_abs_error":pair_max_abs,"adjusted_pvalues_max_abs_error":pair_max_adjust_abs,"headline":headline}
        overall.update(stats)
    a.out.write_text(json.dumps({"status":"PASS","release_commit":"8096f6548b112f97f0f2eb739f25c6c9dbdba8b4","overall":dict(overall),"resolutions":report},indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["records","workbook","out"]:p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
