"""Audit all original PanglaoDB_Augmented_2021 Enrichr output rows against Table S11."""
import argparse
from collections import Counter
import csv
import io
import json
import math
from pathlib import Path
import zipfile


def independently_map_overlaps(args, printed):
    def tsv(path):
        with path.open() as src: return list(csv.DictReader(src,delimiter="\t"))
    genes={row["rsid"]:row["gene"] for row in tsv(args.mapping)}
    selections={r["factor"]:int(r["top_snps"]) for r in tsv(args.selection)}
    scores={f:[] for f in selections}
    with args.loadings.open() as src:
        header=src.readline().split()
        columns={f:header.index("U"+f) for f in selections}
        for line in src:
            row=line.split()
            for f,idx in columns.items():scores[f].append((abs(float(row[idx])),row[0]))
    factor_genes={}
    for f,count in selections.items():
        ranked=sorted(scores[f],reverse=True)
        if ranked[count-1][0]<=ranked[count][0]:raise ValueError("Ambiguous score cutoff")
        factor_genes["F"+f]={genes[snp] for _,snp in ranked[:count]}
    markers={l.split("\t")[0]:set(l.split("\t")[2:]) for l in args.markers.read_text().splitlines()}
    for (factor,term),row in printed.items():
        if factor_genes[factor] & markers[term]!=set(row["Genes"].split(",")):
            raise ValueError("Reconstructed marker overlap disagrees: "+str((factor,term)))
    return len(printed)


def main(args):
    cols = ["P-value", "Odds ratio", "Combined score", "Adjusted p-value"]
    with args.table.open() as stream:
        printed = {(r["Factor"],r["Term name"]):r for r in csv.DictReader(stream,delimiter="\t")}
    source = {}
    with zipfile.ZipFile(args.zenodo) as archive:
        for f in [4,11,23]:
            name = f"GLEANR_analysis_results/PanUKBB_137_trait_analysis/GLEANR/enrichr_enrichments/F{f}.joined_enrichments.txt"
            with archive.open(name) as raw, io.TextIOWrapper(raw) as text:
                for row in csv.reader(text):
                    if row[7]=="PanglaoDB_Augmented_2021":
                        key = (f"F{f}", row[1])
                        if key in source: raise ValueError(key)
                        source[key] = row
    if source.keys()!=printed.keys(): raise ValueError("Original and published row identities differ")
    diffs = {c:0.0 for c in cols}
    complete = 0
    for key, raw in source.items():
        item = printed[key]
        if int(item["Rank"])!=int(raw[0]) or set(item["Genes"].split(","))!=set(raw[6].split(",")):
            raise ValueError(key)
        for index, field in enumerate(cols, 2):
            actual, reported = float(raw[index]), float(item[field])
            if not math.isclose(actual,reported,rel_tol=1e-13,abs_tol=1e-300):
                raise ValueError((key,field,actual,reported))
            diffs[field] = max(diffs[field],abs(actual-reported)/max(abs(actual),1e-300))
        complete += 1
    out={"status":"PASS","complete_rows":complete,"numeric_fields_compared":len(cols)*complete,
         "ranks_and_overlap_memberships_reproduced":complete,"independent_full_library_symbol_overlaps_matched":independently_map_overlaps(args,printed),"counts_by_factor":dict(Counter(k[0] for k in source)),
         "maximum_relative_differences":diffs,"source_library":"PanglaoDB_Augmented_2021",
         "distinct_analysis":"Enrichr odds ratios/P values from Table S11. The Bayesian figure uses primary PanglaoDB."}
    args.out.write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for x in ("zenodo","table","mapping","loadings","selection","markers","out"): p.add_argument("--"+x,type=Path,required=True)
    main(p.parse_args())
