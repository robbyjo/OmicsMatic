"""Compare packaged pycisTarget tables against results from a separate original API call."""
import argparse
import collections
import csv
import json
import math
from itertools import zip_longest
from pathlib import Path


def rows(folder, name):
    with (folder / (name + ".tsv")).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def multiset(items, fields):
    return collections.Counter(tuple(row[k] for k in fields) for row in items)


def compare(a, b):
    result = {}
    for name, fields_a, fields_b in [
        ("mapping", ["Target", "Query"], ["Target", "Query"]),
        ("motif-hits", ["space", "motif", "region"], ["space", "key", "region"]),
        ("cistromes", ["space", "cistrome", "region"], ["space", "key", "region"])]:
        with (a / (name+".tsv")).open(newline="") as fa, (b / (name+".tsv")).open(newline="") as fb:
            aa,bb = csv.DictReader(fa,delimiter="\t"),csv.DictReader(fb,delimiter="\t")
            if name=="mapping":
                pairs = multiset(aa,fields_a)
                if pairs != multiset(bb,fields_b):
                    raise ValueError("Target-database mappings disagree")
                count = sum(pairs.values())
            else:
                # Both exporters write groups in source space order, then sort keys and
                # members. Stream potentially millions of motif and cistrome hits.
                count = 0
                for ra,rb in zip_longest(aa,bb):
                    if ra is None or rb is None or tuple(ra[k] for k in fields_a)!=tuple(rb[k] for k in fields_b):
                        raise ValueError(name+" memberships disagree at row "+str(count+1))
                    count+=1
            result[name+"_rows"]=count
    x, y = rows(a, "enrichment"), rows(b, "enrichment")
    xp = {row["motif"]:row for row in x}
    yp = {row["motif"]:row for row in y}
    if xp.keys() != yp.keys() or len(x) != len(xp) or len(y) != len(yp):
        raise ValueError("Enriched motif identifiers disagree or duplicate")
    result["enriched_motifs"] = len(x)
    worst = 0
    for motif in xp:
        for f in ["NES","AUC","Rank_at_max","Log2FC","Adjusted_pval","Mean_fg","Mean_bg"]:
            if f in xp[motif]:
                a_val,b_val = float(xp[motif][f]), float(yp[motif][f])
                if not math.isclose(a_val,b_val,rel_tol=1e-10,abs_tol=1e-12):
                    raise ValueError("Numerical mismatch at " + motif + "/" + f)
                worst = max(worst,abs(a_val-b_val))
        for f in ["Direct_annot","Orthology_annot"]:
            if set(xp[motif][f].split(", ")) != set(yp[motif][f].split(", ")):
                raise ValueError("TF annotation mismatch at " + motif)
    result["largest_enrichment_absolute_difference"] = worst
    result["verified_fields"] = ["motifs","numerical enrichment","direct and orthology annotations",
                                 "target-database mapping","motif hits","cistromes"]
    return result


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--packaged",type=Path,required=True)
    parser.add_argument("--direct",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    options=parser.parse_args()
    report=compare(options.packaged, options.direct)
    with options.out.open("x") as dest:
        json.dump(report,dest,indent=2)
        dest.write("\n")
