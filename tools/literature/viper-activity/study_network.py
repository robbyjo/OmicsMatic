"""Score the TCGA PAAD component of the unperturbed GLS versus MOS contrast."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
from statistics import NormalDist, correlation

from study_signatures import checksum, normal_ranks

CROSSWALK_SHA = "9cbd298a45cf80561ef728f4ae234a101ad4fabe874c83c6f3db776296ed09dd"
EDGES_SHA = "8e6e0803d201f0129e14771ea57ffb562ec1e7281ee99de2932c7e5bfe02a149"


def pairs(path):
    with path.open() as f:
        rows = csv.reader(f, delimiter="\t")
        next(rows)
        result = {}
        for name, value in rows:
            if name in result or not name:
                raise ValueError("Unexpected identifier: " + name)
            result[name] = float(value)
    return result


def rank(values):
    ranked = {}
    start = 1
    for _, block in itertools.groupby(sorted(values, key=values.get), key=values.get):
        keys = list(block)
        for k in keys:
            ranked[k] = start + (len(keys)-1)/2
        start += len(keys)
    return ranked


def mixed_scores(expression, regulons, minimum=25):
    prob = {k: v/(len(expression)+1) for k,v in rank(expression).items()}
    tail = {k: abs(2*v-1) for k,v in prob.items()}
    center = (1-max(tail.values()))/2
    inverse = NormalDist().inv_cdf
    signed = {k:inverse(v) for k,v in prob.items()}
    unsigned = {k:inverse(v+center) for k,v in tail.items()}
    out = {}
    removed = []
    for reg, targets in regulons.items():
        hits = [(k,m,w) for k,m,w in targets if k in expression]
        if len(hits)<minimum:
            removed.append(reg)
            continue
        denom = sum(w for _,_,w in hits)
        max_weight = max(w for _,_,w in hits)
        a = sum(m*w*signed[k] for k,m,w in hits)/denom
        b = sum((1-abs(m))*w*unsigned[k] for k,m,w in hits)/denom
        sign = -1 if a<0 else 1
        es = sign*(abs(a)+max(0,b))
        out[reg] = {"es":es, "nes":es*math.sqrt(sum((w/max_weight)**2 for _,_,w in hits)),
                    "overlapping_targets":len(hits)}
    return out, removed


def prepare(projection, figure, contrast, out):
    out.mkdir()
    crosswalk = projection/"symbol-entrez.tsv"
    edges = projection/"regulon50.tsv"
    if checksum(crosswalk)!=CROSSWALK_SHA or checksum(edges)!=EDGES_SHA:
        raise ValueError("Unexpected PAAD projection or human identifier mapping")
    bulk = pairs(figure/"bulk.tsv")
    mapping = defaultdict(set)
    with crosswalk.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["ENTREZID"]:
                mapping[row["SYMBOL"]].add(row["ENTREZID"])
    reverse = Counter(g for ids in mapping.values() for g in ids)
    resolved = {sym:next(iter(ids)) for sym,ids in mapping.items()
                if sym in bulk and len(ids)==1 and reverse[next(iter(ids))]==1}
    keep = set(resolved.values())
    regulons = defaultdict(list)
    with edges.open() as stream, (out/"regulon.tsv").open("x") as dest:
        dest.write(stream.readline())
        for line in stream:
            _, regulator, target, mode, weight = line.rstrip().split("\t")
            if regulator in keep:
                regulons[regulator].append((target,float(mode),float(weight)))
                dest.write(line)
    e = pairs(contrast)
    if not e or not all(math.isfinite(x) for x in e.values()):
        raise ValueError("Use a finite baseline expression signature")
    (out/"expression.tsv").write_bytes(contrast.read_bytes())
    estimates, removed = mixed_scores(e,regulons)
    symbols = {v:k for k,v in resolved.items()}
    mapped = {symbols[k]:v["nes"] for k,v in estimates.items()}
    included = {k:bulk[k] for k in mapped}
    a,b = rank(included),rank(mapped)
    coefficient = correlation([a[k] for k in sorted(a)], [b[k] for k in sorted(a)])
    z = normal_ranks(mapped)
    order = sorted(bulk,key=lambda g:(bulk[g],g))
    selected = [(g,-1) for g in order[:50]] + [(g,1) for g in order[-50:]]
    hits = [(g,sign) for g,sign in selected if g in z]
    enrichment = sum(s*z[g] for g,s in hits)/math.sqrt(len(hits))
    with (out/"expected.tsv").open("x") as f:
        f.write("regulator\tes\tnes\toverlapping_targets\n")
        for reg, rec in estimates.items():
            f.write(f"{reg}\t{rec['es']:.17g}\t{rec['nes']:.17g}\t{rec['overlapping_targets']}\n")
    report = dict(contrast_sha256=checksum(contrast),expression_features=len(e),network="single TCGA PAAD 1.14.0",
                  expression_universe="All finite contrast genes; eset.filter=FALSE; method=none; minimum overlap 25",
                  max_targets=50,pruned_network_sha256=EDGES_SHA,crosswalk_sha256=CROSSWALK_SHA,
                  pruned_selected_edge_sha256=checksum(out/"regulon.tsv"),independent_expected_sha256=checksum(out/"expected.tsv"),
                  published_symbols=len(bulk),symbols_with_unambiguous_entrez=len(resolved),
                  selected_regulators_in_network=len(regulons),scored_regulators=len(estimates),
                  edges_for_selected_regulators=sum(len(r) for r in regulons.values()),
                  excluded_mapping_count=len(bulk)-len(resolved),unmapped_or_ambiguous_symbols=sorted(set(bulk)-set(resolved)),
                  excluded_for_insufficient_targets=len(removed),spearman_against_patient_bulk=coefficient,
                  top50_each_patient_signature_test=dict(targets_present=len(hits),missing=[g for g,_ in selected if g not in z],
                                                        nes=enrichment,two_sided_normal_p=math.erfc(abs(enrichment)/math.sqrt(2))))
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("projection","figure","contrast","out"):
        p.add_argument(arg,type=Path)
    args = p.parse_args()
    result=prepare(args.projection,args.figure,args.contrast,args.out)
    with (args.out/"paad-inputs.json").open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
