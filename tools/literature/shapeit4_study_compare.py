"""Check genotype and switch concordance on the single-block public chr22 controls."""
import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path


def read_vcf(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path,"rt") as source:
        for line in source:
            if line.startswith("#CHROM"):
                yield line.rstrip().split("\t")[9:]
            elif not line.startswith("#"):
                row = line.rstrip().split("\t")
                yield (row[0],row[1],row[3],row[4]),[v.split(":",1)[0] for v in row[9:]]


def compare(estimate,truth,software_summary=None):
    est,ref = read_vcf(estimate),read_vcf(truth)
    names,tests = next(est),next(ref)
    cols = [names.index(s) for s in tests]
    lookup = dict(est)
    stats = Counter()
    last = [None]*len(tests)
    per_sample = [Counter() for s in tests]
    for key,true in ref:
        assert key in lookup
        for i,(v,j) in enumerate(zip(true,cols)):
            predicted = lookup[key][j]
            sample = per_sample[i]
            sample["matched_calls"] += 1
            if "." in predicted+v:
                sample["missing_genotypes"] += 1
                continue
            sample["paired_genotypes"] += 1
            if sorted(predicted.replace("|","/")) != sorted(v.replace("|","/")):
                sample["discordant_genotypes"] += 1
                continue
            sample["concordant_genotypes"] += 1
            if v[0] == v[-1]:
                continue
            sample["concordant_heterozygotes"] += 1
            if "|" not in predicted or "|" not in v:
                continue
            orientation = predicted[0] == v[0]
            sample["phased_heterozygotes"] += 1
            if last[i] is None:
                sample["phase_blocks"] += 1
            else:
                sample["switch_opportunities"] += 1
                sample["switch_errors"] += orientation != last[i]
            last[i] = orientation
    for sample in per_sample:
        stats.update(sample)
    if software_summary:
        with software_summary.open() as f:
            row = next(csv.DictReader(f,delimiter="\t"))
        metrics = ["matched_calls","missing_genotypes","paired_genotypes","concordant_genotypes",
                   "discordant_genotypes","concordant_heterozygotes","phased_heterozygotes",
                   "phase_blocks","switch_opportunities","switch_errors"]
        for label in metrics:
            assert int(row[label]) == stats[label], (label,stats[label],row[label])
        with (software_summary.parent/"samples.tsv").open() as f:
            individual = {row["sample"]:row for row in csv.DictReader(f,delimiter="\t")}
        for name,sample in zip(tests,per_sample):
            for label in metrics:
                assert int(individual[name][label]) == sample[label]
    return dict(individuals=len(tests),counts=stats,rate=stats["switch_errors"]/stats["switch_opportunities"],
                packaged_evaluator_checked=software_summary is not None)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("estimated",type=Path)
    p.add_argument("truth",type=Path)
    p.add_argument("--summary",type=Path)
    args=p.parse_args()
    print(json.dumps(compare(args.estimated,args.truth,args.summary),indent=2))
