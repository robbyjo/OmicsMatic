"""Compare raw pedigree transmissions with finite-chromosome Poisson inheritance expectations."""
import argparse
import csv
import hashlib
import json
import math
import re
import statistics
from collections import defaultdict
from pathlib import Path

from inheritance_inputs import CLASSES, COLL, CUTS, LENGTHS, LINE, REPS, SEED, design


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def survival(kind, state, t):
    """Stationary probability of covering [0,t] and surviving tract-entry rate, per Morgan."""
    if kind in LINE:
        rate = LINE.index(kind)
        prob = 2.0 ** (-rate)
    elif kind == "half":
        rate, prob = 2, 0.5
    elif kind == "sib" and state in ("IBD1", "IBD2"):
        rate, prob = 4, (0.5 if state == "IBD1" else 0.25)
    else:
        # Two transient substates inside a shared tract.
        if kind == "sib":
            prob, flux = 0.75, 1.0
            a, b, c, d = -4, 2, 4, -4
        else:
            extra = COLL.index(kind)
            prob = 0.5 ** (extra + 1)
            flux = prob * (2.5 + extra)
            a, b, c, d = -5-extra, 2, 2, -4-extra
        mid = (a + d) / 2
        gap = math.sqrt(((a-d) / 2) ** 2 + b*c)
        hi, lo = mid + gap, mid - gap
        p_hi = (-flux - lo*prob) / (hi-lo)
        slow = p_hi * math.exp(hi*t)
        fast = (prob-p_hi) * math.exp(lo*t)
        return slow + fast, -hi*slow - lo*fast
    occupied = prob * math.exp(-rate*t)
    return occupied, rate * occupied


def expectation(kind, state, cutoff):
    t = cutoff / 100
    h, entries = survival(kind, state, t)
    count = total = 0.0
    for cm in LENGTHS:
        if cm > cutoff:
            length = cm / 100
            count += h + (length-t)*entries
            total += 100 * (length*h + t*(length-t)*entries)
    return count, total


def source_segments(path):
    regex = re.compile(r"([A-Za-z]+)([0-9]+)_(.+)")
    target = {kind: sorted(design(kind)[-1]) for kind in CLASSES}
    with path.open() as f:
        for line in f:
            id1,id2,chrom,bp1,bp2,state,start,end,span = line.split()
            a, b = regex.fullmatch(id1), regex.fullmatch(id2)
            if a is None or b is None or a.groups()[:2] != b.groups()[:2]:
                raise ValueError("Unknown family identity in original output")
            kind, rep, suffix = a.groups()
            if sorted([suffix,b.group(3)]) == target[kind]:
                yield (kind,int(rep),int(chrom)),(int(bp1),int(bp2),state,float(start),float(end))


def java_segments(path):
    targets = {tuple(kind+"_"+s for s in design(kind)[1]): kind for kind in CLASSES}
    with path.open(encoding="utf8", newline="") as f:
        for row in csv.DictReader(f,delimiter="\t"):
            key = (targets[row["id1"],row["id2"]], int(row["replicate"]), int(row["chromosome"]))
            yield key,(int(row["start_bp"]),int(row["end_bp"]),row["state"],
                       float(row["start_cm"]),float(row["end_cm"]))


def lengths(rows, merged):
    result = []
    last = None
    for b1,b2,state,lo,hi in sorted(rows):
        if last is not None and b1 <= last[1]:
            raise ValueError("Overlapping raw truth intervals")
        if last is not None and b1 == last[1]+1 and (merged or last[2] == state):
            last = (last[0],b2,state,last[3],hi)
        else:
            if last is not None:
                result.append(last[4]-last[3])
            last = (b1,b2,state,lo,hi)
    if last is not None:
        result.append(last[4]-last[3])
    return result


def check_mean(values, target, floor):
    mean = statistics.mean(values)
    se = statistics.stdev(values) / math.sqrt(len(values))
    difference = mean - target
    return {"observed": mean, "expected": target, "mc_se": se,
            "standard_errors": difference/se if se else None,
            "within_tolerance": abs(difference) <= 6*se + floor}


def evaluate(path, engine):
    by_pair = defaultdict(list)
    parser = source_segments if engine == "upstream" else java_segments
    for key, interval in parser(path):
        kind, rep, ch = key
        b1,b2,state,lo,hi = interval
        if not (1 <= rep <= REPS and 1 <= ch <= len(LENGTHS) and 1 <= b1 <= b2 and
                0 <= lo <= hi <= LENGTHS[ch-1]+1e-6 and state in ("IBD1","IBD2")):
            raise ValueError(f"Invalid segment {key} {interval}")
        if kind != "sib" and state == "IBD2":
            raise ValueError(f"IBD2 impossible in this pedigree {kind}")
        by_pair[key].append(interval)
    output = {}
    failures = []
    for kind in CLASSES:
        output[kind] = {}
        for state in (("occupied","IBD1","IBD2") if kind == "sib" else ("occupied",)):
            runs = []
            for rep in range(1, REPS+1):
                lengths_cm = []
                for ch in range(1, len(LENGTHS)+1):
                    rows = by_pair.get((kind,rep,ch), ())
                    active = rows if state == "occupied" else [r for r in rows if r[2] == state]
                    lengths_cm.extend(lengths(active, state == "occupied"))
                runs.append(lengths_cm)
            values = {}
            for cutoff in CUTS:
                included = [[x for x in row if x > cutoff] for row in runs]
                n, total = expectation(kind, state, cutoff)
                checks = {"segments": check_mean([len(x) for x in included], n, 1e-5),
                          "sum_cm": check_mean([sum(x) for x in included], total, 0.002)}
                values[str(cutoff)] = checks
                failures.extend([f"{kind}/{state}/{cutoff}/{k}" for k,v in checks.items() if not v["within_tolerance"]])
            output[kind][state] = values
    return {"engine":engine, "segment_file_sha256":digest(path), "checks":output,
            "total": sum(len(rows)*2 for states in output.values() for rows in states.values()),
            "failed":failures}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--segments", type=Path, required=True)
    p.add_argument("--engine", choices=("upstream","java"), required=True)
    p.add_argument("--executable", type=Path, required=True)
    p.add_argument("--inputs", type=Path, required=True)
    args = p.parse_args()
    r = evaluate(args.segments, args.engine)
    r.update({"replicates_per_class":REPS, "random_seed":SEED, "chromosome_lengths_cm":LENGTHS,
              "executable_sha256":digest(args.executable), "script_sha256":digest(Path(__file__)),
              "input_builder_sha256":digest(Path(__file__).with_name("inheritance_inputs.py")),
              "benchmark_inputs":{n:digest(args.inputs/n) for n in ("families.def","map.txt","pedigree.tsv","pairs.tsv")},
              "acceptance":"Six Monte Carlo standard errors plus 0.00001 segments or 0.002 cM. Zero-sharing replicates included."})
    print(json.dumps(r,indent=2,allow_nan=False))
    if r["failed"]:
        raise SystemExit("Numerical differences need review: " + ", ".join(r["failed"]))


if __name__ == "__main__":
    main()
