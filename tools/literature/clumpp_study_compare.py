"""Verify CLUMPP output for fresh P180 replicate fits and compare the plotted K=2 distribution."""
import argparse
import collections
import csv
import hashlib
import itertools
import json
import math
import re
import statistics
import subprocess
from pathlib import Path

from clumpp_study_figure import GROUPS, raster_bars, table_groups
from clumpp_study_fits import SEEDS


def matrix(path):
    return [[float(value) for value in line.split()] for line in path.read_text().splitlines()]


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def run(arguments):
    result = subprocess.run(arguments, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(result.stderr[-1300:])


def verify(directory, inputs, k, tolerance):
    names = [str(seed) for seed in SEEDS]
    perms = collections.defaultdict(list)
    for row in rows(directory / "permutations.tsv"):
        if int(row["aligned_column"]) != len(perms[row["run"]]) + 1:
            raise ValueError("Unexpected order of output cluster labels")
        perms[row["run"]].append(int(row["original_column"]) - 1)
    output = []
    for index, name in enumerate(names):
        if sorted(perms[name]) != list(range(k)):
            raise ValueError("Non-bijective permutation")
        reordered = [[row[c]/sum(row) for c in perms[name]] for row in inputs[index]]
        actual = matrix(directory / "aligned" / f"run-{index+1}.Q")
        if len(actual) != len(reordered) or any(len(row)!=k for row in actual):
            raise ValueError("Aligned matrix dimension mismatch")
        if max(abs(a-b) for x,y in zip(reordered,actual) for a,b in zip(x,y)) > 1e-12:
            raise ValueError("Aligned Q differs from the normalized source matrix and selected permutation")
        output.append(actual)
    mean = [[statistics.mean(runq[i][c] for runq in output) for c in range(k)] for i in range(len(output[0]))]
    result = matrix(directory/"consensus.Q")
    if len(result)!=len(mean) or any(len(row)!=k for row in result):
        raise ValueError("Consensus Q dimension mismatch")
    if max(abs(a-b) for x,y in zip(mean,result) for a,b in zip(x,y)) > 1e-12:
        raise ValueError("Consensus differs from arithmetic average")
    scores={}
    for i,j in itertools.combinations(range(len(names)),2):
        total=math.fsum((a-b)**2 for ri,rj in zip(output[i],output[j]) for a,b in zip(ri,rj))
        scores[(names[i],names[j])]=1-math.sqrt(total/(2*len(result)))
    reported = {(r["first_run"],r["second_run"]):float(r["similarity"]) for r in rows(directory/"pairwise.tsv")}
    if reported.keys()!=scores.keys() or max(abs(v-reported[key]) for key,v in scores.items())>tolerance:
        raise ValueError("Independent G-prime differs from reported similarities")
    return dict(permutations=dict(perms),mean_g_prime=statistics.mean(scores.values()),
                independently_checked_aligned_fields=len(output)*len(result)*k,
                independently_checked_consensus_fields=len(result)*k,
                independently_checked_pair_scores=len(scores)), result


def compare_to_figure(mean, people, group_membership, bars):
    by_group = {g:[] for g in GROUPS}
    for sample, row in zip(people,mean):
        by_group[group_membership[sample]].append(row)
    def differences(col):
        return [abs(a-b) for g in GROUPS for a,b in zip(sorted(r[col] for r in by_group[g]),sorted(bars[g]))]
    # Bar identity/order within each population is unpublished. Match distributions.
    index = min(range(2),key=lambda col:statistics.mean(differences(col)))
    return dict(component_alignment="Column selected by minimum mean absolute difference to the published orange-component distributions",
                fresh_component_for_orange=index+1,
                mean_absolute_difference_sorted_within_group=statistics.mean(differences(index)),
                maximum_absolute_difference_sorted_within_group=max(differences(index)),
                groups={g:dict(people=len(by_group[g]),published_orange_mean=statistics.mean(bars[g]),
                               fresh_mean=statistics.mean(r[index] for r in by_group[g])) for g in GROUPS})


def exhaustive_score(inputs, k):
    perms=list(itertools.permutations(range(k)))
    normalized=[[[value/sum(row) for value in row] for row in run_q] for run_q in inputs]
    scores={}
    for i,j in itertools.combinations(range(len(inputs)),2):
        for a,pa in enumerate(perms):
            for b,pb in enumerate(perms):
                squared=math.fsum((x[c]-y[d])**2 for x,y in zip(normalized[i],normalized[j]) for c,d in zip(pa,pb))
                scores[i,j,a,b]=1-math.sqrt(squared/(2*len(inputs[0])))
    highest=-math.inf
    pairs=list(itertools.combinations(range(len(inputs)),2))
    for rest in itertools.product(range(len(perms)), repeat=len(inputs)-1):
        assignment=(0,)+rest
        score=statistics.mean(scores[i,j,assignment[i],assignment[j]] for i,j in pairs)
        highest=max(highest,score)
    return dict(global_maximum_mean_g_prime=highest,alignments_examined=len(perms)**(len(inputs)-1))


def compare_k(args, k, stage, people, groups, bars):
    stage.mkdir()
    ids=stage/"samples.tsv";ids.write_text("\n".join(people)+"\n")
    manifest=stage/"replicates.tsv"
    paths=[args.fits/f"K{k}-r{seed}"/f"panel.{k}.Q" for seed in SEEDS]
    manifest.write_text("run\tq\tsamples\n"+"".join(f"{seed}\t{p.resolve()}\t{ids.resolve()}\n" for seed,p in zip(SEEDS,paths)))
    inputs = [matrix(path) for path in paths]
    if any(len(m)!=len(people) or any(len(row)!=k for row in m) for m in inputs):
        raise ValueError("Source Q dimensions differ from the shared FAM cohort")
    stats=[]
    for seed,path in zip(SEEDS,paths):
        text=(path.parent/"fit.log").read_text()
        cv=re.search(r"CV error \(K=\d+\):\s*([0-9.]+)",text)
        convergence=re.search(r"Converged in ([0-9]+) iterations",text)
        likelihood=re.search(r"^Loglikelihood:\s*([-\d.]+)",text,re.MULTILINE)
        if not cv or not convergence or not likelihood:
            raise ValueError("Original ADMIXTURE convergence and cross-validation values are required")
        stats.append(dict(seed=seed,q_sha256=sha(path),iterations=int(convergence[1]),
                          cv_error=float(cv[1]),loglikelihood=float(likelihood[1])))
    def evaluate_orders(order, destination):
        methods = {}
        for name, engine in [("native", "align"), ("upstream", "run-original")]:
            out = destination / name
            cmd = [args.java, "-jar", str(args.jar.resolve()), "clumpp", engine,
                   "--runs", str(manifest.resolve()), "--out", str(out.resolve()),
                   "--method", "greedy", "--metric", "g-prime", "--orders", order, "--no-config", "--no-log"]
            if name == "upstream":
                cmd.extend(["--executable", str(args.clumpp.resolve())])
            run(cmd)
            methods[name] = verify(out, inputs, k, 1e-12 if name == "native" else 5.1e-5)
        native, native_mean = methods["native"]
        upstream, upstream_mean = methods["upstream"]
        # The labels of the solution are exchangeable. Use one common relabeling for all participants and runs.
        mapping = min(itertools.permutations(range(k)), key=lambda perm: math.fsum(
            (row[c]-other[perm[c]])**2 for row,other in zip(native_mean,upstream_mean) for c in range(k)))
        error = max(abs(row[c]-other[mapping[c]]) for row,other in zip(native_mean,upstream_mean) for c in range(k))
        match = all(perm == [upstream["permutations"][name][c] for c in mapping]
                    for name,perm in native["permutations"].items())
        check = dict(native=native, original=upstream, matching_permutations=match,
                     original_cluster_order_matching_native=[c+1 for c in mapping], maximum_consensus_difference=error)
        if k == 2:
            check["figure_s3b"] = compare_to_figure(native_mean, people, groups, bars)
        return check
    fixed = evaluate_orders("1", stage)
    all_dir = stage / "all-orders"
    all_dir.mkdir()
    full = evaluate_orders("all", all_dir)
    rec = dict(replicates=stats, k=k, method="greedy", orders=1, metric="g-prime",
               mean_cv_error=statistics.mean(f["cv_error"] for f in stats), **fixed)
    rec["all_orders"] = dict(orders_examined=math.factorial(len(SEEDS)), **full)
    if k in (2,3):rec["exhaustive_small_k"]=exhaustive_score(inputs,k)
    return rec


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","clumpp","fits","fam","bim","supplement","wgs-table","out"):
        parser.add_argument("--"+name, required=True,type=Path)
    parser.add_argument("--java",default="java")
    parser.add_argument("--ks",type=int,nargs="+",default=[2,3,4,5])
    args=parser.parse_args()
    args.out.mkdir(exist_ok=False)
    people=[l.split()[1] for l in args.fam.read_text().splitlines()]
    groups,_=table_groups(args.wgs_table)
    if len(set(people))!=36 or len(people)!=36 or set(people)!=set(groups):
        raise ValueError("The analyzed cohort must match all 36 WGS participants in Table S1")
    bars,_=raster_bars(args.supplement,collections.Counter(groups.values()))
    report=dict(paper="P180",jar_sha256=sha(args.jar),original_clumpp_sha256=sha(args.clumpp),
                input_participants=len(people),pruned_variants=sum(1 for _ in args.bim.open()),reported_variants=199955,
                historical_replicate_matrices="Unavailable in the examined deposit and supplemental files",
                runs={str(k):compare_k(args,k,args.out/f"K{k}",people,groups,bars) for k in args.ks})
    (args.out/"aggregate.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
