"""Compare normal native results, unrounded posteriors and every ordered SNP probability to HyPrColoc 1.0."""
import argparse
import csv
import json
import math
import subprocess
from pathlib import Path


def table(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verify(work, jar):
    result = {}
    for case in sorted(p for p in work.iterdir() if p.is_dir()):
        o = table(case/"settings.tsv")[0]
        with (case/"betas.tsv").open() as f:
            traits = f.readline().rstrip("\n").split("\t")[1:]
        command = ["java","-jar",str(jar),"hyprcoloc","coloc","--betas",str(case/"betas.tsv"),
                   "--ses",str(case/"ses.tsv"),"--out",str(case/"normal"),"--branch-bound",o["branch_bound"].lower(),
                   "--uniform-priors",o["uniform_priors"].lower(),"--prior-1",o["prior_1"],"--prior-2",o["prior_2"],
                   "--reg-threshold",o["threshold"],"--align-threshold",o["threshold"],"--no-log","--no-config"]
        if case.name != "package-example":
            command.extend(["--binary-traits",",".join(traits)])
        subprocess.run(command,check=True,stdout=subprocess.DEVNULL)
        expected = table(case/"stock-results.tsv")
        observed = table(case/"normal/results.tsv")
        raw = {r["iteration"]:r for r in table(case/"stock-full-precision.tsv")}
        if len(expected)!=len(observed):
            raise ValueError(f"{case.name}: iteration count differs")
        max_raw_error = 0
        for old,new in zip(expected,observed):
            if any(old[k]!=new[k] for k in ("iteration","traits","candidate_snp")):
                raise ValueError(f"{case.name}: cluster/variant changed")
            if old.get("dropped_trait","NA") != new["dropped_trait"]:
                raise ValueError(f"{case.name}: reported dropped trait differs")
            for k in ["regional_prob","posterior_prob","posterior_explained_by_snp"]:
                x,y = old[k],new[k]
                if x=="NA" or y=="NA":
                    if x!=y: raise ValueError(f"{case.name}: missingness for {k}")
                elif abs(float(x)-float(y)) > .00005000000001:
                    raise ValueError(f"{case.name}: mismatch to rounded original {k}")
            if new["iteration"] in raw:
                source = raw[new["iteration"]]
                for k,n in [("regional","regional_prob"),("alignment","alignment_prob"),("posterior","posterior_prob")]:
                    delta = abs(float(new[n])-float(source[k]))
                    if not math.isfinite(delta) or delta > 1e-10:
                        raise ValueError(f"{case.name}: {n} differs by {delta}")
                    max_raw_error = max(max_raw_error,delta)
        old_scores = table(case/"stock-scores.tsv")
        new_scores = table(case/"normal/snp-scores.tsv")
        max_score_error = 0
        if len(old_scores)!=len(new_scores):
            raise ValueError(f"{case.name}: score count")
        for old,new in zip(old_scores,new_scores):
            if (old["iteration"],old["variant"])!=(new["iteration"],new["variant"]):
                raise ValueError(f"{case.name}: score row order or identity")
            delta=abs(float(old["probability"])-float(new["probability"]))
            if not math.isfinite(delta) or delta>1e-12:
                raise ValueError(f"{case.name}: SNP probability differs by {delta}")
            max_score_error=max(delta,max_score_error)
        result[case.name]={"iterations":len(observed),"scored_clusters":len(raw),"snp_probabilities_checked":len(old_scores),
            "max_abs_unrounded_summary_error":max_raw_error,"max_abs_snp_probability_error":max_score_error,
            "reported_rows":observed}
    if len(result)!=9:
        raise ValueError("Expected eight FinnGen analyses and one package demonstration")
    return result

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    args=p.parse_args()
    print(json.dumps(verify(args.work,args.jar),indent=2))
