#!/usr/bin/env python3
"""Compare native chromosome 1 locus estimates with the P076 v0.1 example."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def summary(path):
    with gzip.open(path, "rt") as stream:
        keys = next(stream).split()
        rows = (dict(zip(keys, line.split(), strict=True)) for line in stream)
        return {row["ID"]: row for row in rows if row["TEST"] == "ADD"}


def groups(path):
    result = collections.defaultdict(list)
    with gzip.open(path, "rt") as stream:
        for row in csv.DictReader(stream):
            result[row["clump.id"]].append(row)
    return result


def variants(path, rows, marginals):
    with path.open("w") as stream:
        print("snp effect.allele ref.allele beta", file=stream)
        for row in rows:
            marginal = marginals[row["snp"]]
            effect = marginal["A1"]
            other = marginal["REF"] if effect == marginal["ALT"] else marginal["ALT"]
            alleles = row["effect.allele"], row["ref.allele"]
            sign = 1 if alleles == (effect, other) else -1 if alleles == (other, effect) else 0
            assert sign and math.isclose(sign * float(marginal["BETA"]), float(row["beta_hat"]), abs_tol=1e-12)
            print(row["snp"], *alleles, sign * float(marginal["BETA"]), file=stream)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ["jar", "data", "analysis", "work", "result"]:
        cli.add_argument("--" + key, required=True, type=Path)
    opts = cli.parse_args()
    work = opts.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    data, models = opts.data.resolve(), opts.analysis.resolve() / "models"
    src = models / "EUR_stage1_beta_bar_chr1.txt.gz"
    tgt = models / "AFR_stage2_beta_bar_chr1.txt.gz"
    stage1, stage2 = groups(src), groups(tgt)
    source_params = (models.parent / "EUR_stage1_best_model_params.dat").read_text().splitlines()[1].split()
    target_params = (models.parent / "AFR_stage2_best_model_params.dat").read_text().splitlines()[1].split()
    s, lam = source_params[:2]
    tau = target_params[0]
    inputs = [src, tgt, models.parent / "EUR_stage1_best_model_params.dat",
              models.parent / "AFR_stage2_best_model_params.dat"]
    commands, checks = [], []
    for stage, population, grouped in [(1, "eur", stage1), (2, "afr", stage2)]:
        ss = data / "sumstats" / (population + ".chr1.glm.linear.gz")
        keep = data / (population + "_ids.txt")
        inputs.extend([ss, keep])
        marginal = summary(ss)
        # All loci at selected hyperparameters; additionally all grid points at the largest locus.
        largest = max(grouped, key=lambda k: len(grouped[k]))
        for locus, rows in grouped.items():
            variant_file = work / f"variants-{stage}-{locus}.tsv"
            variants(variant_file, rows, marginal)
            selected = f"beta.bar_{lam}_{s}" if stage == 1 else f"beta.bar_{tau}"
            columns = [c for c in rows[0] if c.startswith("beta.bar_")] if locus == largest else [selected]
            for col in columns:
                out = work / f"run-{stage}-{locus}-{col}"
                command = ["bridgeprs", "fit-locus" if stage == 1 else "transfer-locus",
                           "--variants", variant_file, "--bfile", data / "bfiles/chr1", "--keep", keep, "--out", out]
                if stage == 1:
                    _, lambda_val, s_val = col.split("_")
                    command += ["--lambda", lambda_val, "--s", s_val]
                else:
                    command += ["--prior", work / f"run-1-{locus}-beta.bar_{lam}_{s}",
                                "--prior-weight", col.split("_")[1]]
                commands.append("\t".join(map(str, command)))
                checks.append((stage, locus, col, col == selected, out, rows))
    args = work / "commands.tsv"
    args.write_text("\n".join(commands) + "\n")
    jar = opts.jar.resolve()
    harness = Path(__file__).with_name("BridgePrsBatchCheck.java")
    subprocess.run(["javac", "-cp", str(jar), "-d", str(work), str(harness)], check=True)
    with (work / "batch.log").open("w") as log:
        subprocess.run(["java", "-Xmx768m", "-cp", os.pathsep.join(map(str, [work, jar])),
                        "org.jlinalg.cli.BridgePrsBatchCheck", str(args)], stdout=log, check=True)
    counts, max_error = collections.Counter(), collections.defaultdict(float)
    tolerance = 1e-11

    def compare(name, a, b):
        error = abs(float(a) - float(b))
        assert math.isfinite(error) and error <= tolerance, (name, a, b, error)
        counts[name] += 1
        max_error[name] = max(max_error[name], error)

    for stage, locus, col, selected, out, rows in checks:
        with (out / "weights.tsv").open() as stream:
            got = {x["snp"]: x for x in csv.DictReader(stream, delimiter="\t")}
        assert set(got) == {x["snp"] for x in rows}
        label = f"stage{stage}_" + ("selected" if selected else "additional_grid")
        for row in rows:
            v = got[row["snp"]]
            assert (v["effect.allele"], v["ref.allele"]) == (row["effect.allele"], row["ref.allele"])
            compare(label, v["posterior"], row[col])
        if stage == 1 and selected:
            with gzip.open(models / "lambda" / (locus + ".gz"), "rt") as stream:
                matrix = list(csv.reader(stream))
            ids = [x["snp"] for x in rows]
            if len(ids) > 1:
                assert set(matrix[0]) == set(ids)
                ids = matrix[0]
            with (out / "precision.tsv").open() as stream:
                actual = {r["snp"]: r for r in csv.DictReader(stream, delimiter="\t")}
            for id_i, cells in zip(ids, matrix[1:], strict=True):
                for id_j, value in zip(ids, cells, strict=True):
                    compare("source_precision", actual[id_i][id_j], value)
    for ext in ["bed", "bim", "fam"]:
        inputs.append(data / ("bfiles/chr1." + ext))
    result = dict(source="BridgePRS v0.1 original demonstration (simulated phenotypes)", chromosome=1,
                  source_loci=len(stage1), target_loci=len(stage2), cli_invocations=len(commands),
                  selected_source=dict(s=s, shrinkage=lam), selected_target_prior_weight=tau,
                  observations=dict(counts), maximum_absolute_difference=dict(max_error), tolerance=tolerance,
                  jar_sha256=digest(jar), inputs={p.name: digest(p) for p in inputs})
    opts.result.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "inputs"}))


if __name__ == "__main__":
    main()
