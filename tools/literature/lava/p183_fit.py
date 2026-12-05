"""Estimate overlap with original LDSC, run the three P183 pairs and compare complete upstream and CLI records."""

import argparse
import csv
import itertools
import json
import math
import os
from pathlib import Path
import subprocess

from p183_prepare import BLOCK, digest

TRAITS = ("AAM", "Neuroticism", "CP")
PUBLISHED = {
    ("AAM", "Neuroticism"): (0.512, 0.15, -0.019, 0.02),
    ("AAM", "CP"): (0.506, 0.17, -0.013, 0.02),
    ("Neuroticism", "CP"): (0.526, 0.18, -0.169, 0.02),
}
JAR = "6b855d56e3b4b3d460c70f56f065b232111d6b97878102767bf114684fe21ed5"
LDSC = "b860edf3898318066eeb307b758e180040b611af"


def execute(command, out, name, resume):
    path = out / (name + ".run.log")
    argv = [str(x) for x in command]
    receipt = out / (name + ".execution.json")
    if resume and receipt.exists():
        prior = json.loads(receipt.read_bytes())
        if (
            prior.get("exit_code") == 0
            and prior.get("command") == argv
            and prior.get("log_sha256") == digest(path)
        ):
            return
        raise ValueError(
            f"Review and retain the previous {name} attempt before retrying."
        )
    with path.open("x") as f:
        proc = subprocess.run(argv, stdout=f, stderr=subprocess.STDOUT)
    record = dict(
        command=argv,
        exit_code=proc.returncode,
        log_sha256=digest(path),
    )
    receipt.write_text(json.dumps(record, indent=2) + "\n")
    if proc.returncode:
        raise RuntimeError(f"{name} failed. Read {path}.")


def correlations(args, out):
    files = {t: out / (t + ".sumstats.gz") for t in TRAITS}
    ld = args.prepared / "ld"
    for t in TRAITS:
        command = [
            args.python,
            args.ldsc / "munge_sumstats.py",
            "--sumstats",
            args.prepared / (t + "-regression.tsv.gz"),
            "--merge-alleles",
            args.prepared / "regression-alleles.tsv",
            "--signed-sumstats",
            "Z,0",
            "--N-col",
            "N",
            "--snp",
            "SNP",
            "--a1",
            "A1",
            "--a2",
            "A2",
            "--p",
            "P",
            "--out",
            out / t,
        ]
        if t == "Neuroticism":
            command.extend(["--info", "INFO"])
        execute(command, out, t + "-munge", args.resume)
        if not files[t].exists():
            raise ValueError("Missing original munged statistics: " + t)
    scores = {}
    labels = {str(p): t for t, p in files.items()}
    for t in TRAITS:
        name = "ldsc-" + t
        execute(
            [
                args.python,
                args.ldsc / "ldsc.py",
                "--rg",
                ",".join(str(files[k]) for k in (t, *TRAITS)),
                "--ref-ld-chr",
                ld / "LDscore/LDscore.",
                "--w-ld-chr",
                ld / "1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.",
                "--out",
                out / name,
            ],
            out,
            name,
            args.resume,
        )
        log = (out / (name + ".log")).read_text().splitlines()
        i = next(
            index
            for index, line in enumerate(log)
            if "gcov_int" in line and "p1" in line
        )
        headers = log[i].split()
        for line in log[i + 1 : i + 1 + len(TRAITS)]:
            row = dict(zip(headers, line.split()))
            k = (labels[row["p1"]], labels[row["p2"]])
            scores[k] = {
                s: None if row[s].lower() in ("na", "nan") else float(row[s])
                for s in ("rg", "se", "gcov_int", "gcov_int_se")
            }
            if scores[k]["gcov_int"] is None or not math.isfinite(
                scores[k]["gcov_int"]
            ):
                raise ValueError("Nonfinite original LDSC overlap estimate")
    if len(scores) != 9:
        raise ValueError("Incomplete all-by-all LDSC intercept matrix")
    matrix = {}
    for i, a in enumerate(TRAITS):
        for b in TRAITS[i:]:
            # Follows tagged sample_overlap.Rmd: use upper triangle, standardize intercepts and round to five decimals.
            x = scores[a, b]["gcov_int"] / math.sqrt(
                scores[a, a]["gcov_int"] * scores[b, b]["gcov_int"]
            )
            matrix[a, b] = matrix[b, a] = round(x, 5)
    with (out / "sampling-correlation.tsv").open("w") as f:
        f.write("\t" + "\t".join(TRAITS) + "\n")
        for a in TRAITS:
            f.write(a + "\t" + "\t".join(str(matrix[a, b]) for b in TRAITS) + "\n")
    return scores, matrix


def read_table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def compare(left, right):
    if len(left) != len(right):
        raise ValueError("LAVA result row counts differ")
    maxerr = 0.0
    numbers = 0
    fields = 0
    for a, b in zip(left, right):
        if not set(a) <= set(b):
            raise ValueError("Packaged table lacks original output fields")
        for k, x in a.items():
            y = b[k]
            fields += 1
            try:
                xnum, ynum = float(x), float(y)
            except ValueError:
                if x != y:
                    raise ValueError("Non-numeric output differs for " + k)
                continue
            dx = abs(xnum - ynum)
            if not math.isfinite(dx) or dx > 1e-10:
                raise ValueError("Numerical output differs for " + k)
            maxerr = max(maxerr, dx)
            numbers += 1
    return dict(
        rows=len(left),
        fields=fields,
        numerical_values=numbers,
        maximum_absolute_error=maxerr,
    )


def study(args):
    out = args.out.resolve()
    if (out.exists() and not args.resume) or (out / "P183-PUBLIC-LOCUS.json").exists():
        raise ValueError("Choose a new study result directory")
    if digest(args.jar) != JAR:
        raise ValueError("Unknown JAR")
    out.mkdir(exist_ok=args.resume)
    os.environ.update(
        OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"
    )
    scores, matrix = correlations(args, out)
    results = {}
    for a, b in itertools.combinations(TRAITS, 2):
        pair = a + "," + b
        name = a + "-" + b
        info = out / (name + ".info")
        info.write_text(
            "phenotype\tcases\tcontrols\tfilename\n"
            + "".join(
                f"{t}\tNA\tNA\t{args.prepared / (t + '-locus.tsv')}\n" for t in (a, b)
            )
        )
        overlap = out / (name + "-sampling.tsv")
        overlap.write_text(
            f"\t{a}\t{b}\n{a}\t1\t{matrix[a, b]}\n{b}\t{matrix[a, b]}\t1\n"
        )
        original = out / (name + "-original")
        delivery = out / (name + "-packaged")
        execute(
            [
                args.rscript,
                "--vanilla",
                args.direct,
                args.prepared,
                info,
                pair,
                overlap,
                original,
            ],
            out,
            name + "-original",
            args.resume,
        )
        execute(
            [
                args.java,
                "-jar",
                args.jar,
                "lava",
                "--input-info",
                info,
                "--sample-overlap",
                overlap,
                "--ref-prefix",
                args.prepared / "reference",
                "--loci",
                args.prepared / "locus.locfile",
                "--phenotypes",
                pair,
                "--mode",
                "screened",
                "--univ-threshold",
                "0.05",
                "--seed",
                "42",
                "--rscript",
                args.rscript,
                "--out",
                delivery,
            ],
            out,
            name + "-packaged",
            args.resume,
        )
        packaged = delivery / "results"
        meta = read_table(original / "metadata.tsv")
        pmeta = read_table(packaged / "loci.tsv")
        uni = read_table(original / "univariate.tsv")
        puni = read_table(packaged / "univariate.tsv")
        bi = (
            read_table(original / "bivariate.tsv")
            if (original / "bivariate.tsv").exists()
            else []
        )
        pbi = read_table(packaged / "bivariate.tsv")
        result = dict(
            reference_block_comparison=compare(meta, pmeta),
            univariate_comparison=compare(uni, puni),
            bivariate_comparison=compare(bi, pbi),
            locus=int(meta[0]["locus"]),
            original_reference_snps=int(meta[0]["n.snps"]),
            retained_local_pcs=int(meta[0]["n.pcs"]),
            public_release_local_heritabilities=uni,
            public_release_local_correlations=bi,
            published_local_rg=PUBLISHED[a, b][0],
            published_local_se=PUBLISHED[a, b][1],
            published_global_rg=PUBLISHED[a, b][2],
            published_global_se=PUBLISHED[a, b][3],
            estimated_sampling_correlation=matrix[a, b],
            public_release_ldsc=scores[a, b],
        )
        result["fitted_minus_published_local_rg"] = (
            float(bi[0]["rho"]) - PUBLISHED[a, b][0] if bi else None
        )
        results[name] = result
    evidence = dict(
        paper="P183",
        doi="10.1016/j.ajhg.2025.11.012",
        locus=BLOCK,
        lava_release="0.1.0",
        paper_lava_release="unreported",
        ldsc_python3_revision=LDSC,
        delivery_jar_sha256=JAR,
        nominal_univariate_threshold=0.05,
        paper_numeric_univariate_threshold="unreported",
        seed=42,
        sampling_overlap="Re-estimated from the open GWAS releases by all-by-all cross-trait LDSC with EUR Phase 3 LD scores and HapMap3 non-MHC weights; signed intercepts standardized using the LAVA 0.1.0 tutorial.",
        input_preparation=json.loads((args.prepared / "preparation.json").read_bytes()),
        pair_comparisons=results,
        scope="Public GWAS releases exclude cohorts in the headline samples. AAM has no SNP-specific N and uses its approximate public maximum of 252,000. Cognitive performance uses the open-release N of 282,014. Neuroticism retains the released per-SNP N.",
    )
    with (out / "P183-PUBLIC-LOCUS.json").open("x") as f:
        json.dump(evidence, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("prepared", "out", "python", "ldsc", "rscript", "direct", "jar", "java"):
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument(
        "--resume",
        action="store_true",
        help="Reuse successful commands with matching argument and log fingerprints.",
    )
    args = p.parse_args()
    for k, v in vars(args).items():
        if isinstance(v, Path):
            setattr(args, k, v.resolve())
    study(args)
