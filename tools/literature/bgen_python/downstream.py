"""Verify P154 allele dosage with PLINK 2 and REGENIE on aligned public score tables."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np


def sha(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            result.update(block)
    return result.hexdigest()


def run(out, name, args):
    log = out / (name + ".command.log")
    with log.open("xb") as stream:
        status = subprocess.run([str(a) for a in args], cwd=out, stdout=stream, stderr=subprocess.STDOUT)
    if status.returncode:
        raise ValueError(f"{name} exited {status.returncode}; inspect {log}")


def measured(scores, genes):
    with genes.open() as stream:
        variants = list(csv.DictReader(stream, delimiter="\t"))
    with scores.open() as stream:
        table = csv.reader(stream, delimiter="\t")
        header = next(table)
        if header != ["sample_id"] + [r["gene_id"] for r in variants]:
            raise ValueError("Score columns differ from metadata order")
        rows = list(table)
    names = [r[0] for r in rows]
    if len(names) != len(set(names)):
        raise ValueError("Sample identifiers must be unique")
    return variants, names, np.asarray([r[1:] for r in rows], dtype=float)


def plink_export(args, names, ids, scores, allele):
    selection = args.out / ("select-" + allele + ".tsv")
    selection.write_text("".join(f"{v}\t{allele}\n" for v in ids))
    prefix = args.out / ("plink-" + allele)
    run(args.out, prefix.name, [args.plink, "--pfile", args.out / "sorted",
                          "--export", "A", "--export-allele", selection, "--threads", 1, "--out", prefix])
    with prefix.with_suffix(".raw").open() as stream:
        header = next(stream).split()
        positions = [header.index(v + "_" + allele) for v in ids]
        iid = header.index("IID")
        rows = [s.split() for s in stream]
    if [r[iid] for r in rows] != names:
        raise ValueError("PLINK sample order differs from the source")
    dosage = np.asarray([[float(r[i]) for i in positions] for r in rows])
    expected = 2*scores if allele == "A" else 2*(1-scores)
    error = float(abs(expected-dosage).max())
    # PLINK's text can use the shortest decimal that round-trips on its dosage grid.
    # Compare on the integer grid, including BGEN's original quantization before PGEN import.
    first_probability = np.floor(scores*65535 + 0.5) / 65535
    encoded = 2*first_probability if allele == "A" else 2*(1-first_probability)
    grid = np.rint(dosage*16384)
    if not np.array_equal(grid, np.rint(encoded*16384)):
        raise ValueError(f"PLINK {allele} allele dosages differ on the 1/16384 PGEN grid")
    return grid / 16384, dict(effect_allele=allele, dosages=int(dosage.size), max_text_error_vs_analytic=error,
                              integer_grid_exact=True, sample_order_exact=True)


def glm(args, names, ids, scores):
    # This quantitative phenotype exercises allele direction. Its P values have no biological interpretation.
    numbers = np.arange(len(names), dtype=float)
    z = np.column_stack((np.ones(len(names)), np.sin(numbers * 0.089)))
    centered = scores - np.mean(scores, axis=0)
    scale = np.std(scores, axis=0)
    if np.any(scale == 0):
        raise ValueError("Include polymorphic score columns in this control")
    y = 0.31 * (centered / scale).sum(axis=1) + .5*z[:,1] + np.cos(numbers*.219) + np.sin(numbers*.731)
    pheno = args.out / "test-phenotype.txt"
    cov = args.out / "test-covariate.txt"
    for path, label, values in ((pheno,"trait",y), (cov,"cov",z[:,1])):
        with path.open("x") as stream:
            print("FID IID " + label, file=stream)
            for sample, value in zip(names, values):
                print(sample, sample, format(float(value), ".17g"), file=stream)
    effect = {}
    for name, flag in (("A", []), ("C", ["--ref-first"])):
        prefix = args.out / ("regenie-" + name)
        run(args.out, prefix.name, [args.regenie, "--step", 2, "--qt", "--ignore-pred", "--bgen", args.bgen,
            "--sample", args.sample, "--phenoFile", pheno, "--covarFile", cov, "--bsize", 8, "--threads", 1,
            "--minMAC", 0.5, *flag, "--out", prefix])
        result = args.out / (prefix.name + "_trait.regenie")
        with result.open() as stream:
            header = next(stream).split()
            rows = [dict(zip(header, line.split())) for line in stream]
        if len(rows) != len(ids) or set(r["ID"] for r in rows) != set(ids):
            raise ValueError("REGENIE did not report every original pseudovariant")
        for row in rows:
            if row["ALLELE1"] != name or row["TEST"] != "ADD" or int(row["N"]) != len(names):
                raise ValueError("Unexpected sample size, effect allele or test: " + str(row))
        effect[name] = {r["ID"]:r for r in rows}
    max_beta_flip = max(abs(float(effect["A"][v]["BETA"])+float(effect["C"][v]["BETA"])) for v in ids)
    max_logp_flip = max(abs(float(effect["A"][v]["LOG10P"])-float(effect["C"][v]["LOG10P"])) for v in ids)
    if max_beta_flip > 0.00015 or max_logp_flip > 0.0005:
        raise ValueError(f"Check REGENIE allele reversal: beta {max_beta_flip}, log10p {max_logp_flip}")
    relative = []
    for j,v in enumerate(ids):
        design = np.column_stack((z, 2 * scores[:,j]))
        expected = np.linalg.lstsq(design,y,rcond=None)[0][-1]
        observed = float(effect["A"][v]["BETA"])
        relative.append(abs(observed-expected)/max(1e-12,abs(expected)))
    if max(relative) > 0.003:
        raise ValueError("REGENIE additive effect differs from analytic dosage regression: " + str(relative))
    return dict(genes=len(ids), samples=len(names), total_effect_estimates=2*len(ids), covariates=1,
                max_beta_sum_after_allele_flip=max_beta_flip, max_log10p_difference_after_flip=max_logp_flip,
                max_relative_beta_error_vs_independent_ols=max(relative),
                phenotype="Generated solely to check downstream quantitative association mechanics.",
                tests=[{"variant":v,"effect_allele_A_beta":float(effect["A"][v]["BETA"]),
                        "effect_allele_C_beta":float(effect["C"][v]["BETA"])} for v in ids])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for s in ("bgen","sample","scores","genes","plink","regenie","out"):
        parser.add_argument("--"+s,type=lambda x: Path(x).absolute(),required=True)
    args = parser.parse_args()
    args.out.mkdir()
    variants, names, values = measured(args.scores, args.genes)
    ids = ["pseudovariant_gene_"+r["ensembl_id"] for r in variants]
    # Sort a derived PGEN for PLINK's contiguous-chromosome requirement. Rejoin to the original gene IDs.
    run(args.out, "sort-for-plink", [args.plink, "--bgen", args.bgen, "ref-first", "--sample", args.sample,
                                    "--make-pgen", "--sort-vars", "--threads", 1, "--out", args.out / "sorted"])
    a, ra = plink_export(args, names, ids, values, "A")
    c, rc = plink_export(args, names, ids, values, "C")
    delta = float(np.abs(a + c - 2).max())
    if delta > 0.000011:
        raise ValueError("Independent exported allele dosages do not sum to two")
    result = {"status":"PASS","bgen_sha256":sha(args.bgen),"sample_sha256":sha(args.sample),
              "scores_sha256":sha(args.scores),"metadata_sha256":sha(args.genes),"plink_sha256":sha(args.plink),
              "regenie_sha256":sha(args.regenie),"plink_by_allele":[ra,rc],"max_complement_error":delta,
              "regenie":glm(args,names,ids,values)}
    (args.out/"DOWNSTREAM.json").write_text(json.dumps(result,indent=2)+"\n")
    print(len(names),"samples",len(ids),"genes",result["regenie"]["total_effect_estimates"],"effect estimates")


if __name__ == "__main__":
    main()
