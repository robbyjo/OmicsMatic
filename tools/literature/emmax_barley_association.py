#!/usr/bin/env python3
"""External EMMAX association benchmark: MN92 height in the public Steptoe x Morex barley trial."""
import argparse
import csv
import json
import math
import statistics
import subprocess
from pathlib import Path

from emmax_native_kinship_controls import BARLEY_R, BARLEY_SHA, BARLEY_URL, ORIGINAL_SHA, run, sha

SOURCE_PHENO = "caf60f0582703b1049b1ab91225c1a0ebc51c1862eb0f616207a6f85ed698a8d"
ORIGINAL_ASSOC = "6f6313f3ae2f82125fb3fa563d6e1c1947aff1413ce01dba9800292bff9ad04f"
GLS_R = """
a <- commandArgs(trailingOnly=TRUE)
y <- read.table(a[1], colClasses=c("character","character","numeric"))[[3]]
kept <- is.finite(y)
y <- y[kept]
k <- as.matrix(read.table(a[2]))[kept, kept, drop=FALSE]
delta <- scan(a[3], quiet=TRUE)[3]
L <- t(chol(k + diag(delta + 1e-10, length(y))))
wy <- forwardsolve(L, y)
wi <- forwardsolve(L, rep(1, length(y)))
rows <- read.table(a[4], colClasses="character", quote="", comment.char="")
out <- file(a[5], "wt")
writeLines("marker\\tbeta\\tstandard_error\\tp_value", out)
for (j in seq_len(nrow(rows))) {
    g <- matrix(as.numeric(rows[j,-(1:4)]), nrow=2)[,kept,drop=FALSE]
    x <- colSums(g) - 2
    x[g[1,] == 0] <- NA_real_
    x[is.na(x)] <- mean(x, na.rm=TRUE)
    wx <- cbind(wi, forwardsolve(L, x))
    fit <- lm.fit(wx, wy)
    stopifnot(fit$rank == 2)
    b <- unname(fit$coefficients[2])
    se <- sqrt(solve(crossprod(wx))[2,2] * sum(fit$residuals^2) / fit$df.residual)
    p <- 2 * pt(-abs(b/se), fit$df.residual)
    writeLines(sprintf("%s\\t%.17g\\t%.17g\\t%.17g", rows[j,2], b, se, p), out)
}
close(out)
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("jar","original-kin","original-assoc","barley-rda","barley-traits","work","out"):
        parser.add_argument("--"+flag,type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    args = parser.parse_args()
    assert sha(args.original_kin) == ORIGINAL_SHA and sha(args.original_assoc) == ORIGINAL_ASSOC
    assert sha(args.barley_rda) == BARLEY_SHA and sha(args.barley_traits) == SOURCE_PHENO
    if args.out.exists():
        raise FileExistsError(args.out)
    args.work.mkdir(parents=True,exist_ok=False)
    prefix = args.work/"barley"
    run([args.rscript,"--vanilla","-e",BARLEY_R,args.barley_rda,prefix])
    tped, tfam = prefix.with_suffix(".tped"), prefix.with_suffix(".tfam")
    pedigree = [row.split()[:2] for row in tfam.read_text().splitlines()]
    genotypes = {iid for fid,iid in pedigree}
    with args.barley_traits.open() as source:
        env = [r for r in csv.DictReader(source,delimiter="\t") if r["env"] == "MN92"]
    height = {r["gen"]:r["height"] for r in env}
    assert len(env) == len(height) == 152 and len(genotypes) == len(pedigree) == 150
    assert genotypes-set(height) == {"SM9"} and set(height)-genotypes == {"Steptoe","Morex","SM8"}
    trait = args.work/"MN92-height.pheno"
    trait.write_text("".join(f"{fid}\t{iid}\t{height.get(iid,'NA')}\n" for fid,iid in pedigree))
    keep = [i for i,(_,iid) in enumerate(pedigree) if height.get(iid,"NA") != "NA"]
    y = [float(height[pedigree[i][1]]) for i in keep]
    assert len(y) == 149
    run([args.original_kin,"-d","10",prefix])
    kin = prefix.with_suffix(".BN.kinf")
    stock = args.work/"original"
    run([args.original_assoc,"-d","12","-t",prefix,"-k",kin,"-p",trait,"-o",stock])
    native = args.work/"native"
    run([args.java,"-jar",args.jar,"emmax","assoc","--tped",tped,"--tfam",tfam,"--pheno",trait,
         "--kinship",kin,"--out",native,"--no-config","--no-log"])
    reml = [float(v) for v in stock.with_suffix(".reml").read_text().splitlines()]
    with (native/"variance-components.tsv").open() as f:
        fitted = list(csv.DictReader(f,delimiter="\t"))
    names = ["reml","residual_only_reml","delta","genetic_variance","residual_variance","pseudo_heritability"]
    assert len(reml) == 6 and len(fitted) == 1
    null = {key:{"original":v,"native":float(fitted[0][key]),"absolute_error":abs(v-float(fitted[0][key]))}
            for key,v in zip(names,reml)}
    stock_rows = [row.split() for row in stock.with_suffix(".ps").read_text().splitlines()]
    with (native/"association.tsv").open() as f:
        native_rows = list(csv.DictReader(f,delimiter="\t"))
    raw = [row.split() for row in tped.read_text().splitlines()]
    assert len(raw) == len(stock_rows) == len(native_rows) == 223
    independent = args.work/"independent-base-r-gls.tsv"
    run([args.rscript,"--vanilla","-e",GLS_R,trait,kin,stock.with_suffix(".reml"),tped,independent])
    with independent.open() as f:
        gls = list(csv.DictReader(f,delimiter="\t"))
    assert len(gls) == len(raw)
    errors = {key:[] for key in ("beta_vs_original","p_vs_original","beta_vs_independent",
                                 "se_vs_independent","p_vs_independent")}
    for marker,original,row,reference in zip(raw,stock_rows,native_rows,gls):
        assert len(original) == 3 and marker[1] == original[0] == row["marker"] == reference["marker"]
        assert row["status"] == "tested"
        assert len(marker) == 4 + 2*len(pedigree)
        doses = []
        for i in keep:
            a,b = map(int,marker[4+2*i:6+2*i])
            assert (a,b) in ((1,1),(2,2),(0,0))
            doses.append(float(a+b-2) if a else math.nan)
        assert int(row["predictors_observed"]) == sum(map(math.isfinite,doses))
        ref_beta, se, p_value = map(float,(reference["beta"],reference["standard_error"],reference["p_value"]))
        beta, native_se, p_native = map(float,(row["beta"],row["standard_error"],row["p_value"]))
        errors["beta_vs_original"].append(abs(beta-float(original[1])))
        errors["p_vs_original"].append(abs(p_native-float(original[2])))
        errors["beta_vs_independent"].append(abs(beta-ref_beta))
        errors["se_vs_independent"].append(abs(native_se-se))
        errors["p_vs_independent"].append(abs(p_native-p_value))
    maximum = {key:max(values) for key,values in errors.items()}
    assert max(maximum.values()) < 1e-5, maximum
    assert all(math.isclose(v["original"],v["native"],rel_tol=1e-5,abs_tol=1e-6) for v in null.values()), null
    best = min(stock_rows,key=lambda r: float(r[2]))
    best_java = min(native_rows,key=lambda r: float(r["p_value"]))
    assert best[0] == best_java["marker"]
    record = {"scope":"Independent public barley benchmark of EMMAX beta-07Mar2010. Separate from the frozen 250-paper cohort.",
              "trait":"Plant height (cm), environment MN92, first environmental entry in the archived phenotype file.",
              "study_doi":"10.1007/BF01184929","documentation":"https://kwstat.github.io/agridat/reference/steptoe.morex.pheno.html",
              "source_genotypes":BARLEY_URL, "source_genotypes_sha256":BARLEY_SHA,
              "source_phenotypes":BARLEY_URL.replace("steptoe.morex.geno.rda","steptoe.morex.pheno.txt"),
              "source_phenotypes_sha256":SOURCE_PHENO,"jar_sha256":sha(args.jar),"verifier_sha256":sha(Path(__file__)),
              "emmax_sha256":ORIGINAL_ASSOC,"emmax_kin_sha256":ORIGINAL_SHA,
              "model":"Intercept and original 10-decimal BN matrix; each genotype counts Morex alleles; marker means impute missing calls among observed phenotypes.",
              "derived_sha256":{"tped":sha(tped),"tfam":sha(tfam),"phenotype":sha(trait),"kinship":sha(kin),
                                "original_ps":sha(stock.with_suffix(".ps")),"original_reml":sha(stock.with_suffix(".reml")),
                                "native_associations":sha(native/"association.tsv"),"native_null":sha(native/"variance-components.tsv")},
              "genotyped_lines":len(pedigree),"source_environment_rows":len(env),"exact_matched_phenotypes":len(keep),
              "genotype_only_set_missing":["SM9"],"phenotype_only_excluded":["Morex","SM8","Steptoe"],
              "observed_height_cm":{"min":min(y),"max":max(y),"mean":statistics.mean(y)},
              "markers_compared":len(raw),"all_marker_ids_and_sample_denominators_verified":True,
              "comparison":"Original outputs marker, beta, P. Standard errors additionally compared to independent base R Cholesky GLS at the original REML delta.",
              "r_version":subprocess.check_output([args.rscript,"--version"],text=True,stderr=subprocess.STDOUT).strip(),
              "independent_table_sha256":sha(independent),"max_absolute_errors":maximum,
              "null_fit":null,"leading_marker":{"id":best[0],"original_beta":float(best[1]),"original_p":float(best[2]),
                                                "native_beta":float(best_java["beta"]),"native_p":float(best_java["p_value"])}}
    args.out.write_text(json.dumps(record,indent=2,allow_nan=False)+"\n")
    print(record["markers_compared"],maximum,best[0])


if __name__ == "__main__":
    main()
