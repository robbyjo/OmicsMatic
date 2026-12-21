#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check R047 quantitative carrier and meta-analysis commands against independent R fits."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


TOL = 1e-9
EXAMPLES = ("within.tsv", "supplied.tsv", "variants.tsv", "genotypes.tsv")
SAMPLES = "sample ancestry wes wgs freemix ccds10 sex_match phenotype age sex pc1 pc2 pc3 pc4 batch"
SITES = ("gene variant chrom consequence kind gnomad_global gnomad_popmax gnomad_hom ukb_maf "
         "qc_fail revel mtr_percentile gene_mtr_percentile cadd cds_overlap")
ORACLE = r"""
options(digits=17, scipen=0)
read <- function(file) read.delim(file, stringsAsFactors=FALSE, quote="", check.names=FALSE)
save <- function(x,file) write.table(x,file,sep="\t",row.names=FALSE,quote=FALSE)
int <- function(y) stats::qnorm((rank(y, ties.method="average") - .5) / length(y))
d <- read("within.tsv")
g <- read("genotypes.tsv")
keep <- with(d, wes == 1 & wgs == 1 & freemix <= .04 & ccds10 >= .945 & sex_match == 1) & complete.cases(d)
z <- d
z$phenotype[keep] <- ave(d$phenotype[keep], d$ancestry[keep], FUN=int)
save(z,"supplied.tsv")
supplied <- read("supplied.tsv")
# Use each variant's complete, sample-keyed vector independently of the Java model decisions.
calls <- function(v) {
    a <- g[g$variant == v,]
    stopifnot(nrow(a) == nrow(d), !anyDuplicated(a$sample))
    a$genotype[match(d$sample,a$sample)]
}
a <- calls("v1")
b <- calls("v2")
c1 <- calls("v3")
c2 <- calls("v4")
v <- calls("v5")
dom <- function(x) ifelse(x,"CARRIER","NONCARRIER")
# Three-valued logic preserves a certain positive call despite a second missing call.
states <- list(A=dom(a>0 | b>0), B=ifelse(c1==2 | c2==2 | (c1==1 & c2==1), "CARRIER",
    ifelse(is.na(c1) | is.na(c2),NA,ifelse(c1+c2==1,"SINGLE_EXCLUDED","NONCARRIER"))), C=dom(v>0))
masks <- c(A="WES.CDS.syn",B="WES.CDS.rec",C="WES.CDS.syn")
for (mode in c("within","supplied")) {
    counts <- fits <- pool <- assignments <- NULL
    for (gene in names(states)) {
        mask <- unname(masks[gene])
        state <- states[[gene]]
        state[is.na(state)] <- "UNKNOWN"
        for (group in sort(unique(d$ancestry))) {
            take <- keep & d$ancestry==group
            assignments <- rbind(assignments, data.frame(gene, mask, ancestry=group,
                                  sample=d$sample[take], status=state[take]))
            used <- take & state %in% c("CARRIER","NONCARRIER")
            f <- d[used,]
            f$carrier <- as.integer(state[used]=="CARRIER")
            stopifnot(length(unique(f$phenotype))>20, anyDuplicated(f$phenotype)>0)
            f$y <- if (mode=="within") int(f$phenotype) else supplied$phenotype[used]
            model <- stats::lm(y~age+sex+pc1+pc2+pc3+pc4+factor(batch)+carrier, data=f)
            est <- coef(summary(model))
            ok <- "carrier" %in% rownames(est)
            stopifnot(ok == (gene!="C"))
            status <- if (!ok) "ALIASED_CARRIER" else if (anyNA(coef(model))) "OK_REDUNDANT" else "OK"
            counts <- rbind(counts, data.frame(gene, mask, ancestry=group, variants=if(gene=="C") 1 else 2,
                carriers=sum(f$carrier), noncarriers=sum(f$carrier==0), unknown=sum(state[take]=="UNKNOWN"),
                single_excluded=sum(state[take]=="SINGLE_EXCLUDED"), rank=model$rank, status))
            if (ok) fits <- rbind(fits, data.frame(trait="SYNTH",gene,mask,ancestry=group,
                                beta=est["carrier",1], se=est["carrier",2]))
        }
        m <- fits[fits$gene==gene,]
        if (!nrow(m)) next
        w <- 1/m$se^2
        beta <- sum(m$beta*w)/sum(w)
        se <- sqrt(1/sum(w))
        q <- sum(w*(m$beta-beta)^2)
        df <- nrow(m)-1
        pool <- rbind(pool, data.frame(trait="SYNTH",gene,mask,eligible=nrow(m),informative=nrow(m),
            method="IVW",estimate=beta,lower=beta+qnorm(.025)*se,upper=beta+qnorm(.975)*se,
            se,statistic=beta/se,p=2*pnorm(-abs(beta/se)),q,q_p=pchisq(q,df,lower.tail=FALSE),
            i_squared=if(q>df) (q-df)/q else 0, status="OK"))
    }
    for (name in c("counts","fits","pool","assignments"))
        save(get(name),paste0(mode,"-",name,".tsv"))
}
"""


def require(check, message):
    if not check:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write(path, names, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(names.split())
        writer.writerows(rows)


def inputs(folder):
    samples, sites, calls = [], [], []
    for j, group in enumerate(("NFE", "AFR", "SAS")):
        for i in range(96):
            value = ((17*i + 11*j) % 47) + (i % 5)
            samples.append([f"{group}{i:02}", group, 1, int(i != 93), .04, .945, 1,
                            "NA" if i == 94 else value, "NA" if i == 95 else 33 + (7*i) % 29, i % 2,
                            i*i % 13, 17*i % 23, i % 11, 3*(i % 11) if group == "SAS" else i % 7,
                            "lab" + str(i % 3)])
    for gene, variant in zip("AABBC", ("v1", "v2", "v3", "v4", "v5"), strict=True):
        syn = gene != "B"
        rate = ".00001" if syn else ".005"
        sites.append([gene, variant, 2, "synonymous_variant" if syn else "missense_variant", "SNV",
                      rate, rate, 0, rate, 0, "NA", "NA", "NA", "NA", 1])
        for k, sample in enumerate(samples):
            j, i = divmod(k, 96)
            r = (i + 5*j) % 19
            genotype = {"v1": "NA" if r in (3, 7) else int(r in (0, 1, 9, 12)),
                        "v2": int(r in (1, 3, 6)),
                        "v3": 2 if r in (0, 2) else "NA" if r in (16, 18) else int(r in (5, 6, 11)),
                        "v4": 2 if r == 18 else "NA" if r in (0, 8) else int(r in (5, 6, 10)),
                        "v5": i % 2}[variant]
            calls.append([gene, variant, sample[0], genotype])
    write(folder/"within.tsv", SAMPLES, samples)
    write(folder/"variants.tsv", SITES, sites)
    write(folder/"genotypes.tsv", "gene variant sample genotype", calls)
    write(folder/"duplicate.tsv", "gene variant sample genotype", calls + calls[-1:])
    write(folder/"few.tsv", SAMPLES, [r[:7]+[i % 19]+r[8:] for i, r in enumerate(samples)])

def read(path):
    require(path.is_file(), "Missing output " + path.name)
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        require(reader.fieldnames and len(reader.fieldnames) == len(set(reader.fieldnames)), "Invalid header")
        rows = list(reader)
        require(all(None not in r and None not in r.values() for r in rows), "Malformed " + path.name)
        return rows


def compare(expected, actual, key, numbers=""):
    def index(rows):
        result = {tuple(r[k] for k in key.split()): r for r in rows}
        require(len(result) == len(rows) > 0, "Empty or duplicate rows in " + actual.name)
        return result
    left, right = index(read(expected)), index(read(actual))
    require(left.keys() == right.keys(), "Different groups in " + actual.name)
    for name, ref in left.items():
        for col, val in ref.items():
            got = right[name][col]
            same = math.isclose(float(val), float(got), rel_tol=TOL, abs_tol=TOL) if col in numbers.split() else val == got
            require(same, f"Mismatch in {actual.name} for {name} {col}: expected {val}, got {got}")
    return list(right.values())


def invoke(args, root, name, cmd, code=0):
    out = root/name
    argv = [args.java, "-jar", args.jar, "ukb-collapse-meta", *cmd, "--out", out, "--no-config", "--no-log"]
    p = subprocess.run(argv, cwd=root, capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=180)
    require(p.returncode == code, f"{name} exited {p.returncode}. {(p.stdout+p.stderr)[-400:]}")
    state = out/"analysis-status.json"
    require(state.is_file() and json.loads(state.read_bytes())["exit_code"] == code, "Incorrect status for " + name)
    require((out/"WARNINGS.md").is_file(), "Missing warnings for " + name)
    if code:
        require(not list(out.rglob("*.tsv")), "Partial table left after " + name)
    return out


def carrier(mode, samples=None, calls="genotypes.tsv"):
    return ["carriers", "--samples", samples or mode+".tsv", "--variants", "variants.tsv",
            "--genotypes", calls, "--trait", "SYNTH", "--type", "quantitative", "--panel", "WES",
            "--ptv-revel", "exempt", "--rec-single", "exclude", "--unlisted", "error",
            "--transform", mode, "--individuals", "yes"]


def check(args, root, mode):
    out = invoke(args, root, mode, carrier(mode))
    key = "gene mask ancestry"
    counts = compare(root/(mode+"-counts.tsv"), out/"counts.tsv", key)
    assignments = compare(root/(mode+"-assignments.tsv"), out/"assignments.tsv", key+" sample")
    strata = out/"quantitative.tsv"
    fits = compare(root/(mode+"-fits.tsv"), strata, key, "beta se")
    original = digest(strata)
    meta = invoke(args, root, mode+"-meta", ["quantitative", "--input", strata])
    require(digest(strata) == original, "Quantitative strata changed during pooling")
    pools = compare(root/(mode+"-pool.tsv"), meta/"pooled.tsv", "gene mask",
                    "estimate lower upper se statistic p q q_p i_squared")
    decisions = read(meta/"decisions.tsv")
    require(len(decisions) == len(fits) and all(r["decision"] == "INCLUDED" for r in decisions), "Pooling decisions")
    require((len(counts), len(fits), len(pools), len(assignments)) == (9, 6, 2, 837), "Unexpected control sizes")
    return dict(contrasts=len(counts), fits=len(fits), pooled=len(pools), assignments=len(assignments),
                status_counts=Counter(r["status"] for r in counts),
                carrier_counts=Counter(r["status"] for r in assignments))


def negatives(args, root):
    invoke(args, root, "duplicate", carrier("within", calls="duplicate.tsv"), 2)
    invoke(args, root, "missing", carrier("within", calls="absent.tsv"), 3)
    gate = invoke(args, root, "few", carrier("within", samples="few.tsv"))
    audit = read(gate/"counts.tsv")
    require(len(audit) == 9 and all(r["status"] == "TOO_FEW_VALUES" for r in audit)
            and not read(gate/"quantitative.tsv"), "19 distinct values must suppress every estimate")
    invoke(args, root, "no-estimates", ["quantitative", "--input", gate/"quantitative.tsv"], 2)
    invoke(args, root, "absent-input", ["quantitative", "--input", root/"absent.tsv"], 3)
    return dict(fail2=2, skip3=2, checked_no_partial_tables=True, suppressed_contrasts=len(audit))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "rscript", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--examples", type=Path, help="New directory for the four synthetic replay tables")
    args = parser.parse_args()
    for dest in (args.out, args.examples):
        if dest is not None:
            require(not dest.exists() and not dest.is_symlink() and dest.parent.is_dir(),
                    "Choose a fresh output in an existing directory")
    if args.examples is not None:
        require(args.out.resolve() != args.examples.resolve(), "Output and examples must have distinct paths")
    for name in ("java", "jar", "rscript"):
        path = getattr(args, name).resolve(strict=True)
        require(path.is_file(), "Supply the file path for --"+name)
        setattr(args, name, path)
    before = digest(args.jar)
    with TemporaryDirectory(prefix="ukb-carriers-control-") as tmp:
        root = Path(tmp).resolve()
        inputs(root)
        program = root/"reference.R"
        program.write_text(ORACLE, encoding="utf-8")
        r = subprocess.run([args.rscript, "--vanilla", program], cwd=root, capture_output=True,
                           text=True, encoding="utf-8", errors="replace", timeout=180)
        require(r.returncode == 0, "R reference failed. " + (r.stdout+r.stderr)[-500:])
        hashes = {f: digest(root/f) for f in EXAMPLES}
        report = dict(status="PASS", jar_sha256=before, synthetic=True, samples=288, eligible=279,
                      variants=5, strata=3, tolerance=TOL, within=check(args, root, "within"),
                      supplied=check(args, root, "supplied"), failures=negatives(args, root))
        require(read(root/"within-fits.tsv") != read(root/"supplied-fits.tsv"), "Transforms did not differ")
        require(digest(args.jar) == before and hashes == {f: digest(root/f) for f in EXAMPLES}, "Changed input")
        if args.examples is not None:
            args.examples.mkdir(mode=0o700)
            for f in EXAMPLES:
                with (root/f).open("rb") as source, (args.examples/f).open("xb") as target:
                    shutil.copyfileobj(source, target)
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    print("PASS. Synthetic R047 complete-case carrier assignments, R fits and pooled effects agree.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore the Java executable, CLI JAR and Rscript.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, ArithmeticError, csv.Error, subprocess.SubprocessError) as exc:
        print("FAIL2. Check the discrepancy and use fresh outputs.", exc, file=sys.stderr)
        sys.exit(2)
