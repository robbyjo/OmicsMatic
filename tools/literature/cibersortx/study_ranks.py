"""Compare the P148 reported contrasts with reconstructed one- and two-sided tests in R and Java."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

from study_compare import CLAIMS, read


RSCRIPT = '''
a <- commandArgs(TRUE)
v <- read.delim(a[1],check.names=FALSE)
g <- read.delim(a[2]); stopifnot(identical(g$mixture,v$Mixture))
z <- read.delim(a[3])
run <- function(i,explicit){
    x <- v[[2]][g$group==z$first[i]]; y <- v[[2]][g$group==z$second[i]]
    exact <- if(explicit) length(x)<50 && length(y)<50 && !anyDuplicated(c(x,y)) else NULL
    suppressWarnings(wilcox.test(x,y,alternative=z$alternative[i],exact=exact))
}
fit <- lapply(seq_len(nrow(z)),run,explicit=TRUE)
z$W <- vapply(fit,function(x) unname(x$statistic),numeric(1))
z$p_value <- vapply(fit,function(x) x$p.value,numeric(1))
z$q_bh <- p.adjust(z$p_value,method="BH")
z$current_R_default_p <- vapply(lapply(seq_len(nrow(z)),run,explicit=FALSE),function(x) x$p.value,numeric(1))
z$current_R_default_q <- p.adjust(z$current_R_default_p,method="BH")
options(digits=17);write.table(z,a[4],sep="\\t",row.names=FALSE,quote=FALSE)
'''


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for n in ("root", "jar", "initial_results", "output"):
        ap.add_argument(n, type=Path)
    a = ap.parse_args()
    a.output.mkdir(parents=True, exist_ok=False)
    jar_sha = hashlib.file_digest(a.jar.open("rb"), "sha256").hexdigest()
    ranks = {}
    max_error = 0.
    for label, targets in CLAIMS.items():
        src = a.root/"work"/"immune-with-markers"/label
        supplied = a.initial_results/(label + "-contrasts.tsv")
        contrast = a.output/(label + "-two-sided.tsv")
        with contrast.open("w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=["first","second","alternative"],
                               delimiter="\t", lineterminator="\n")
            w.writeheader()
            for row in read(supplied):
                w.writerow(dict(row, alternative="two.sided"))
        dst = a.output/label
        subprocess.run(["java", "-XX:ActiveProcessorCount=2", "-jar", str(a.jar), "cibersortx",
                        "summarize-fractions", "--mode", "relative", "--fractions", str(src/"relative.tsv"),
                        "--groups", str(src/"groups.tsv"), "--contrasts", str(contrast),
                        "--adjust-by", "cell-type", "--out", str(dst)], check=True)
        both = {}
        for direction, spec, result in (("one_sided", supplied, a.initial_results/label),
                                        ("two_sided", contrast, dst)):
            r_out = a.output/(label + direction + "-R.tsv")
            subprocess.run(["Rscript", "--vanilla", "-e", RSCRIPT, str(src/"relative.tsv"),
                            str(src/"groups.tsv"), str(spec), str(r_out)], check=True)
            native, original = read(result/"contrasts.tsv"), read(r_out)
            assert len(native) == len(original) == 6
            for x, y in zip(native, original):
                assert all(x[k] == y[k] for k in ("first","second","alternative"))
                for key in ("W", "p_value", "q_bh"):
                    diff = abs(float(x[key]) - float(y[key]))
                    assert math.isfinite(diff) and diff < 1e-10
                    max_error = max(max_error, diff)
            both[direction] = {x["second"].split()[-1]: dict(x, current_R_default_p=y["current_R_default_p"],
                current_R_default_q=y["current_R_default_q"]) for x,y in zip(native,original) if x["first"] == "Subtype 3"}
        rows = []
        for group, p, q in targets:
            values = {direction: {k: float(records[group][k]) for k in ("W","p_value","q_bh","current_R_default_p","current_R_default_q")}
                      for direction, records in both.items()}
            rows.append(dict(first_group=3, second_group=int(group), published_p=p, published_q=q, **values))
        ranks[label] = rows
    scientific = json.loads((a.initial_results/"STUDY-COMPARISON.json").read_text())
    assert jar_sha == scientific["jar_sha256"]
    scientific["P148_published_one_sided_comparisons"] = dict(
        contrasts=ranks, independent_R_W_p_q_values=108,
        maximum_absolute_error_against_R=max_error,
        R_version=subprocess.check_output(["Rscript","-e","cat(R.version.string)"],text=True),
        reference_R_selection="Exact only if both N < 50 and the pooled values are untied, otherwise tie-corrected normal approximation with continuity correction.",
        interpretation="The five source-figure two-sided P-values agree more closely with the printed values. "
                       "The figure caption specifies one-sided tests. Source marker rounding and unreleased inputs "
                       "limit attribution of the difference. BH here spans six group pairs per immune cell class.")
    (a.output/"STUDY-COMPARISON.json").write_text(json.dumps(scientific, indent=2) + "\n")


if __name__ == "__main__":
    main()
