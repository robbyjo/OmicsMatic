# SPDX-License-Identifier: GPL-3.0-or-later
"""Check three studies against the original public supplements and base R."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from urllib.error import URLError
from zipfile import BadZipFile

import check_tpmi
import check_wgs
import check_x


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(test, message):
    if not test:
        raise ValueError(message)


BASE_R = r"""
tab <- function(path) read.delim(path, colClasses="character", quote="", check.names=FALSE,
                                 na.strings=c("NA","-","."), fileEncoding="UTF-8")
num <- function(x) as.numeric(x)
check <- function(x,y) {
    a <- num(x)
    b <- num(y)
    stopifnot(length(a)==length(b), identical(is.na(a),is.na(b)))
    ok <- !is.na(b)
    stopifnot(all(is.finite(a[ok])), all(is.finite(b[ok])),
              all(abs(a[ok]-b[ok]) <= 1e-10*pmax(1e-290,abs(b[ok])) | abs(a[ok]-b[ok]) < 1e-295))
}
for (study in c("tpmi","wgs","x")) {
    s <- tab(file.path(study,"result","summary.tsv"))
    d <- tab(file.path(study,"result",if(study=="x") "traits.tsv" else "pairs.tsv"))
    for (i in seq_len(nrow(s))) {
        k <- s$COMPARISON[i]
        if (study=="x") {
            a <- d[d$COHORT==s$FAMILY[i],]
            x <- switch(k,F_LDSC_GENESIS=a$F_LDSC,M_LDSC_GENESIS=a$M_LDSC,A_X=a$A)
            y <- switch(k,F_LDSC_GENESIS=a$FA,M_LDSC_GENESIS=a$MA,A_X=a$X)
        } else {
            a <- d[d$FAMILY==s$FAMILY[i] & d$COMPARISON==k,]
            x <- a$X
            y <- a$Y
        }
        use <- complete.cases(x,y)
        check(s$N[i],sum(use))
        check(s$SKIPPED[i],sum(!use))
        x <- num(x[use])
        y <- num(y[use])
        if (!length(x)) {
            stopifnot(is.na(s$P[i]),is.na(s$R[i]))
            next
        }
        test <- cor.test(x,y,method="pearson")
        check(s$R[i],test$estimate)
        check(s$P[i],test$p.value)
        check(s$MEAN_DIFFERENCE[i],mean(y-x))
        check(s$RMSE[i],sqrt(mean((y-x)^2)))
        r <- y[x!=0]/x[x!=0]
        check(s$MEDIAN_RATIO[i],median(r))
        check(s$MEAN_RATIO[i],mean(r))
    }
}
for (col in c("FX","MX","X","DIFF_X","DIFF_A")) {
    z <- num(d[[col]])/num(d[[paste0(col,"_SE")]])
    p <- pchisq(z^2,1,lower.tail=FALSE)
    check(d[[paste0(col,"_P")]],p)
    check(d[[paste0(col,"_FDR")]],ave(p,d$COHORT,FUN=function(x) p.adjust(x,"BH")))
}
h <- tab("tpmi/h2.tsv")
v <- tab("tpmi/scores.tsv")
cpt <- tab("tpmi/capture/capture.tsv")
stopifnot(!anyDuplicated(h$ID),!anyDuplicated(v$ID),setequal(h$ID,v$ID),identical(h$ID,cpt$ID))
h2 <- num(ifelse(h$KIND=="binary",h$LIABILITY_H2,h$OBSERVED_H2))
r2 <- num(v$R2[match(h$ID,v$ID)])
f <- ifelse(h2>0,r2/h2,NA_real_)
check(cpt$FRACTION,f)
stopifnot(all(cpt$Decision==ifelse(is.na(f),"SKIP",ifelse(f>.5,"INCLUDE","EXCLUDE"))))
cat(R.version.string)
"""


def verify(args):
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    jar = args.jar.resolve()
    before = sha(jar)
    cmd = [args.java, "-jar", jar, "ldsc-tools", "concordance"]
    checks = {key: module.validate(cmd, root / key)
              for key, module in (("tpmi", check_tpmi), ("wgs", check_wgs), ("x", check_x))}
    source = root / "verify.R"
    source.write_bytes(BASE_R.encode())
    version = subprocess.check_output([args.rscript, "--vanilla", source], cwd=root, text=True,
                                      env=dict(os.environ, LC_ALL="C", LANG="C")).strip()
    require(version.startswith("R version"), "Unexpected R output")
    require(before == sha(jar), "Executable changed")
    info = dict(jar_sha256=before, verifier_sha256=sha(Path(__file__)),
                source_sha256=sha(Path(check_tpmi.__file__)), control_sha256=sha(Path(check_x.__file__)),
                wgs_sha256=sha(Path(check_wgs.__file__)), checks=checks, r_version=version,
                r_sha256=sha(source), books=dict(R037=check_tpmi.BOOK, R037d=check_tpmi.DOC,
                                               R038=check_wgs.BOOK, R051=check_x.BOOK))
    with (root / "comparison.json").open("x", encoding="utf-8") as f:
        json.dump(info, f, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")
    print("Three studies and base R checked. Review the reported discrepancies and conflicts in comparison.json.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    try:
        verify(parser.parse_args())
    except (FileNotFoundError, TimeoutError, URLError) as exc:
        print(f"SKIP3. Restore Java, JAR, Rscript and public supplement access. Use a new directory. {exc}",
              file=sys.stderr)
        sys.exit(3)
    except (AssertionError, ValueError, OSError, KeyError, ArithmeticError, BadZipFile, subprocess.SubprocessError) as exc:
        print(f"FAIL2. Check the data version and failed assertion before retrying in a new folder. {exc}",
              file=sys.stderr)
        sys.exit(2)
