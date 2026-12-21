# SPDX-License-Identifier: GPL-3.0-or-later
"""Check LDSC inference against four public supplements, the archived P140 script and base R."""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from urllib.error import URLError
from zipfile import BadZipFile

import check_ratio
import check_screens
import check_welch


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(test, message):
    if not test:
        raise ValueError(message)


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def bh(cmd, root, profile, method, selected):
    folder = root / (profile + "-" + method)
    folder.mkdir()
    reference = table(root / profile / "input.tsv")
    rows = [r for r in reference if selected(r)]
    path = folder / "input.tsv"
    dest = folder / "result"
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    subprocess.run([*cmd, "--profile", profile, "--input", path, "--adjustment", method,
                    "--complete", "true", "--out", dest], check=True)
    decisions = dest / "decisions.tsv"
    results = table(decisions)
    require([r["ID"] for r in results] == [r["ID"] for r in rows], "Family membership changed")
    families = {}
    for row in results:
        require(row["SOURCE"] == method, "Wrong P source")
        families.setdefault(row["FAMILY"], []).append(row)
    for group in families.values():
        col = "REPORTED_P" if method == "bh-reported" else "P"
        ordered = sorted(group, key=lambda r: float(r[col]))
        best = 1.
        for i in range(len(ordered), 0, -1):
            row = ordered[i-1]
            best = min(best, float(row[col])*len(ordered)/i)
            require(math.isclose(best, float(row["ADJUSTED"]), rel_tol=2e-12), row["ID"])
            expected = "INCLUDE" if best < .05 else "EXCLUDE"
            require(row["Decision"] == expected, "Incorrect BH decision")
            if profile == "r040":
                require((float(row["REPORTED_FDR"]) < .05) == (best < .05), "Unexpected S21 threshold")
    return dict(rows=len(results), families=len(families),
                included=sum(row["Decision"] == "INCLUDE" for row in results),
                inputs={path.name: sha(path)}, outputs={decisions.name: sha(decisions)})


def delta(cmd, root):
    folder = root / "delta"
    folder.mkdir()
    path = folder / "input.tsv"
    dest = folder / "result"
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow("ID FAMILY ADJUSTED_H2 ADJUSTED_SE BASE_H2 BASE_SE COV".split())
        for i in range(720):
            a, b = (i % 19-4)/64, (3+i % 11)/64
            sa, sb = (3+i % 7)/256, (4+i % 13)/256
            rho = (-.9921875, -.5, 0, .25, .75, .9921875)[i % 6]
            writer.writerow((f"v{i}", f"f{i % 5}", a, sa, b, sb, rho*sa*sb))
    subprocess.run([*cmd, "--profile", "p140-delta", "--input", path, "--adjustment", "bh-computed",
                    "--complete", "true", "--out", dest], check=True)
    decisions = dest / "decisions.tsv"
    observed = table(decisions)
    for first, second in zip(table(path), observed, strict=True):
        require(all(first[k] == second[k] for k in first), "Changed delta inputs")
        a, sa, b, sb, cov = (float(first[k]) for k in "ADJUSTED_H2 ADJUSTED_SE BASE_H2 BASE_SE COV".split())
        ratio = a/b
        se = math.sqrt((sa**2+ratio**2*sb**2-2*ratio*cov)/b**2)
        z = (1-ratio)/se
        for key, value in dict(RATIO=ratio, SE=se, Z=z, P=math.erfc(abs(z)/math.sqrt(2))).items():
            require(math.isclose(float(second[key]), value, rel_tol=2e-10, abs_tol=1e-300),
                    f"{first['ID']} {key} delta comparison")
    require(len(observed) == 720, "Delta count")
    return dict(rows=len(observed), inputs={path.name: sha(path)}, outputs={decisions.name: sha(decisions)})


# Run independently of any R user profile or project libraries.
BASE_R = r"""
options(warn=2)
read.tab <- function(path) read.delim(path, quote="", check.names=FALSE, stringsAsFactors=FALSE)
check <- function(x,y) {
    stopifnot(length(x)==length(y), all(is.finite(x)), all(is.finite(y)),
              all(abs(x-y) <= 2e-10 * pmax(abs(y), 1e-290)))
}
for (name in c("r040","p140","r040-bh-reported","p140-bh-computed","delta")) {
    x <- read.tab(file.path(name, "result", "decisions.tsv"))
    if (startsWith(name,"r040")) {
        z <- x$ESTIMATE/x$SE
        p <- ifelse(x$TEST=="rg", 2*pnorm(-abs(z)), pnorm(-z))
        q <- if (name=="r040") x$REPORTED_FDR else ave(x$REPORTED_P,x$FAMILY,FUN=function(v)p.adjust(v,"BH"))
    } else {
        if (name=="delta") {
            d <- read.tab(file.path(name, "input.tsv"))
            ratio <- d$ADJUSTED_H2/d$BASE_H2
            se <- vapply(seq_len(nrow(d)), function(i) {
                v <- matrix(c(d$ADJUSTED_SE[i]^2,d$COV[i],d$COV[i],d$BASE_SE[i]^2),2)
                g <- c(1,-ratio[i])/d$BASE_H2[i]
                sqrt(drop(t(g) %*% v %*% g))
            }, 0.)
            check(x$RATIO,ratio)
            check(x$SE,se)
        }
        z <- (1-x$RATIO)/x$SE
        p <- pchisq(z^2,1,lower.tail=FALSE)
        q <- if (name=="p140") vapply(p,function(v)p.adjust(v,"fdr"),0.) else
             ave(p,x$FAMILY,FUN=function(v)p.adjust(v,"fdr"))
    }
    check(x$Z,z)
    check(x$P,p)
    check(x$ADJUSTED,q)
    stopifnot(all(x$Decision==ifelse(q < .05,"INCLUDE","EXCLUDE")))
}
x <- read.tab("p131/result/decisions.tsv")
for (cut in c(4,7)) {
    s <- x[x$Z_MIN==cut,]
    mask <- s$H2_Z>cut
    stopifnot(sum(mask)==unique(s$TESTS), all((s$Decision=="INCLUDE") == (mask & s$COV_P < .05/sum(mask))))
}
reps <- read.tab("p203/replicates.tsv")
w <- read.tab("p203/result/welch.tsv")
for (i in seq_len(nrow(w))) {
    sub <- reps[reps$FAMILY==w$FAMILY[i],]
    a <- sub$ENRICHMENT[sub$GROUP==w$GROUP_A[i]]
    b <- sub$ENRICHMENT[sub$GROUP==w$GROUP_B[i]]
    t <- t.test(a,b,var.equal=FALSE)
    check(w$P[i],t$p.value)
    check(w$T[i],t$statistic)
    check(w$DF[i],t$parameter)
}
cat(R.version.string)
"""


def verify(args):
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    jar = args.jar.resolve()
    before = sha(jar)
    cmd = [args.java, "-jar", jar, "ldsc-tools", "inference"]
    checks = check_screens.validate(cmd, root)
    checks["p140"] = check_ratio.validate(cmd, root / "p140")
    checks["p203"] = check_welch.validate(cmd, root / "p203")
    mismatched = [r["ID"] for r in table(root / "r040/result/decisions.tsv") if r["PRECISION"] == "CONFLICT"]
    require(mismatched == ["TableS22_" + str(n) for n in checks["r040"]["s22_precision_mismatch_rows"]],
            "Rounding conflict list changed")
    checks["r040-bh-reported"] = bh(cmd, root, "r040", "bh-reported", lambda r: r["TEST"] != "rg")
    checks["p140-bh-computed"] = bh(cmd, root, "p140", "bh-computed", lambda r: True)
    require(checks["p140-bh-computed"]["included"] == 0, "Pooled P140 decisions")
    checks["delta"] = delta(cmd, root)
    source = root / "verify.R"
    source.write_bytes(BASE_R.encode())
    version = subprocess.check_output([args.rscript, "--vanilla", source], cwd=root, text=True,
                                      env=dict(os.environ, LC_ALL="C", LANG="C")).strip()
    require(version.startswith("R version"), "Unexpected R output")
    require(before == sha(jar), "Executable changed")
    info = dict(jar_sha256=before, verifier_sha256=sha(Path(__file__)),
                source_sha256=sha(Path(check_screens.__file__)), control_sha256=sha(Path(check_ratio.__file__)),
                welch_sha256=sha(Path(check_welch.__file__)), books=dict(check_screens.BOOKS,
                P140=check_ratio.BOOK, P203=check_welch.BOOK), checks=checks, r_version=version,
                r_sha256=sha(source), archive=check_ratio.ARCHIVE, script=check_ratio.SCRIPT)
    with (root / "comparison.json").open("x", encoding="utf-8") as f:
        json.dump(info, f, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")
    print("Four studies, two complete-family comparisons, 720 delta controls and base R passed.")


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
    except (ValueError, OSError, KeyError, ArithmeticError, BadZipFile, subprocess.SubprocessError) as exc:
        print(f"FAIL2. Check the data version and failed assertion before retrying in a new folder. {exc}",
              file=sys.stderr)
        sys.exit(2)
