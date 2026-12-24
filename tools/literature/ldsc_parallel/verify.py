#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline comparison with two source functions and independent GWAS matrices.

Use Python 3.11+, JDK 21, R/psych, and the packages requested by both source
functions. See docs/literature/genomicsem-parallel.md. No installation.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess as sp
from xml.etree import ElementTree as ET

PINS = {
    "example": "21fff945c2ccfa20a52403d679da552c517eb5d379f27ee1d663085894e60f25",
    "park": "85172282ce552ac8f5ab5868c7e4be4377d7df7cddef9458ddaaa5a7f75a2c87",
    "current": "5e89ae6924263477e0e33ae02d76335b57ce3a8ecdcf880d7f7bb57ec58ce4c5",
    "matrix": "15217b44510165e3de5baed77e1f796d6dd93d73609cc5156c3bfe3c13195587",
}
CASES = {
    "park": ("park", "_Stand", 1000, 42, .95, True),
    "raw": ("current", "", 500, 197, .95, False),
    "stand": ("current", "_Stand", 100, 192, .90, True),
}
MODES = ("FULL", "DIAGONAL", "FA_FULL", "FA_DIAGONAL")
EXPORT = r'''args=commandArgs(TRUE)
load(args[1])
x=LDSCoutput_risk_taking
w=function(a,lab,nm) {
  t=c(paste(c("id",lab),collapse="\t"),vapply(seq_along(lab),function(i)
          paste(c(lab[i],sprintf("%.17g",a[i,])),collapse="\t"),""))
  writeLines(t,nm)
}
labels=colnames(x$S)
stopifnot(length(labels)==4,identical(labels,colnames(x$S_Stand)))
pair=unlist(lapply(seq_along(labels),function(i)paste(labels[i],labels[i:length(labels)],sep=":")))
for(suffix in c("","_Stand")){
 w(x[[paste0("S",suffix)]],labels,paste0("S",suffix,".tsv"))
 w(x[[paste0("V",suffix)]],pair,paste0("V",suffix,".tsv"))
}

m=as.matrix(read.delim(args[2],row.names=1,check.names=FALSE))
score=psych::KMO(m)
smooth=Matrix::nearPD(m,corr=TRUE)
fit=psych::fa(as.matrix(smooth$mat),fm="minres",nfactors=1,SMC=FALSE,warnings=FALSE,rotate="none")
writeLines(sprintf("%.17g",c(eigen(m)$values,fit$values,score$MSAi,score$MSA)),"observed.txt")
for (name in c("V","V_Stand")){
 a=as.matrix(read.delim(paste0(name,".tsv"),row.names=1,check.names=FALSE))
 e=eigen(a,symmetric=TRUE)
 z=as.matrix(read.delim(paste0(name,"-lapack.tsv"),header=FALSE))
 u=t(z[,-1])
 writeLines(sprintf("%.17g",c(diag(crossprod(u,e$vectors)),max(abs(e$values-z[,1])),
        max(abs(u%*%diag(z[,1])%*%t(u)-a)))),paste0(name,"-check.txt"))
}
'''
BASIS = r'''import org.netlib.lapack.Dsyevr;
import org.netlib.util.intW;
import java.nio.file.*;
public class Basis {
 public static void main(String[] args)throws Exception {
  var lines=Files.readAllLines(Path.of(args[0]));
  int n=lines.size()-1;
  double[] a=new double[n*n],u=new double[n*n],d=new double[n];
  for(int j=0;j<n;j++)for(int i=j;i<n;i++)a[j*n+i]=Double.parseDouble(lines.get(i+1).split("\t")[j+1]);
  intW count=new intW(0),status=new intW(0);
  Dsyevr.dsyevr("V","A","L",n,a,0,n,0,0,0,0,0,count,d,0,u,0,n,new int[2*n],0,new double[64*n],0,64*n,new int[10*n],0,10*n,status);
  for(int i=n-1;i>=0;i--){
   System.out.print(d[i]);
   for(int j=0;j<n;j++)System.out.print("\t"+u[i*n+j]);
   System.out.println();
  }
 }
}
'''


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(folder, *args, expected=0):
    proc = sp.run([str(a) for a in args], cwd=folder, stdin=sp.DEVNULL,
                  stdout=sp.PIPE, stderr=sp.PIPE, timeout=1800)
    if proc.returncode != expected:
        msg = (proc.stdout + proc.stderr)[-1800:].decode(errors="replace")
        if proc.returncode == 3:
            raise FileNotFoundError(msg)
        raise ValueError(f"{Path(args[0]).name} exited {proc.returncode}. {msg}")
    return proc.stdout


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def numbers(path):
    return list(map(float, path.read_text(encoding="ascii").split()))


def export(a):
    d = a.work
    (d / "export.R").write_text(EXPORT.split("for (name in")[0], encoding="ascii")
    run(d, a.rscript, "--vanilla", "export.R", a.example, a.matrix)
    (d / "Basis.java").write_text(BASIS, encoding="ascii")
    for name in ("V", "V_Stand"):
        raw = run(d, a.java, "-cp", a.jar, "Basis.java", name + ".tsv")
        (d / (name + "-lapack.tsv")).write_bytes(raw)
    (d / "check.R").write_text("for (name in" + EXPORT.split("for (name in")[1], encoding="ascii")
    run(d, a.rscript, "--vanilla", "check.R")
    checked = {}
    for name in ("V", "V_Stand"):
        data = numbers(d / (name + "-check.txt"))
        require(len(data) == 12 and max(data[-2:]) < 1e-12, f"Covariance reconstruction failed for {name}")
        checked[name] = dict(reversed_ranks=[i+1 for i, x in enumerate(data[:-2]) if x < -.999999],
                             smallest_absolute_dot=min(map(abs, data[:-2])),
                             max_spectrum_error=data[-2], max_covariance_error=data[-1])
    return checked


def command(a, dest, *flags, expected=0):
    run(a.work, a.java, "-jar", a.jar, "genomicsem-tools", "parallel",
        *flags, "--out", dest, expected=expected)
    if expected:
        report = json.loads((dest / "analysis-status.json").read_text())
        require(report["exit_code"] == expected and not list(dest.glob("*.tsv")), "Invalid partial output")
        marker = "SKIP3" if expected == 3 else "FAIL2"
        require(marker in (dest / "WARNINGS.md").read_text(), "Missing failure action")


def study(a):
    dest = a.work / "observed"
    command(a, dest, "--profile", "p150", "--covariance", a.matrix, "--observed-only", "true",
            "--fa", "true", "--rscript", a.rscript)
    require(not (dest / "retention.tsv").exists(), "Do not infer study counts")
    x, kmo = read(dest / "observed.tsv"), read(dest / "kmo.tsv")
    expected = numbers(a.work / "observed.txt")
    measured = [float(s[key]) for key in ("pca", "fa") for s in x]
    measured += [float(s["msa"]) for s in kmo] + [float(kmo[0]["overall"])]
    require(len(expected) == len(measured) == 22, "Unexpected observed matrix")
    maximum = max(abs(i-j) for i, j in zip(expected, measured))
    require(maximum < 1e-10, "Observed PCA, FA or KMO discrepancy")
    return dict(observed=x, kmo=kmo, max_abs_reference_error=maximum, checked_fields=22,
                study_sampling_matrix_supplied=False, retention_computed=False)


def compare(a, case, source, suffix, count, seed, percentile, fa):
    s, v = f"S{suffix}.tsv", f"V{suffix}.tsv"
    ref = a.work / ("ref-" + case)
    args = [s, v, ref, seed, count, percentile, "true", str(fa).lower()]
    run(a.work, a.rscript, "--vanilla", Path(__file__).with_name("compare.R"),
        getattr(a, source), *args)
    original = read(ref / "original.tsv")
    samples = read(ref / "draws.tsv")
    output = dict(source=source, seed=seed, percentile=percentile, replicates=count,
                  input_sha256={f: sha(a.work / f) for f in (s, v)})
    for backend in ("native", "r_sampling"):
        dest = a.work / (case + "-" + backend)
        flags = ["--profile", "p150" if source == "park" else "current", "--covariance", s,
                 "--sampling", v, "--seed", seed, "--replicates", count, "--percentile", percentile,
                 "--diagonal", "true"]
        if backend == "r_sampling":
            flags.extend(["--rscript", a.rscript, "--fa", str(fa).lower()])
        command(a, dest, *flags)
        actual = read(dest / "parallel.tsv")
        draws = read(dest / "draws.tsv")
        ret = read(dest / "retention.tsv")
        decisions = read(dest / "source-counts.tsv")
        modes = MODES if fa and backend == "r_sampling" else MODES[:2]
        require([r["mode"] for r in decisions] == [r["mode"] for r in ret] == list(modes), "Mode order")
        require(len(actual) == 4*len(modes) and len(draws) == count*len(actual), "Wrong simulation size")
        require(len(list(ET.parse(dest / "scree.svg").iter("{http://www.w3.org/2000/svg}polyline")))
                == 3*len(modes), "Incomplete scree plot")
        results = {}
        for m, mode in enumerate(modes):
            rows = [r for r in actual if r["mode"] == mode]
            upstream = [r for r in original if r["mode"] == mode]
            sims = [r for r in draws if r["mode"] == mode]
            refs = [r for r in samples if r["mode"] == mode]
            require(len(rows) == len(upstream) == 4 and len(sims) == len(refs) == count*4, "Missing ranks")
            for i, (x, y) in enumerate(zip(sims, refs)):
                for r in (x, y):
                    require(int(r["replicate"]) == i//4+1 and int(r["rank"]) == i%4+1, "Draw order")
            require(all(i == int(x["rank"]) == int(y["rank"])
                        for i, (x, y) in enumerate(zip(rows, upstream), 1)), "Rank order")

            def errors(first, second, field):
                diff = [abs(float(x[field])-float(y[field])) for x, y in zip(first, second)]
                require(all(map(math.isfinite, diff)), "Nonfinite error")
                return max(diff)

            observed = errors(rows, upstream, "observed")
            limit = errors(rows, upstream, "threshold")
            simulated = errors(sims, refs, "eigenvalue")
            require(observed < 1e-10, "Observed eigenvalue mismatch")
            exact = max(limit, simulated) < 1e-10
            if backend == "r_sampling":
                require(exact, f"{case} {mode} R simulation mismatch {limit} {simulated}")
            counts = {r["source_count"] for r in upstream}
            require(len(counts) == 1, "Original count differs by rank")
            decision = decisions[m]["source_count"]
            if exact:
                require(decision in counts, "Source decision mismatch")
            results[mode] = dict(checked_eigenvalues=len(sims), max_abs_draw_error=simulated,
                                 max_abs_threshold_error=limit, max_abs_observed_error=observed,
                                 draws_match_within_1e_10=exact, reference_count=counts.pop(),
                                 reported_count=decision, last_above=ret[m]["last_above"])
        output[backend] = results
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in (*PINS, "java", "jar", "rscript", "work", "out"):
        parser.add_argument("--" + name, type=lambda x: Path(x).resolve(), required=True)
    a = parser.parse_args()
    if a.work.exists() or a.out.exists():
        parser.error("Supply new --work and --out paths")
    try:
        for name, pin in PINS.items():
            require(sha(getattr(a, name)) == pin, f"Check --{name} against the pinned public input")
        a.work.mkdir()
        basis = export(a)
        observed = study(a)
        results = {name: compare(a, name, *settings) for name, settings in CASES.items()}
        command(a, a.work / "missing", "--covariance", a.matrix, "--sampling", "absent.tsv", expected=3)
        command(a, a.work / "no-fa", "--covariance", a.matrix, "--observed-only", "true",
                "--fa", "true", expected=3)
        command(a, a.work / "invalid", "--covariance", a.matrix, "--sampling", "V.tsv", expected=2)
        report = dict(jar_sha256=sha(a.jar), script_sha256=sha(Path(__file__)),
                      oracle_sha256=sha(Path(__file__).with_name("compare.R")), source_sha256=PINS,
                      basis=basis, p150_rounded_only=observed, independent_example=results,
                      negative_checks=dict(missing=3, missing_fa_runtime=3, incompatible_matrix=2))
        with a.out.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(report, f, indent=2, allow_nan=False)
            f.write("\n")
        for name, result in results.items():
            for mode, stats in result["native"].items():
                if not stats["draws_match_within_1e_10"]:
                    print("WARNING.", name, mode, "draws differ. Inspect basis and use --rscript for R sampling.")
        print("Checked two source functions. Study thresholds remain unverified.")
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. {exc}. Restore the missing prerequisite and retry in a new directory.\n")
    except (OSError, KeyError, ValueError, ET.ParseError, sp.TimeoutExpired) as exc:
        parser.exit(2, f"FAIL2. {exc}. Check inputs and runtime versions and retry in a new directory.\n")


if __name__ == "__main__":
    main()
