# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native PRS-CS with frozen original profiles and new 22-chromosome controls."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "src/test/resources/org/jlinalg/genetics/prscs-reference"
LOCK = ROOT / "src/main/resources/org/jlinalg/omics/prscs-runtime-lock.json"
PROFILE = "source-fbc9ec0"
GRID = ("auto", "1e-6", "1e-4", "0.01", "1")
TEMPLATE = ROOT / "examples/prs-cs-tools/current-beta-se-auto-both.json"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(argv, folder, name):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
    env.pop("JLINALG_PRSCS_HOME", None)
    with (folder / (name + ".log")).open("xb") as f:
        result = subprocess.run(argv, cwd=folder, env=env, stdout=f, stderr=subprocess.STDOUT)
    require(result.returncode == 0, f"{name} failed in {folder}")


def fixture():
    sums = DATA / "SHA256SUMS"
    require(digest(sums) == "411ed3157ca7e0af882a4c50f4742b336565314f1a3591fbcd9077ac35b56f23", "Fixture pins")
    for line in sums.read_text().splitlines():
        expected, file = line.split("  ", 1)
        require(digest(DATA / file) == expected, file)
    return json.loads((DATA / "posterior-provenance.json").read_bytes())


def synthetic(folder):
    """Two distinct LD blocks per autosome. Include target reversals and strand complements."""
    import h5py
    import numpy as np
    ref = folder / "ldblk_ukbb_synthetic"
    ref.mkdir()
    info = ["CHR SNP BP A1 A2 MAF"]
    bim = []
    sst = ["SNP A1 A2 BETA SE"]
    for chrom in range(1, 23):
        with h5py.File(ref / f"ldblk_ukbb_chr{chrom}.hdf5", "w") as h:
            for block in (1, 2):
                size = 2 + block
                start = (block-1)*3
                names = []
                for index in range(start, start+size):
                    name = f"rsT{chrom}v{index}"
                    names.append(name.encode("ascii"))
                    bp = 1000*(index+1)
                    info.append(f"{chrom} {name} {bp} A C {0.11+index*.055:.3f}")
                    alleles = ("A C", "C A", "T G", "G T")[index % 4]
                    bim.append(f"{chrom} {name} 0 {bp} {alleles}")
                    beta = ((index + 2*chrom) % 11 - 4.75) * .004
                    sst.append(f"{name} A C {beta:.6f} 0.015")
                group = h.create_group(f"blk_{block}")
                group.create_dataset("snplist", data=np.array(names, dtype="S16"))
                idx = np.arange(size)
                r = ((-1)**block)*(.1+chrom/100)
                matrix = r**abs(idx[:, None]-idx[None, :])
                group.create_dataset("ldblk", data=matrix, compression="gzip")
    for path, values in ((ref / "snpinfo_ukbb_hm3", info), (folder / "target.bim", bim[::-1]),
                         (folder / "beta-se.txt", [sst[0], *sst[:0:-1]])):
        path.write_text("\n".join(values)+"\n", encoding="ascii")


def schedule(phi):
    return (1000, 500, 5) if phi == "auto" else (100, 50, 5)


def generate(folder, home):
    fixture()
    spec = json.loads(LOCK.read_bytes())["profiles"][PROFILE]
    source = home / "sources" / PROFILE
    for name, record in spec["files"].items():
        require(digest(source / name) == record["sha256"], "Unexpected original source " + name)
    folder.mkdir(parents=True)
    synthetic(folder)
    base = [sys.executable, "-B", source / "PRScs.py", "--ref_dir="+str(folder / "ldblk_ukbb_synthetic"),
            "--bim_prefix="+str(folder / "target"), "--sst_file="+str(folder / "beta-se.txt"),
            "--n_gwas=20000", "--a=1", "--b=0.5", "--seed=916", "--write_psi=TRUE", "--beta_std=FALSE"]
    for phi in GRID:
        dest = folder / phi
        dest.mkdir()
        iterations, burnin, thin = schedule(phi)
        args = [*base, f"--n_iter={iterations}", f"--n_burnin={burnin}", f"--thin={thin}"]
        if phi != "auto":
            args.append("--phi="+phi)
        # Omitting --chrom exercises the original default autosomal run.
        for mode in ("mean", "draws"):
            prefix = dest / mode
            prefix.mkdir()
            run([*args, "--write_pst="+str(mode == "draws").upper(),
                 "--out_dir="+str(prefix / "result")], prefix, "original")
            require(len(list(prefix.glob("*_pst_eff_*.txt"))) == 22, "Missing reference chromosome")
        print("reference", phi, flush=True)
    files = {p.relative_to(folder).as_posix(): digest(p) for p in sorted(folder.rglob("*"))
             if p.is_file() and p.suffix != ".log"}
    (folder / "manifest.json").write_text(json.dumps(files, sort_keys=True), encoding="utf8")


def read_table(path):
    with path.open(encoding="utf8") as f:
        return list(csv.reader(f, delimiter="\t"))


def fit(cli, folder, data, profile, fmt, units, phi, posterior, large=False):
    recipe = json.loads(TEMPLATE.read_bytes())
    iterations, burnin, thin = schedule(phi) if large else (40, 20, 5)
    kind = "ukbb" if large else "1kg"
    recipe.update(profile=profile, engine="native", format=fmt, phi=phi, out="result",
                  summary=str(data / (fmt+".txt")), reference=str(data / ("ldblk_"+kind+("_synthetic" if large else "_eur"))),
                  iterations=str(iterations), burnin=str(burnin), thin=str(thin),
                  chromosomes=",".join(map(str, range(1, 23))) if large else "1,22",
                  seed="916" if large else "17", posterior=posterior)
    recipe.update({"effect-units": units, "target-bim": str(data / "target.bim"),
                   "trait-kind": "binary" if fmt.startswith("or") else "quantitative",
                   "reference-kind": kind, "write-psi": "false" if profile == "1.0.0" else "true",
                   "p-floor": "original-floor-with-warning" if fmt.endswith("-p") else "error",
                   "score-export": "none" if posterior == "draws" else "per-allele",
                   "maximum-model-variants": "500", "maximum-posterior-cells": "20000"})
    if profile != PROFILE:
        recipe["legacy-use"] = "offline-reproduction"
    folder.mkdir(parents=True)
    (folder / "recipe.json").write_text(json.dumps(recipe), encoding="utf8")
    run([*cli, "--options-file", "recipe.json"], folder, "java")
    out = folder / "result"
    require(json.loads((out / "analysis-status.json").read_bytes())["status"] == "passed-with-review-warnings",
            "Native fit not admitted")
    require(not (out / "runtime").exists() and "Native Java" in (out / "WARNINGS.md").read_text(encoding="utf8"),
            "Native engine expected")
    return out


def compare(out, original, mode, chromosomes, psi):
    table = "posterior-means.tsv" if mode == "mean" else "posterior-draws.tsv"
    observed = read_table(out / table)[1:]
    expected, shrinkage = [], []
    for c in chromosomes:
        effect, = original.glob(f"*_pst_eff_*_chr{c}.txt")
        expected.extend(read_table(effect))
        if psi:
            path, = original.glob(f"*_pst_psi_*_chr{c}.txt")
            shrinkage.extend(read_table(path))
    require(len(observed) == len(expected) > 0, "Wrong variant count")
    errors, psi_errors = [], []

    def check_row(x, y, differences, snp):
        require(len(x) == len(y) > 0, f"{snp} column count")
        for value, printed in zip(x, y):
            v, p = float(value), float(printed)
            err = abs(v-p)
            require(math.isfinite(v) and math.isfinite(p) and err <= 1e-12+1e-6*abs(p),
                    f"{table} {snp}: {value} versus {printed}")
            differences.append(err)

    for x, y in zip(observed, expected):
        require(x[:5] == y[:5], f"Marker identity/order mismatch {x[1]}")
        check_row(x[7:], y[5:], errors, x[1])
    if psi:
        local = read_table(out / "shrinkage.tsv")[1:]
        require(len(local) == len(shrinkage) == len(expected), "Wrong local shrinkage length")
        for x, y in zip(local, shrinkage):
            require(x[1] == y[0], "Local shrinkage row order")
            check_row(x[2:], y[1:], psi_errors, x[1])
    if mode == "mean":
        scores = read_table(out / "score-weights.tsv")[1:]
        require(len(scores) == len(observed), "Missing mean weights")
        for w, x in zip(scores, observed):
            require(w[:3] == [x[1], x[3], x[4]] and w[4] == x[5], "Scoring allele mismatch")
            p = float(x[5])
            scale = (2*p*(1-p))**.5 if x[6] == "standardized" else 1
            require(math.isclose(float(w[3]), float(x[7])/scale, rel_tol=1e-13), "Score units")
    return dict(rows=len(expected), effects=len(errors), local_shrinkage=len(psi_errors),
                max_abs_error=max(errors), max_psi_error=max(psi_errors, default=0), sha256=digest(out / table))


def validate(folder, controls, java, jar):
    provenance = fixture()
    cli = [java, "-jar", jar, "prs-cs-tools"]
    report = {}
    files = json.loads((controls / "manifest.json").read_bytes())
    require(all(digest(controls / k) == v for k, v in files.items()), "Control changed")
    for case in provenance["cases"]:
        label = case["label"]
        original = DATA / "original-outputs" / label
        units = "standardized" if case["standardized"] else "per-allele"
        phi = "auto" if case["shrinkage"] == "auto" else "0.01"
        dest = fit(cli, folder / label, DATA, case["profile"], case["format"], units, phi, case["output"])
        report[label] = compare(dest, original, case["output"], [1, 22], case["profile"] != "1.0.0")
    require(len(report) == 56, "Archived comparisons")
    print("archived", len(report), flush=True)
    for phi in GRID:
        dest = fit(cli, folder / phi, controls, PROFILE, "beta-se", "per-allele", phi, "both", True)
        for mode in ("mean", "draws"):
            key = "autosomes-"+phi+"-"+mode
            report[key] = compare(dest, controls / phi / mode, mode, range(1, 23), True)
            require(report[key]["rows"] == 154, "Full autosomal panel")
        print("checked", phi, flush=True)
    (folder / "comparison.json").write_bytes((json.dumps(report, indent=2, sort_keys=True, allow_nan=False)+"\n").encode())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", type=Path, required=True)
    parser.add_argument("--home", type=Path, help="Generate controls with the pinned source")
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--out", type=Path)
    opts = parser.parse_args()
    if opts.home:
        generate(opts.controls.resolve(), opts.home.resolve())
    elif opts.jar and opts.out:
        validate(opts.out.resolve(), opts.controls.resolve(), opts.java, opts.jar.resolve())
    else:
        parser.error("Supply --home to generate or --jar and --out to compare")
