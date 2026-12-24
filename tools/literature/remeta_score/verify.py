#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Validate packaged REMETA score tests against synthetic v0.9.0 results and independent calculations."""
import argparse
from collections import defaultdict
import csv
import gzip
import json
import math
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
from fixture import BINS, COHORTS, GENES, MASKS, N, RHOS, prepare, text
from original import ACATV, BURDEN, SKAT, SKATO, SHA256, check, sha


def rows(path):
    with path.open(encoding="utf8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def near(a, b, message, atol=2e-11):
    check(math.isfinite(float(a)) and math.isfinite(float(b))
          and math.isclose(float(a), float(b), rel_tol=2e-12, abs_tol=atol), (message, a, b))


def acat(values):
    if len(values) == 1:
        return values[0]
    terms = [math.tan(math.pi * (.5 - min(.999, p))) for p in values]
    return math.atan2(1, math.fsum(terms)/len(terms))/math.pi


def mask_key(r):
    return r["gene"] + "." + r["mask"] + "." + r["bin"], r["test"]


def combine(root, published):
    masks, genes = rows(root / "results.tsv"), rows(root / "gene.tsv")
    family = defaultdict(list)
    for r in masks:
        if r["test"] == "SKAT":
            check(r["merge_log10p"] == "NA", "SKAT counted twice")
            continue
        p = float(r["p"])
        value = float(format(p, ".6g")) if published else p
        near(-math.log10(value), r["merge_log10p"], "mask probability sent to ACAT")
        family[r["gene"], r["test"]].append(value)
    for g in GENES:
        components = []
        for test in ("ACATV", "BURDEN", "SKATO-ACAT"):
            ps = family[g, test]
            label = test if test == "SKATO-ACAT" else test + "-ACAT"
            row, = [r for r in genes if r["gene"] == g and r["test"] == label]
            check(int(row["n"]) == len(ps) and row["group"] == "ALL", (g, label))
            components.append(acat(ps))
            near(components[-1], row["p"], (g, label))
        row, = [r for r in genes if r["gene"] == g and r["test"] == "GENE_P"]
        check(int(row["n"]) == 3, row)
        near(acat(components), row["p"], "three-family gene P")


def reference(root, ref, observed):
    masks, genes = rows(root / "results.tsv"), rows(root / "gene.tsv")
    actual = {mask_key(r): r for r in masks}
    actual.update({(r["gene"], r["test"]): r for r in genes})
    check(len(masks) == 28 and len(genes) == 8 and len(actual) == 36, "Java score coverage")
    models = {BURDEN: "BURDEN", SKAT: "SKAT", SKATO: "SKATO-ACAT", ACATV: "ACATV",
              BURDEN+"_ALL": "BURDEN-ACAT", SKATO+"_ALL": "SKATO-ACAT",
              ACATV+"_ALL": "ACATV-ACAT", "GENE_P_ALL": "GENE_P"}
    refrows = rows(ref / "gene.tsv") + [r for r in rows(ref / "merge.tsv") if r["Alt"] == "set"]
    errors = defaultdict(list)
    for r in refrows:
        key = r["Name"], models[r["Model"]]
        x = actual.pop(key)
        info = dict(field.split("=", 1) for field in r["Info"].split(";") if "=" in field)
        if "NVAR" in info:
            check(x["n"] == info["NVAR"], (key, "NVAR"))
        delta = abs(float(x["log10p"]) - float(info["LOG10P"]))
        errors[key[1]].append(delta)
        check(delta <= 5.2e-7 and float(format(float(x["p"]), ".6g")) == float(r["Pval"]),
              (key, "original", info["LOG10P"], r["Pval"], "Java", x["log10p"], x["p"]))
    check(not actual, "unmatched score")
    with gzip.open(ref / "original.gene.snplist.remeta.gz", "rt", encoding="ascii") as inp:
        pairs = [line.strip().split("\t") for line in inp]
    ref_members = {key: value.split(",") for key, value in pairs}
    check(len(pairs) == len(ref_members) == 16, "reference mask coverage")
    scores = rows(root.parent / "scores.tsv")
    aac = defaultdict(int)
    for r in scores:
        aac[r["ID"]] += int(r["AAC"])
    wanted = {}
    for key, ids in ref_members.items():
        wanted[key, "BURDEN"] = ids
        if key.endswith(".0.01"):
            wanted[key, "SKATO-ACAT"] = ids
            wanted[key, "ACATV"] = [vid for vid in ids if aac[vid] >= 5]
    check(observed == wanted, "ordered variant membership, including the ACATV minimum count")
    return {k: dict(rows=len(v), max_log10_error=max(v)) for k, v in sorted(errors.items())}


def calculate(folder, name, conditional=False):
    """Rebuild signed scores and covariance entries using the generator's independent long tables."""
    root = folder / name
    cohort, scores, total, number, ld = {}, defaultdict(float), defaultdict(int), defaultdict(int), {}
    for r in rows(folder / "scores.tsv"):
        c, vid = r["COHORT"], r["ID"]
        scores[vid] += float(r["SCORE"])
        total[vid] += int(r["AAC"])
        number[vid] += int(r["N"])
        cohort[c, vid] = float(r["VAR"])
        ld[vid, vid] = ld.get((vid, vid), 0.) + cohort[c, vid]
    for r in rows(folder / "ld.tsv"):
        i, j, c = r["ID1"], r["ID2"], r["COHORT"]
        value = float(r["CORR"]) * math.sqrt(cohort[c, i] * cohort[c, j])
        ld[i, j] = ld[j, i] = ld.get((i, j), 0.) + value
    if conditional:
        for line in (folder / "sets").read_text().splitlines():
            ids = line.split()[3].split(",")
            z = ids[-1]
            for i in ids[:-1]:
                scores[i] -= ld.get((i, z), 0.) * scores[z]/ld[z, z]
                for j in ids[:-1]:
                    ld[i, j] = ld.get((i, j), 0.) - ld.get((i, z), 0.) * ld.get((z, j), 0.) / ld[z, z]
    check(len(rows(root / "pooled.tsv")) == (16 if conditional else 18), "pooled coverage")
    for r in rows(root / "pooled.tsv"):
        vid = r["id"]
        near(r["score"], scores[vid], vid)
        near(r["variance"], ld[vid, vid], vid)
        near(r["overall_aaf"], total[vid]/(2*number[vid]), vid)
        check(int(r["cohorts"])*N == number[vid], vid)
    members, weights = defaultdict(list), {}
    for r in rows(root / "membership.tsv"):
        vid, key = r["id"], mask_key(r)
        members[key].append(vid)
        f = total[vid]/(2*number[vid])
        beta = 25*(1-f)**24
        weight = {"BURDEN": 1, "SKATO-ACAT": beta, "ACATV": beta**2*f*(1-f)}[key[1]]
        near(r["weight"], weight, key)
        weights[vid, key[1]] = weight
    for r in rows(root / "results.tsv"):
        if r["test"] != "BURDEN":
            continue
        ids = members[mask_key(r)]
        u = math.fsum(scores[i] for i in ids)
        v = math.fsum(ld.get((i, j), 0.) for i in ids for j in ids)
        near(r["score"], u, "burden score")
        near(r["variance"], v, "burden variance")
        near(r["p"], math.erfc(abs(u) / math.sqrt(2*v)), "burden probability")
    grid = rows(root / "rho.tsv")
    check(len(grid) == 4*len(RHOS), "rho count")
    for r in grid:
        ids = members[r["gene"] + "." + r["mask"] + "." + r["bin"], "SKATO-ACAT"]
        u = [scores[vid] * weights[vid, "SKATO-ACAT"] for vid in ids]
        t = min(float(r["rho"]), .999)
        near(t, r["effective_rho"], "effective rho")
        near(r["q"], (1-t)*sum(x*x for x in u) + t*sum(u)**2, "SKATO quadratic form")
    return members



def verify(args):
    root, ref = args.out.resolve(), args.original.resolve()
    root.mkdir(parents=True)
    metadata = prepare(root)
    original = json.loads((ref / "original.json").read_text(encoding="utf8"))
    check(original["executable_sha256"] == SHA256, "Incorrect REMETA binary")
    outputs = {"gene.tsv", "merge.tsv"}
    inputs = {"scores.tsv", "ld.tsv", "sets", "groups", "masks", "annotation.gz"}
    inputs.update(c + suffix for c in COHORTS for suffix in (".htp.gz", ".ld.txt"))
    check(set(original["hashes"]) == inputs | outputs, "incomplete original manifest")
    for name, digest in original["hashes"].items():
        check(sha((root if name in inputs else ref) / name) == digest, ("hash mismatch", name))

    studies = ["cohort\thtp\tld"] + [f"{c}\t{c}.htp.gz\t{c}.ld.txt" for c in COHORTS]
    text(root / "studies.tsv", studies)

    def run(name, expected=0, **changes):
        opts = dict(studies="studies.tsv", trait="Y", set_list="sets", anno_file="annotation.gz",
                    mask_def="masks", burden_aaf_bins=",".join(BINS), genep_def="groups", out=name)
        opts.update(changes)
        cmd = [args.java.resolve(), "-jar", args.jar.resolve(), "remeta", "score", "--no-log", "--no-config"]
        for k, v in opts.items():
            cmd.extend(["--" + k.replace("_", "-"), v])
        proc = subprocess.run(cmd, cwd=root, capture_output=True, encoding="utf8", errors="replace")
        check(proc.returncode == expected, (name, proc.returncode, proc.stdout, proc.stderr))
        if expected:
            reason = {3: "SKIP3", 2: "FAIL2"}[expected]
            check(reason in proc.stdout + proc.stderr and
                  reason in (root / name / "WARNINGS.md").read_text(encoding="utf8") and
                  not list((root / name).glob("*.tsv")), (name, reason))
        return proc.returncode

    run("java")
    members = calculate(root, "java")
    combine(root / "java", True)
    per_test = reference(root / "java", ref, members)
    run("full", merge_precision="full")
    combine(root / "full", False)
    check(calculate(root, "full") == members, "changed full-precision memberships")
    original_genes = [r for r in rows(ref / "merge.tsv") if r["Alt"] == "set"]
    labels = {BURDEN+"_ALL": "BURDEN-ACAT", SKATO+"_ALL": "SKATO-ACAT",
              ACATV+"_ALL": "ACATV-ACAT", "GENE_P_ALL": "GENE_P"}
    full = {(r["gene"], r["test"]): float(r["log10p"]) for r in rows(root / "full" / "gene.tsv")}
    deltas = {}
    for r in original_genes:
        key = r["Name"], labels[r["Model"]]
        log, = [float(s[7:]) for s in r["Info"].split(";") if s.startswith("LOG10P=")]
        deltas["/".join(key)] = abs(full.pop(key) - log)
    check(not full and len(deltas) == 8, "incomplete full-precision comparison")

    targets, condition = [], []
    for line in (root / "sets").read_text().splitlines():
        prefix, vid = line.rsplit(",", 1)
        targets.append(prefix)
        condition.append(line.split()[0] + " " + vid)
    text(root / "condition.sets", targets)
    text(root / "condition.map", condition)
    run("adjusted", set_list="condition.sets", condition_map="condition.map")
    check(calculate(root, "adjusted", True) == members, "changed conditional membership")
    combine(root / "adjusted", True)

    text(root / "missing.tsv", [line.replace("B.ld.txt", "missing.ld") for line in studies])
    text(root / "broken.tsv", [line.replace("B.ld.txt", "bad.ld") for line in studies])
    bad = (root / "B.ld.txt").read_text().splitlines()
    bad[5] = "0 99 0.25"
    text(root / "bad.ld", bad)
    report = dict(executable_sha256=SHA256, version=original["version"], synthetic=True,
                  scores=metadata["scores"], ld_pairs=metadata["pairs"], pooled_variants=18,
                  masks=28, combined=8, reference_rows=36, per_test=per_test,
                  memberships=sum(map(len, members.values())), rho_rows=4*len(RHOS),
                  max_log10_error=max(x["max_log10_error"] for x in per_test.values()),
                  full_merge_log10_errors=deltas, conditional_burdens=16,
                  skipped_missing_ld=run("missing", 3, studies="missing.tsv"),
                  rejected_invalid_ld=run("broken", 2, studies="broken.tsv"),
                  rejected_duplicate_bin=run("duplicate", 2, burden_aaf_bins="0.01,0.01"))
    text(root / "comparison.json", [json.dumps(report, indent=2, sort_keys=True)])
    print("Verified all 36 printed probabilities and 16 independently conditioned burden tests.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "original", "out"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    for src in (args.java, args.jar, args.original / "original.json", args.original / "gene.tsv",
                args.original / "merge.tsv", args.original / "original.gene.snplist.remeta.gz"):
        if not src.is_file():
            print("SKIP3. Restore the missing executable or original result", src, file=sys.stderr)
            return 3
    try:
        verify(args)
    except (OSError, ValueError, KeyError, IndexError, ArithmeticError, csv.Error, subprocess.SubprocessError) as error:
        print("FAIL2. Check the fixture, executable and original result files. Retry in a new directory.",
              error, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
