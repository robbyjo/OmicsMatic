#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare fixed-stratum quantitative variance and gene scores with REGENIE 4.1.3."""
import argparse
from collections import defaultdict
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import subprocess
import sys

fixture = runpy.run_path(str(Path(__file__).resolve().parents[1] / "regenie_five" / "verify.py"))
N, SITES, PROFILES = (fixture[k] for k in ("N", "SITES", "PROFILES"))
panel, expected, check, write, table = (fixture[k] for k in ("panel", "expected", "check", "write", "table"))
VC = {"ADD-SKAT", "ADD-ACATV", "ADD-SKATO-ACAT"}


def joint_inputs(root):
    # Midpoints preserve the independently assigned <= bins even on float conversion.
    # The analysis singleton J is not a singleton in the source stratum.
    strata = dict(L="0.000002", X="0.000002", M="0.00001", Z="0.000002", B="0.004",
                  C="0.0009", D="0.009", F="0.00009", J="0.0051")
    write(root / "freq", [f"{k} {v} {int(k in {'L','X','Z'})}" for k, v in strata.items()])
    write(root / "sets", ["G1 1 100 " + ",".join(strata), "G2 1 101 X,Z"])
    write(root / "annotations", [f"{vid} {gene} {category}"
                                for vid, _, _, _, gene, category, _, _ in SITES if vid in strata])
    write(root / "defs", ["plof loss", "five five", "any five,some", "all five,some,zero",
                          "plof_five loss,five", "plof_any loss,five,some", "plof_all loss,five,some,zero"])


def overlap(root, calls, first):
    """Sensitivity check. One additional B+C carrier breaks the original linear relation."""
    i = next(i for i in range(N) if all(c[i] == 0 for c in calls.values()))
    bed = root / "g.bed"
    data = bytearray(bed.read_bytes())
    for vid in ("B", "C"):
        k = 3 + list(calls).index(vid)*(N//4) + i//4
        shift = (i % 4)*2
        check((data[k] >> shift) & 3 == (0 if first else 3), "expected zero dosage")
        data[k] = (data[k] & ~(3 << shift)) | (2 << shift)
        calls[vid][i] = 1
    bed.write_bytes(data)


def basis_check(root, calls, eligible, aliases):
    """Exact rational QR pivot norms via Schur complements of the integer Gram matrix."""
    from fractions import Fraction
    java = root / "java"
    check("RANK REDUCTION" in (java / "WARNINGS.md").read_text(), "missing dependence warning")
    info = (root / "ref_sbat.info").read_text().splitlines()
    upstream = [aliases[r.split()[1]] for r in info[1:]]
    native = [r["ID"] for r in table(java / "sbat.tsv") if r["STATUS"] == "RETAINED"]
    keys = [k for k in eligible if k.startswith("G1.")]
    vectors = {k: [max(calls[v][i] for v in eligible[k]) for i in range(N)] for k in keys}
    gram = {k: {l: Fraction(sum(a*b for a, b in zip(x, y))) for l, y in vectors.items()}
            for k, x in vectors.items()}
    order = [k for k in upstream if k in vectors]
    independent = {k: dict(row) for k, row in gram.items()}
    selected = [k for k in native if k in vectors]
    check(len(order) == len(selected) and len(keys) == 35, "joint design")
    ties = []
    for pivot in order:
        norm = max(gram[k][k] for k in keys)
        check(gram[pivot][pivot] == norm > 0, ("invalid pivot", pivot))
        ties = [k for k in keys if gram[k][k] == norm]
        keys.remove(pivot)
        for a in keys:
            for b in keys:
                gram[a][b] -= gram[a][pivot] * gram[pivot][b] / norm
    check(all(gram[k][k] == 0 for k in keys), "unexplained rank")
    remaining = list(vectors)
    for pivot in selected:
        residual = independent[pivot][pivot]
        check(residual > 0, ("dependent native design", pivot))
        remaining.remove(pivot)
        for a in remaining:
            for b in remaining:
                independent[a][b] -= independent[a][pivot] * independent[pivot][b] / residual
    check(all(independent[k][k] == 0 for k in remaining), "native basis does not span all columns")
    return dict(rank=len(order), final_pivot_norm_squared=str(norm), final_ties=sorted(ties),
                upstream_only=sorted(set(order) - set(selected)), java_only=sorted(set(selected) - set(order)))


def compare(root, mapping, calls, joint, label, threshold):
    java = root / "java"
    variance = java / "variance" if joint else java
    eligible = {target: ids for target, ids in mapping.values()}
    chosen = {target: ids for target, ids in eligible.items() if target.endswith("." + label)}
    members = defaultdict(list)
    collapsed = 0
    for row in table(variance / "membership.tsv"):
        vid = row["VARIANT"]
        ac = sum(calls[vid])
        role = "COLLAPSED" if ac <= threshold else "SINGLE_SITE"
        check(int(row["ALT_COUNT"]) == ac and row["ROLE"] == role, row)
        members[row["ID"]].append(vid)
        collapsed += role == "COLLAPSED"
    check(members == chosen, ("variance membership", members.keys() ^ chosen.keys()))
    empty = {"G2.all." + label} if root.name.startswith("p127-") and root.name.endswith("-first") else set()
    excluded = table(variance / "excluded.tsv")
    check(len(excluded) == len(empty) and {r["ID"] for r in excluded if r["REASON"] == "EMPTY_MASK"} == empty,
          ("unexpected variance exclusion", excluded))
    results = table(variance / "results.tsv")
    check(len(results) == len(chosen)*3 and {(r["ID"], r["TEST"]) for r in results} ==
          {(k, t) for k in chosen for t in VC}, "missing variance tests")
    if joint:
        burden = defaultdict(list)
        for row in table(java / "burden" / "membership.tsv"):
            check(row["ORIGIN"] == "fixed", row)
            burden[row["ID"]].append(row["VARIANT"])
        check(burden == eligible and not table(java / "burden" / "excluded.tsv"), "burden sets")
        results += table(java / "burden" / "results.tsv") + table(java / "results.tsv")
        components = defaultdict(list)
        for row in table(java / "components.tsv"):
            components[row["SET"], row["TEST"]].append(row["SOURCE"])
        for gene in ("G1", "G2"):
            for test in ("BURDEN-ACAT", "ACATV-ACAT", "SKATO-ACAT", "GENE_P"):
                ids = eligible if test == "BURDEN-ACAT" else chosen
                want = [k for k in ids if k.startswith(gene + ".")]
                if test == "GENE_P":
                    want = ["BURDEN-ACAT", "SBAT", "ACATV-ACAT", "SKATO-ACAT"]
                check(sorted(components[gene, test]) == sorted(want), (gene, test, components[gene, test]))
        aliases = {}
        for target in eligible:
            gene, mask, value = target.split(".", 2)
            prefix = gene + "." + mask
            aliases[prefix + "." + ("singleton" if value == "SINGLETON" else value.removeprefix("LE_"))] = target
        singletons = {}
    else:
        aliases = {name: t for name, (t, _) in mapping.items()}
        # Upstream adds singleton burdens for observed singletons within the literal sets.
        singletons = {k.removesuffix(".all") + ".singleton": ["J"]
                      for k, (_, ids) in mapping.items() if "J" in ids}
    printed = {}
    for line in (root / "ref_masks.snplist").read_text().splitlines():
        key, _, _, ids = line.split()
        check(key not in printed, key)
        printed[key] = ids.split(",")
    check(printed == {**{k: eligible[v] for k, v in aliases.items()}, **singletons}, "upstream memberships")
    raw = (root / "ref_Y.regenie").read_text().splitlines()
    ref = {}
    extras = []
    for line in raw[2:]:
        row = dict(zip(raw[1].split(), line.split(), strict=True))
        test, name = row["TEST"], row["ID"]
        if not joint and test == "ADD":
            extras.append(name)
            continue
        key = aliases.get(name, name), test
        check(key not in ref, key)
        ref[key] = row
    if not joint:
        check(sorted(extras) == sorted(printed), "unexpected upstream burdens")
    actual = {(r["ID"], r["TEST"]): r for r in results}
    check(len(actual) == len(results) and ref.keys() == actual.keys(), ref.keys() ^ actual.keys())
    basis = basis_check(root, calls, eligible, aliases) if joint else {}
    differences = []
    errors = {"scores": {}, "sbat_and_gene_p": {}}
    for key, r in actual.items():
        source = ref[key]
        check(source["CHROM"] == r["CHROM"] and int(source["N"]) == int(r["N"]) == N, key)
        if joint:
            check(source["GENPOS"] == r["GENPOS"], key)
            if key[0] in ("G1", "G2"):
                check(source["EXTRA"] == r["EXTRA"], (key, source["EXTRA"], r["EXTRA"]))
        numerical = "SBAT" in key[1] or key[1] == "GENE_P"
        group = errors["sbat_and_gene_p" if numerical else "scores"]
        fields = ["CHISQ", "LOG10P"]
        if key[1] == "ADD":
            fields += ["A1FREQ", "BETA", "SE"]
        for field in fields:
            tol = (0.005 if field == "CHISQ" else 0.001) if numerical else 1e-10
            a, b = float(source[field]), float(r[field])
            check(math.isfinite(a) and math.isfinite(b), (key, field, a, b))
            if not math.isclose(a, b, rel_tol=5.1e-6, abs_tol=tol):
                check(numerical and key[0] == "G1" and joint and len(basis["final_ties"]) > 1 and
                      len(basis["upstream_only"]) == len(basis["java_only"]) == 1,
                      ("unexplained difference", key, field, a, b))
                differences.append(dict(gene=key[0], test=key[1], field=field, upstream=a, java=b))
            group[field] = max(group.get(field, 0.), abs(a-b))
    return dict(scores=len(actual), g1_basis=basis, outside_tolerance=differences,
                empty_masks=sorted(empty), variance_memberships=sum(map(len, members.values())), collapsed=collapsed,
                variance_scores=3*len(chosen), burden_scores=len(eligible) if joint else 0,
                gene_p=sum(t == "GENE_P" for _, t in ref), max_absolute_error=errors)


def replay(root, run, java, calls, mapping, first):
    """Refit SBAT alone on the reference design. No reference coefficient or score is a fit input."""
    eligible = {t: ids for t, ids in mapping.values()}
    keys, annotations, defs, bim = [], [], [], []
    info = (root / "ref_sbat.info").read_text().splitlines()
    data = bytearray([108, 27, 1])
    code = [0, 2, 3] if first else [3, 2, 0]
    for line in info[1:]:
        gid, mask, bin_name = line.split()[1].split(".", 2)
        if gid != "G1":
            continue
        label = "SINGLETON" if bin_name == "singleton" else "LE_" + bin_name
        ids = eligible[f"{gid}.{mask}.{label}"]
        dosage = [max(calls[v][i] for v in ids) for i in range(N)]
        check(1 < sum(dosage) < N, "expected non-singleton minor alleles")
        for k in range(0, N, 4):
            data.append(sum(code[dosage[k+i]] << (2*i) for i in range(4)))
        index = len(keys) + 1
        keys.append(f"V{index}")
        bim.append(f"1 V{index} 0 {index+99} " + ("A T" if first else "T A"))
        annotations.append(f"V{index} G1 C{index}")
        defs.append(f"D{index} C{index}")
    (root / "basis.bed").write_bytes(data)
    (root / "basis.fam").write_bytes((root / "g.fam").read_bytes())
    write(root / "basis.bim", bim)
    write(root / "basis.set", ["G1 1 100 " + ",".join(keys)])
    write(root / "basis.def", defs)
    write(root / "basis.anno", annotations)
    run(root, java + ["regenie-tools", "--method", "rgc-java", "--genotypes", "basis", "--phenotypes", "pheno",
                      "--phenotype-columns", "Y", "--loco", "loco", "--allele-order", "first" if first else "last",
                      "--min-mac", "1", "--seed", "17", "--sbat-draws", "10", "--aaf-bins", "1",
                      "--set-list", "basis.set", "--annotations", "basis.anno", "--masks", "basis.def",
                      "--vc-max-aaf", "1", "--out", "replay", "--no-config", "--no-log"])
    rows = table(root / "replay" / "sbat.tsv")
    check([r["ID"] for r in rows] == [f"G1.D{i+1}.all" for i in range(len(keys))] and
          all(r["STATUS"] == "RETAINED" for r in rows), "replay column order")
    source = (root / "ref_Y.regenie").read_text().splitlines()
    ref = {r["TEST"]: r for r in (dict(zip(source[1].split(), line.split(), strict=True)) for line in source[2:])
           if r["ID"] == "G1" and "SBAT" in r["TEST"]}
    fit = {r["TEST"]: r for r in table(root / "replay" / "results.tsv") if "SBAT" in r["TEST"]}
    check(len(fit) == 3 and fit.keys() == ref.keys(), "replay tests")
    errors = {}
    for field, tolerance in [("LOG10P", .001), ("CHISQ", .005)]:
        errors[field] = max(abs(float(ref[k][field]) - float(fit[k][field])) for k in fit)
        check(errors[field] <= tolerance, ("same-basis SBAT", root.name, field, errors[field]))
    # Isolate the consequence for GENE_P using the three original native ACAT summaries.
    # Only the SBAT input changes. No original output file is rewritten.
    components = {r["SOURCE"]: float(r["LOG10P"]) for r in table(root / "java" / "components.tsv")
                  if r["SET"] == "G1" and r["TEST"] == "GENE_P"}
    def acat():
        p = [10**(-v) for v in components.values()]
        check(len(p) == 4 and all(1e-8 < x < .999 for x in p), "ordinary Cauchy region")
        stat = sum(math.tan(math.pi*(.5-x)) for x in p) / len(p)
        return -math.log10(.5 - math.atan(stat)/math.pi)
    native = next(float(r["LOG10P"]) for r in table(root / "java" / "results.tsv")
                  if r["ID"] == "G1" and r["TEST"] == "GENE_P")
    check(abs(native - acat()) < 1e-10, "native four-way ACAT")
    components["SBAT"] = float(fit["ADD-BURDEN-SBAT"]["LOG10P"])
    gene = next(float(r[11]) for r in map(str.split, source[2:]) if r[2] == "G1" and r[7] == "GENE_P")
    delta = abs(acat() - gene)
    check(delta <= .001, ("same-basis gene combination", delta))
    return dict(columns=len(keys), sbat_rows=len(fit), max_absolute_error=errors, recombined_gene_log10p_error=delta)


def verify(args):
    args.out.mkdir()
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", LC_ALL="C")
    executable = str(args.regenie.resolve())
    java = [args.java, "-jar", str(args.jar.resolve())]

    def run(folder, command, expected_code=0):
        p = subprocess.run(command, cwd=folder, env=env, timeout=180, capture_output=True)
        check(p.returncode == expected_code, (command[0], folder.name, p.returncode, p.stdout[-650:], p.stderr[-650:]))
        if expected_code:
            dest = folder / command[command.index("--out")+1]
            marker = {2: "FAIL2", 3: "SKIP3"}[expected_code]
            check(marker in (dest / "WARNINGS.md").read_text() and marker.encode() in p.stderr
                  and not list(dest.glob("*.tsv")), ("partial results", dest))
        return p.stdout.strip()

    check(run(args.out, [executable, "--version"]) == b"v4.1.3", "Supply original REGENIE 4.1.3")
    cases = {}
    for profile in ("overlap", "joint", *PROFILES):
        for first in (False, True):
            joint = profile in ("joint", "overlap")
            mode = "p152-methods" if joint else profile
            zero = first and mode.startswith("p127")
            threshold = 17 if first else 0
            cutoff = ("0.01" if first else "0.005") if joint else PROFILES[mode][int(first)]
            label = ("LE_" if mode == "p152-methods" else "LT_") + cutoff
            case = profile + ("-first" if first else "-last")
            root = args.out / case
            root.mkdir()
            calls = panel(root, first)
            if profile == "overlap":
                overlap(root, calls, first)
            mapping = expected(root, mode, zero)
            source = java + ["missense-votes", "five", "--input", "calls.tsv", "--build", "GRCh38",
                             "--calls", "binary", "--profile", mode, "--out", "votes"]
            if mode.startswith("p127"):
                source.extend(["--p127-all", "zero" if zero else "inclusive"])
            run(root, source)
            ref = [executable, "--step", "2", "--bed", "g", "--ignore-pred", "--qt",
                   "--threads", "1", "--seed", "17", "--bsize", "100", "--minMAC", "1", "--phenoFile", "pheno",
                   "--phenoColList", "Y", "--set-list", "sets", "--anno-file", "annotations", "--mask-def", "defs",
                   "--build-mask", "max", "--write-mask-snplist", "--vc-MACthr", str(threshold),
                   "--strict-check-burden", "--out", "ref"]
            cmd = java + ["regenie-tools", "--method", "rgc-java" if joint else "vc-java",
                          "--phenotypes", "pheno", "--phenotype-columns", "Y", "--loco", "loco", "--genotypes", "g",
                          "--allele-order", "first" if first else "last", "--genome-build", "b38", "--min-mac", "1",
                          "--five-votes", "votes", "--five-vc-bin", label, "--vc-mac-thr", str(threshold),
                          "--no-log", "--no-config"]
            if first:
                ref.append("--ref-first")
            if joint:
                joint_inputs(root)
                ref.extend(["--aaf-bins", "0.0001,0.001,0.005,0.01", "--vc-maxAAF", cutoff, "--rgc-gene-p",
                            "--sbat-napprox", "10", "--sbat-verbose", "--aaf-file", "freq", "--set-singletons"])
            else:
                mapping = {k: (t, ids) for k, (t, ids) in mapping.items() if t.endswith("." + label)}
                for name, col in (("sets", 0), ("annotations", 1)):
                    lines = (root / name).read_text().splitlines()
                    write(root / name, [l for l in lines if l.split()[col] + ".M.all" in mapping])
                ref.extend(["--aaf-bins", "1", "--vc-maxAAF", "1", "--vc-tests", "skat,acatv,skato-acat"])
                cmd.extend(["--vc-tests", "skat,acatv,skato-acat"])
            run(root, ref)
            run(root, cmd + ["--out", "java"])
            cases[case] = dict(five_vc_bin=label, threshold=threshold, zero_only=zero,
                               **compare(root, mapping, calls, joint, label, threshold))
            if joint:
                cases[case]["same_basis_replay"] = replay(root, run, java, calls, mapping, first)
            if case == "joint-last":
                run(root, cmd + ["--out", "conflict", "--vc-max-aaf", "0.005"], 2)
                run(root, cmd + ["--out", "wrong", "--five-bins", "LE_0.01"], 2)
                missing = list(cmd)
                missing[cmd.index("votes")] = "absent"
                run(root, missing + ["--out", "missing"], 3)
                changed = root / "votes" / "counts.tsv"
                contents = changed.read_bytes()
                changed.write_bytes(contents + b"\n")
                run(root, cmd + ["--out", "edited"], 2)
                changed.write_bytes(contents)
    summary = dict(cases=cases, subjects=N, skipped_missing=3, rejected_changed_file=2,
                   rejected_conflict=2, rejected_inconsistent_bins=2,
                   version="4.1.3", executable_sha256=hashlib.sha256(args.regenie.read_bytes()).hexdigest(),
                   source="https://github.com/rgcgithub/regenie/tree/v4.1.3",
                   scope="Synthetic autosomal quantitative tests on BED with zero offsets.",
                   relative_tolerance=5.1e-6, absolute_tolerance=1e-10,
                   sbat_and_gene_p_absolute_tolerance=dict(CHISQ=0.005, LOG10P=0.001))
    for field in ("scores", "variance_scores", "burden_scores", "variance_memberships", "collapsed", "gene_p"):
        summary[field] = sum(case[field] for case in cases.values())
    summary["outside_tolerance_rows"] = sum(len({d["test"] for d in case["outside_tolerance"]})
                                           for case in cases.values())
    summary["within_tolerance_rows"] = summary["scores"] - summary["outside_tolerance_rows"]
    if summary["outside_tolerance_rows"]:
        print("WARNING. Tied pivots changed SBAT and GENE_P. Check outside_tolerance, g1_basis and "
              "same_basis_replay in comparison.json before interpreting the scores.", file=sys.stderr)
    write(args.out / "comparison.json", [json.dumps(summary, sort_keys=True, indent=2)])
    print(len(cases), "comparisons,", summary["within_tolerance_rows"], "of", summary["scores"],
          "rows within tolerance,", summary["outside_tolerance_rows"], "outside tolerance")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--regenie", type=Path, required=True)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    for path in (args.jar, args.regenie):
        if not path.is_file():
            print("SKIP3. Restore", path, file=sys.stderr)
            return 3
    try:
        verify(args)
    except (ValueError, KeyError, IndexError, StopIteration, ArithmeticError, OSError, subprocess.SubprocessError) as error:
        print("FAIL2. Check the runtime, masks and comparison details. Retry in a fresh directory.", error, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
