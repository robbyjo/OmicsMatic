# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline WebGestalt checks using local P020 files, human Hallmarks and a synthetic control."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verify_dia_ranks import HASHES, base, prepare

H_SHA = "03730ab793d91274c9a0bf432e75ef48e9bd88298d334f23e6008539b2ee916b"
DRAWS = 1000
TOL = 1e-10


def study(opt):
    hallmarks = opt.source / "H.tsv"
    if base.digest(hallmarks.read_bytes()) != H_SHA:
        raise ValueError("Restore the pinned human Hallmarks H.tsv")
    sets = {}
    for row in base.read(hallmarks):
        sets.setdefault(row["gs_name"], []).append(row["gene_symbol"])
    assert len(sets) == 50
    # prepare verifies both original P020 checksums before making the DIA inputs.
    matrix, layout, retained, _, _ = prepare(opt)
    dia = base.execute(opt, opt.out / "dia", "perseus", "dia", matrix, layout,
                       "--first", "TMX", "--second", "CTR", "--permutations", "all",
                       "--seed", "7", "--rank-by", "p")
    with (opt.source / "p020.tsv").open(encoding="utf8", newline="") as src:
        records = csv.DictReader(src, delimiter="\t", quoting=csv.QUOTE_NONE)
        symbols = {r["Protein.Group"]: r["Genes"].strip() for r in records}
    rows = base.read(dia / "ranked.tsv")
    assert len(rows) == len(retained) and {r["protein_id"] for r in rows} == set(retained)
    grouped = {}
    unmapped = multiple = 0
    for row in rows:
        symbol = symbols[row["protein_id"]]
        if not symbol:
            unmapped += 1
        elif ";" in symbol:
            multiple += 1
        else:
            grouped.setdefault(symbol, []).append(float(row["score"]))
    # Preserve first occurrence in the full DIA ranking for tied means.
    ranking = [(g, math.fsum(v) / len(v)) for g, v in grouped.items()]
    ranking.sort(key=lambda pair: -pair[1])
    counts = dict(contrast="TMX minus CTR", rank_by="p", dia_permutations="all", dia_seed=7,
                  retained_groups=len(rows), excluded_unmapped=unmapped, excluded_multi=multiple,
                  mapped_groups=sum(map(len, grouped.values())),
                  genes_with_multiple_groups=sum(len(v) > 1 for v in grouped.values()),
                  mapping="Single nonempty Genes field, excluding semicolon lists. Arithmetic mean "
                          "of group scores per gene, ties in first DIA rank order. Exact symbol match.")
    return ranking, sets, counts


def control():
    scores = [23, 18, 16, 13, 10, 7, 4, 2, -1, -3, -5, -8, -11, -12, -15, -19]
    ranked = [(f"g{i}", s) for i, s in enumerate(scores, 1)]
    subsets = [(1, 2, 3, 4), (13, 14, 15, 16), (2, 5, 8, 10, 12),
               (3, 6, 9, 11, 15), (1, 7, 8, 12, 14, 16), (4, 9, 13)]
    sets = {f"s{k}": [f"g{i}" for i in subset] for k, subset in enumerate(subsets, 1)}
    assert set().union(*sets.values()) == {g for g, _ in ranked}
    return ranked, sets


def check_results(folder, ranking, sizes):
    actual = [(r["gene"], float(r["score"])) for r in base.read(folder / "ranking.tsv")]
    assert actual == ranking, "Rank order or scores changed"
    rows = base.read(folder / "results.tsv")
    assert [row["set"] for row in rows] == list(sizes), "Missing or unexpected eligible sets"
    for row in rows:
        assert int(row["size"]) == sizes[row["set"]]
        assert all(math.isfinite(float(row[k])) for k in ("es", "nes", "p", "fdr"))
        assert 0 <= float(row["p"]) <= 1 and 0 <= float(row["fdr"]) <= 1
        assert row["pass"] == str(float(row["fdr"]) < .05).lower()
        assert 1 <= int(row["peak"]) <= len(ranking)
    return rows


def compare(java, other, fields):
    assert [r["set"] for r in java] == [r["set"] for r in other]
    errors = dict.fromkeys(fields, 0.)
    for a, b in zip(java, other, strict=True):
        for key in fields:
            delta = abs(float(a[key]) - float(b[key]))
            assert delta <= TOL, (key, delta)
            errors[key] = max(errors[key], delta)
        assert a["peak"] == b["peak"] and a["leading_edge"] == b["leading_edge"]
    return errors


def check(opt, ranking, sets, synthetic=False):
    folder = opt.out / ("synthetic" if synthetic else "p020")
    folder.mkdir()
    assert all(math.isfinite(score) for _, score in ranking)
    ranked = base.write(folder / "ranked.tsv", ["gene", "score"], ranking)
    gmt = folder / "sets.gmt"
    with gmt.open("x", encoding="utf8", newline="") as dst:
        for name, members in sets.items():
            dst.write("\t".join([name, "na", *members]) + "\n")
    genes = {g for g, _ in ranking}
    minimum = 3 if synthetic else 10
    overlap = {k: len(genes.intersection(v)) for k, v in sets.items()}
    sizes = {k: n for k, n in overlap.items() if minimum <= n <= 500 and n < len(genes)}
    assert len(sizes) >= 2
    java = folder / "java"
    upstream = folder / "webgestaltr"
    cli = [opt.java, "-jar", opt.jar, "perseus", "webgestalt", "--input", ranked,
           "--gmt", gmt, "--permutations", str(DRAWS), "--no-log", "--no-config"]
    if synthetic:
        cli.extend(["--min-size", "3"])
    extra = ["--save-permutations", "yes"] if synthetic or opt.extended else []
    subprocess.run([*cli, "--out", java, "--seed", "7", *extra], check=True, timeout=360)
    subprocess.run([*cli, "--out", upstream, "--engine", "webgestaltr", "--rscript", opt.rscript],
                   check=True, timeout=720)
    native = check_results(java, ranking, sizes)
    external = check_results(upstream, ranking, sizes)
    metrics = dict(ranked_genes=len(genes), sets=len(sets), tested_sets=len(sizes),
                   minimum_overlap=minimum, maximum_overlap=500,
                   genes_in_any_set=len(genes.intersection(set().union(*sets.values()))),
                   max_abs_es_error_webgestaltr=compare(native, external, ["es"])["es"],
                   java_passing=sum(r["pass"] == "true" for r in native),
                   positive_es=sum(float(r["es"]) > 0 for r in native))
    if synthetic:
        assert len(sizes) == len(sets) and 0 < metrics["positive_es"] < len(sets)
    if synthetic or opt.extended:
        reference_gmt = gmt
        if not synthetic:
            reference_gmt = folder / "matched.gmt"
            with reference_gmt.open("x", encoding="utf8", newline="") as dst:
                for name in sizes:
                    matched = dict.fromkeys(g for g in sets[name] if g in genes)
                    dst.write("\t".join([name, "na", *matched]) + "\n")
        reference = folder / "reference.tsv"
        orders = java / "permutations.tsv"
        assert len(orders.read_text(encoding="utf8").splitlines()) == DRAWS
        subprocess.run([opt.rscript, "--vanilla", HERE / "webgestalt_reference.R",
                        java / "ranking.tsv", reference_gmt, orders, reference], check=True, timeout=120)
        expected = base.read(reference)
        metrics["max_abs_error_fixed_draws"] = compare(native, expected, ["es", "nes", "p", "fdr"])
        assert all(r["pass"] == str(float(e["fdr"]) < .05).lower()
                   for r, e in zip(native, expected, strict=True))
        metrics["fixed_draws_peak_leading_and_pass_verified"] = True
    if not synthetic and opt.extended:
        higher = folder / "higher"
        args = list(cli)
        args[args.index("--permutations") + 1] = "10000"
        subprocess.run([*args, "--out", higher, "--seed", "7"], check=True, timeout=720)
        repeat = check_results(higher, ranking, sizes)
        compare(native, repeat, ["es"])
        metrics["java_10000"] = dict(passing=sum(r["pass"] == "true" for r in repeat),
                                     changed=sum(a["pass"] != b["pass"]
                                                 for a, b in zip(native, repeat, strict=True)),
                                     nominal_zeros=sum(float(r["p"]) == 0 for r in repeat))
    return metrics


def main():
    if not __debug__:
        raise ValueError("Run without -O to enable reference checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true",
                        help="Also check all P020 draws in R and repeat Java with 10,000 shuffles")
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    for flag in ("jar", "source", "out"):
        parser.add_argument("--" + flag, required=True, type=lambda p: Path(p).resolve())
    opt = parser.parse_args()
    opt.java = Path(shutil.which(opt.java) or opt.java).resolve()
    opt.rscript = Path(shutil.which(opt.rscript) or opt.rscript).resolve()
    for path in (opt.java, opt.rscript, opt.jar, HERE / "webgestalt_reference.R"):
        if not path.is_file():
            raise FileNotFoundError(path)
    opt.out.mkdir(parents=True, exist_ok=False)
    os.chdir(opt.out)
    ranking, sets, counts = study(opt)
    report = dict(inputs={k: HASHES[k] for k in ("p020.tsv", "key.gif")} | {"H.tsv": H_SHA},
                  java_seed=7, permutations=DRAWS, absolute_tolerance=TOL,
                  upstream="WebGestaltR 1.0.1 uses independent random permutations. ES is "
                           "checked numerically, peaks against R running sums. Java derives leading IDs.",
                  p020=counts | check(opt, ranking, sets), synthetic=check(opt, *control(), synthetic=True))
    with (opt.out / "summary.json").open("x", encoding="utf8", newline="\n") as dest:
        json.dump(report, dest, sort_keys=True, indent=2, allow_nan=False)
        dest.write("\n")
    print("PASS. Verified enrichment scores and the synthetic fixed-permutation control.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, subprocess.CalledProcessError) as error:
        if isinstance(error, FileNotFoundError) or error.returncode == 3:
            print("SKIP3. Restore pinned inputs and install Java, R and WebGestaltR 1.0.1.",
                  error, file=sys.stderr)
            sys.exit(3)
        print("FAIL2. Review engine diagnostics and retry in a new directory.", error, file=sys.stderr)
        sys.exit(2)
    except (AssertionError, ValueError, KeyError, OSError, subprocess.SubprocessError) as error:
        print("FAIL2. Check original files, versions and results. Use a new directory.",
              repr(error), file=sys.stderr)
        sys.exit(2)
