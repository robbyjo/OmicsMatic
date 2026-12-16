"""Check LDlink and LDlinkR with selected public Phase 3 GRCh37 records. Python 3.10+."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def text_rows(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def markers(path, names):
    path.write_text("".join(name + "\n" for name in names), encoding="utf-8")
    return path


def read_genotypes(path, roster, positions):
    """Read phased, biallelic SNVs in roster order; reject missing genotypes and duplicates."""
    result = {}
    with gzip.open(path, "rt") as src:
        for line in src:
            if line.startswith("#CHROM"):
                ids = line.rstrip("\n").split("\t")[9:]
                require(len(ids) == len(set(ids)), "Duplicate VCF sample ID")
                columns = {s: i + 9 for i, s in enumerate(ids)}
                require(roster <= columns.keys(), "Population panel and VCF sample IDs differ")
                keep = [columns[name] for name in sorted(roster)]
            elif not line.startswith("#"):
                name = line.split("\t", 3)[2]
                if name not in positions:
                    continue
                fields = line.rstrip("\n").split("\t")
                require([int(fields[0]), int(fields[1])] == positions[name], "Check position for " + name)
                require(name not in result and all(len(x) == 1 for x in fields[3:5]),
                        "Duplicate or non-SNV at " + name)
                gt = fields[8].split(":").index("GT")
                calls = [fields[i].split(":")[gt] for i in keep]
                require(all(g in {"0|0", "0|1", "1|0", "1|1"} for g in calls),
                        "Missing or unphased genotype at " + name)
                result[name] = [int(a) for g in calls for a in g[::2]]
    require(set(result) == set(positions), "Missing marker in " + str(path))
    return result


def estimate(x, y):
    """Exact phased two-by-two calculation with integer marginals."""
    hap = Counter(zip(x, y))
    a, b, c, d = cells = [hap[divmod(i, 2)] for i in range(4)]
    delta = a*d - b*c
    r, s, t, u = a+b, c+d, a+c, b+d
    require(min(r, s, t, u) > 0, "Monomorphic marker")
    denom = min(r*u, s*t) if delta >= 0 else min(r*t, s*u)
    return cells, Fraction(abs(delta), denom), Fraction(delta**2, r*s*t*u)


def precision(value, reported):
    target = Fraction(reported)
    if target in (0, 1):
        return target == value
    return abs(value - target) < Fraction(1, 2 * 10**len(reported.split(".")[1]))


def compare(args, spec):
    out = args.out.resolve()
    panel = args.reference / "phase3.panel"
    populations = text_rows(panel)
    require(len(populations) == 2504, "Supply the complete Phase 3 sample panel")
    files = {int(chrom): args.reference / f"chr{chrom}.vcf.gz" for chrom in spec["regions"]}
    for path in [args.jar, *files.values()]:
        if not path.is_file():
            raise FileNotFoundError(f"Supply {path} before rerunning")
    out.mkdir(parents=True)
    summary = {}

    def call(name, *cmd):
        folder = out / name
        proc = subprocess.run(["java", "-Xmx768m", "-jar", args.jar, *cmd, "--out", folder,
                               "--no-config", "--no-log"], timeout=180)
        if proc.returncode == 3:
            raise FileNotFoundError("Review absent inputs for " + name)
        proc.check_returncode()
        return folder

    def matrix(name, chrom, population, genotypes):
        ids = list(genotypes)
        dest = call(name, "ldlink", "matrix", "--vcf", files[chrom], "--panel", panel, "--pop", population,
                    "--genome-build", "grch37", "--variants", markers(out / (name + ".txt"), ids))
        for index, file in enumerate(("dprime.tsv", "r2.tsv"), 1):
            rows = text_rows(dest / file)
            require([row["RS_number"] for row in rows] == ids, "Matrix order changed in " + name)
            for i, row in enumerate(rows):
                for other in ids:
                    exact = estimate(genotypes[ids[i]], genotypes[other])[index]
                    require(float(row[other]) == round(float(exact), 3), "Matrix mismatch in " + name)
        return dest

    def subset(chrom, pop, sites):
        roster = {row["sample"] for row in populations if pop in (row["pop"], row["super_pop"])}
        require(len(roster) == {"EUR": 503, "CEU": 99}[pop], "Population count changed")
        return read_genotypes(files[chrom], roster, sites)

    brain = spec["P019"]
    calls = subset(2, "EUR", brain["positions"])
    dest = matrix("P019-matrix", 2, "EUR", calls)
    plot = call("P019-plot", "ldlink", "plot", "--style", "r2", "--r2", dest / "r2.tsv")
    svg = ElementTree.parse(plot / "heatmap.svg")
    cells = {(e.attrib["data-x"], e.attrib["data-y"]) for e in svg.iter() if "data-x" in e.attrib}
    require(cells == {(x, y) for x in calls for y in calls}, "Mislabeled heatmap")
    within, errors = 0, []
    for first, second, reported, low, high in brain["pairs"]:
        value = float(estimate(calls[first], calls[second])[2])
        within += low <= value <= high
        errors.append(abs(value - reported))
    require(within == 11 and len(errors) == 15, "Unexpected P019 legend comparison")
    summary["P019"] = dict(inside_legend_interval=within, total_pairs=len(errors), svg_cells=len(cells),
                           mean_abs_difference=sum(errors)/len(errors), max_abs_difference=max(errors))

    dementia = spec["P243"]
    positions = dementia["positions"]
    calls, matrix_cells, exact_claims = {}, 0, 0
    for chrom in sorted({p[0] for p in positions.values()}):
        selected = {name: pos for name, pos in sorted(positions.items(), key=lambda i: i[1]) if pos[0] == chrom}
        genos = subset(chrom, "CEU", selected)
        matrix(f"P243-chr{chrom}", chrom, "CEU", genos)
        matrix_cells += 2 * len(genos)**2
        calls.update(genos)
    for i, (first, second, values) in enumerate(dementia["pairs"]):
        chrom = positions[first][0]
        record = call(f"P243-pair-{i}", "ldlink", "pair", "--vcf", files[chrom], "--panel", panel,
                      "--pop", "CEU", "--genome-build", "grch37",
                      "--variants", markers(out / f"pair-{i}.txt", [first, second]))
        row, = text_rows(record / "pair.tsv")
        counts, dprime, r2 = estimate(calls[first], calls[second])
        require([int(row[k]) for k in ("n00", "n01", "n10", "n11")] == counts, "Haplotype count mismatch")
        for key, value in [("r2_full", r2), ("dprime_full", dprime)]:
            require(math.isclose(float(row[key]), float(value), abs_tol=2e-15, rel_tol=2e-15),
                    "LD estimate mismatch in " + key)
        for observed in values:
            for expected, stated in zip((dprime, r2), observed, strict=True):
                require(precision(expected, stated), f"Printed precision mismatch for {first}, {second}")
                exact_claims += 1
    require(exact_claims == 30 and matrix_cells == 194, "Incomplete P243 comparisons")
    summary["P243"] = dict(printed_coefficients=exact_claims, matrix_cells=matrix_cells,
                           unique_pairs=len(dementia["pairs"]))

    summary["P130"] = []
    for first, second, reported in spec["P130"]["pairs"]:
        sites = {name: spec["P130"]["positions"][name] for name in (first, second)}
        chrom = sites[first][0]
        genos = subset(chrom, "EUR", sites)
        counts, _, exact = estimate(genos[first], genos[second])
        dest = call("proxy-" + first, "ldlinkr", "proxy", "--input", files[chrom],
                    "--panel", panel, "--population", "EUR", "--build", "grch37",
                    "--query", first, "--window", "1000000")
        hit = [r for r in text_rows(dest / "proxy.tsv") if r["RS_Number"] == second]
        if exact > Fraction(1, 100):
            row, = hit
            require(abs(float(row["R2_FULL"]) - float(exact)) < 1e-12, "Proxy correlation mismatch")
            require([int(row[k]) for k in ("H00", "H01", "H10", "H11")] == counts, "Proxy count mismatch")
        else:
            require(not hit, "LDproxy worker floor changed")
            hap = call("hap-" + first, "ldlinkr", "hap", "--input", files[chrom],
                       "--panel", panel, "--population", "EUR", "--build", "grch37",
                       "--snps", markers(out / (first + ".txt"), [first, second]))
            rows = text_rows(hap / "haplotypes.tsv")
            require(sorted(int(x["Count"]) for x in rows) == sorted(c for c in counts if c),
                    "Low LD haplotypes differ")
        summary["P130"].append(dict(lead=first, marker=second, r2=float(exact), reported=reported,
                                     reached_proxy_floor=bool(hit)))

    summary["LDhap_controls"] = {}
    for case in spec["LDhap_controls"]:
        population, names = case["population"], case["variants"]
        dest = call("hap-" + population, "ldlinkr", "hap", "--input", files[13], "--panel", panel,
                    "--population", population, "--build", "grch37",
                    "--snps", markers(out / (population + ".txt"), names))
        rows = text_rows(dest / "haplotypes.tsv")
        observed = {"".join(row[n] for n in names): int(row["Count"]) for row in rows}
        require(len(rows) == len(observed) and observed == case["counts"], "Vignette haplotypes differ")
        summary["LDhap_controls"][population] = sum(observed.values())

    summary["jar_sha256"] = hashlib.sha256(args.jar.read_bytes()).hexdigest()
    (out / "comparison.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--jar", required=True, type=Path)
    cli.add_argument("--reference", required=True, type=Path, help="Phase 3 panel and chrN.vcf.gz files")
    cli.add_argument("--out", required=True, type=Path)
    args = cli.parse_args()
    spec = Path(__file__).with_name("ldlinkr_targets.json")
    compare(args, json.loads(spec.read_text(encoding="utf-8")))


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError) as exc:
        print("SKIP3 Supply the input files and check permissions and Java on PATH.", exc, file=sys.stderr)
        sys.exit(3)
    except (KeyError, OSError, ValueError, subprocess.SubprocessError, ElementTree.ParseError) as exc:
        print("FAIL2 Verify the reference build, panel, marker identities and output path. "
              "Discard incomplete results and rerun in a fresh directory.", exc, file=sys.stderr)
        sys.exit(2)
