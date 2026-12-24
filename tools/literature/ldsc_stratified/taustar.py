#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java standardized S-LDSC effects to pinned CBIIT/ldsc regressions and a base R calculation."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

sys.dont_write_bytecode = True
import panels
from panels import check_source, digest, generate, read, require, write

TARGETS = ("tissue", "enhancer", "gc")
TRAITS = panels.TRAITS
HEADER = "family family_size trait annotation format path column annot_chr m_chr"
STUDY = "ec3570ab3f112b29905a7f744d640f1f3434c173"


def compressed(file):
    with gzip.open(file, "rt", encoding="ascii") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def inputs(folder):
    """Separate target-first fits conditioned on a union and an all-variant baseline."""
    generate(folder)
    a = compressed(folder / "target.annot.gz")
    b = compressed(folder / "base.annot.gz")
    x = compressed(folder / "target.l2.ldscore.gz")
    y = compressed(folder / "base.l2.ldscore.gz")
    f = read(folder / "freq.frq")
    eligible = {r["SNP"] for r in f if .05 < float(r["FRQ"]) < .95}
    require(len(eligible) == 1760 and len(a) == len(b) == 2640, "reference counts")
    for row, base in zip(a, b, strict=True):
        require(row["SNP"] == base["SNP"], "annotation order")
        row["gc"] = base["gc"]
        row["union"] = max(int(row["tissue"]), int(row["enhancer"]))
        row["all"] = 1
    for row, base in zip(x, y, strict=True):
        require(row["SNP"] == base["SNP"], "LD order")
        row["gcL2"] = base["gcL2"]
        row["unionL2"] = max(float(row["tissueL2"]), float(row["enhancerL2"]))
        row["allL2"] = base["baseL2"]
    xyz = ("CHR", "SNP", "BP")
    order = (*TARGETS, "union", "all")
    for chrom in ["", *map(str, range(1, 23))]:
        suffix = "" if not chrom else "." + chrom
        ann = [r for r in a if not chrom or r["CHR"] == chrom]
        ld = [r for r in x if not chrom or r["CHR"] == chrom]
        for name in order:
            prefix = folder / (name + suffix)
            fields = (*xyz, "CM", name)
            write(Path(str(prefix)+".annot.gz"), " ".join(fields), ([r[k] for k in fields] for r in ann))
            fields = (*xyz, name+"L2")
            write(Path(str(prefix)+".l2.ldscore.gz"), " ".join(fields), ([r[k] for k in fields] for r in ld))
            m = sum(float(r[name]) for r in ann if r["SNP"] in eligible)
            Path(str(prefix)+".l2.M_5_50").write_bytes(f"{m:.17g}\n".encode("ascii"))
    return {n: [float(r[n]) for r in a if r["SNP"] in eligible] for n in order}


def upstream(ss, reg, folder, trait, target, prefix):
    names = [target, "union", "all"]
    full = [str(folder / n) for n in names]
    args = SimpleNamespace(ref_ld=None, ref_ld_chr=",".join(n+".@" for n in full),
                           w_ld=None, w_ld_chr=str(folder / "wt.@"), M=None, not_M_5_50=False)
    log = panels.QuietLog()
    m, weight, cols, df, _ = ss._read_ld_sumstats(args, log, str(folder / TRAITS[trait]))
    require(cols.tolist() == [n+"L2_"+str(i) for i, n in enumerate(names)], "LD labels")
    # Same ordered rows, concatenated for the pinned Python reader's overlap calculation.
    ov, universe = ss.ps.annot(full, frqfile=str(folder / "freq"))
    require(universe == 1760 and list(m[0]) == [float(ov[-1, j]) for j in range(len(cols))], ("inconsistent panel counts", universe, m, ov))
    df = df.loc[df.Z**2 < max(80, .001 * df.N.max())]
    fit = reg.Hsq((df.Z**2).to_numpy().reshape((-1, 1)), df[cols].to_numpy(),
                  df[[weight]].to_numpy(), df[["N"]].to_numpy(), m, n_blocks=200, old_weights=True)
    require(fit.tot > 0, "synthetic observed h2 must be positive")
    summary = fit.summary(cols, overlap=True)
    Path(str(prefix)+".log").write_bytes((summary+"\n").encode("utf8"))
    ss._print_part_delete_values(fit, str(prefix)+".part_delete", log)
    fit._overlap_output(cols, ov, m, universe, True).to_csv(str(prefix)+".results", sep="\t", index=False)
    return fit, cols, m[0], names


def command(cmd, folder, expected=0):
    r = subprocess.run(cmd, cwd=folder, capture_output=True, text=True, errors="replace", timeout=240)
    require(r.returncode == expected, (r.returncode, (r.stdout+r.stderr)[-1500:]))


def boundary(args, folder, raw, cmd, no, near):
    """A separate sensitivity test with explicit delete means near the two different BH cutoffs."""
    records = []
    for row, z in zip(raw, (1.95, .1, -3, -.2, -.4, -.3), strict=True):
        prefix = folder / ("boundary-" + row[2] + "-" + row[3])
        target = row[:]
        target[5] = prefix
        records.append(target)
        for suffix in (".log", ".results"):
            Path(str(prefix)+suffix).write_bytes(Path(str(row[5])+suffix).read_bytes())
        data = Path(str(row[5])+".part_delete").read_text().splitlines()
        lines = []
        for j, line in enumerate(data):
            # Replace only the first delete series in a disposable sensitivity case.
            val = (z + (-1 if j % 2 else 1)/math.sqrt(199))*1e-6
            lines.append(str(val)+" "+line.split(maxsplit=1)[1])
        Path(str(prefix)+".part_delete").write_text("\n".join(lines)+"\n", encoding="ascii")
    write(folder/"boundary.tsv", HEADER, records)
    command([args.rscript, "--vanilla", Path(__file__).with_suffix(".R").resolve(),
             folder/"boundary.tsv", folder/"sensitivity.tsv"], folder)
    command([*cmd, "tau-star", "--models", "boundary.tsv", "--out", "sensitivity", *no], folder)
    observed = read(folder/"sensitivity"/"tests.tsv")
    oracle = read(folder/"sensitivity.tsv")
    differences = []
    for r, exp in zip(observed, oracle, strict=True):
        for key in ("trait", "annotation", "hit_script", "hit_figure"):
            require(r[key].lower() == exp[key].lower(), "sensitivity decision "+key)
        for key in ("mean", "se", "z", "p_two", "p_positive", "q_script", "q_figure"):
            if exp[key] == "NA":
                require(r[key] == "NA", key)
            else:
                near("sensitivity_"+key, r[key], exp[key])
        if r["hit_figure"] != r["hit_script"]:
            differences.append({k: r[k] for k in ("trait", "annotation", "z", "q_script", "q_figure",
                                                  "hit_figure", "hit_script")})
    require(len(differences) == 1, "expected exactly one changed decision in sensitivity case")
    return differences


def verify(args):
    import numpy as np
    from ldscore import sumstats as ss, regressions as reg
    for name, module in list(sys.modules.items()):
        if name == "ldscore" or name.startswith("ldscore."):
            path = Path(module.__file__).resolve()
            require(path.parent == args.ldsc / "ldscore" and path.name in panels.SOURCES,
                    f"Unexpected loaded module {path}")
    folder = args.out
    folder.mkdir(parents=True)
    ref = inputs(folder)
    cmd = [args.java, "-jar", args.jar, "ldsc-tools"]
    no = ["--no-config", "--no-log"]
    counts, maxima = {}, {}

    def near(kind, value, expected):
        x, y = float(value), float(expected)
        require(math.isfinite(x) and math.isfinite(y) and math.isclose(x, y, abs_tol=1e-9, rel_tol=1e-8),
                (kind, x, y))
        maxima[kind] = max(maxima.get(kind, 0.), abs(x-y))
        counts[kind] = counts.get(kind, 0)+1

    raw, native, full, precision = [], [], {}, []
    for target in TARGETS:
        path = folder / ("fit-" + target)
        command([*cmd, "partitioned", "--ref-ld-chr", target+".@,union.@,all.@", "--w-ld-chr", "wt.@",
                 "--traits", "traits.tsv", "--overlap-annot", "true", "--frqfile-chr", "freq.@",
                 "--n-blocks", "200", "--out", path, *no], folder)
        for i, trait in enumerate(TRAITS, 1):
            prefix = folder / ("up-" + target + "-" + trait)
            fit, cols, m, names = upstream(ss, reg, folder, trait, target, prefix)
            d = path / f"trait-{i}"
            key = ["planned", len(TARGETS)*len(TRAITS), trait, target]
            raw.append(key + ["ldsc", prefix, cols[0], folder/(target+".@"), folder/"all.@"])
            native.append(key + ["native", d, cols[0], "NA", "NA"])
            full[trait, target] = float(fit.tot)
            standardized = read(d / "tau-star.tsv")
            require([r["annotation"] for r in standardized] == list(cols), "effect order")
            deletes = read(d / "deletes.tsv")
            denominator = fit.part_delete_values @ m
            for j, (col, name) in enumerate(zip(cols, names, strict=True)):
                row = standardized[j]
                values = np.asarray(ref[name])
                scale = len(values) * values.std(ddof=0)
                near("population_sd", row["sd"], values.std(ddof=0))
                near("observed_h2", row["observed_h2"], fit.tot)
                near("coefficient", row["coefficient"], fit.coef[j])
                near("coefficient_se", row["coefficient_se"], fit.coef_se[j])
                for pair, u in zip(deletes, fit.part_delete_values[:, j], strict=True):
                    near("delete", pair[col], u)
                if name == "all":
                    require(row["status"] == "CONSTANT" and row["tau_star"] == "NA", "constant baseline")
                    continue
                near("tau_star", row["tau_star"], fit.coef[j]*scale/fit.tot)
                near("se_fixed", row["se_fixed"], fit.coef_se[j]*scale/fit.tot)
                if np.min(denominator) > 0:
                    scaled = fit.part_delete_values[:, j] * scale / denominator
                    near("se_ratio", row["se_ratio"], np.std(scaled, ddof=0)*math.sqrt(199))
                else:
                    require(row["se_ratio"] == "NA", "unstable denominator")
    write(folder/"ldsc.tsv", HEADER, raw)
    write(folder/"native.tsv", HEADER, native)
    command([args.rscript, "--vanilla", Path(__file__).with_suffix(".R").resolve(),
             folder/"ldsc.tsv", folder/"r.tsv"], folder)
    ref_rows = read(folder/"r.tsv")
    require(len(ref_rows) == len(raw) == 6, "R comparison coverage")
    for source in ("ldsc", "native"):
        out = folder / ("compare-"+source)
        command([*cmd, "tau-star", "--models", source+".tsv", "--out", out, *no], folder)
        for observed, oracle in zip(read(out/"tests.tsv"), ref_rows, strict=True):
            for label in ["family", "annotation", "trait", "hit_script", "hit_figure"]:
                require(observed[label].lower() == oracle[label].lower(), (source, label, observed, oracle))
            h2 = full[oracle["trait"], oracle["annotation"]]
            if source == "ldsc":
                precision.append(abs(h2-float(oracle["h2"])))
            for name in ("sd", "reference", "rows", "h2", "mean", "se", "z", "p_two", "p_positive",
                         "q_figure", "q_script", "enrichment", "enrichment_se", "enrichment_p"):
                expected = oracle[name]
                if expected == "NA":
                    require(observed[name] == "NA", name)
                    continue
                # P092 uses the fixed, printed h2. Native fits retain its unrounded value.
                if source == "native":
                    if name == "h2":
                        expected = h2
                    if name in ("mean", "se"):
                        expected = float(expected) * float(oracle["h2"]) / h2
                near(source+"_"+name, observed[name], expected)

    changes = boundary(args, folder, raw, cmd, no, near)
    missing, invalid, incomplete = [r[:] for r in raw], [r[:] for r in raw], raw[:-1]
    missing[-1][5] = folder/"absent"
    invalid[0][6] = "wrongL2_0"
    for key, code, records in (("missing", 3, missing), ("wrong", 2, invalid), ("short", 2, incomplete)):
        write(folder/(key+".tsv"), HEADER, records)
        failure = folder/key
        command([*cmd, "tau-star", "--models", key+".tsv", "--out", failure, *no], folder, code)
        require(("SKIP3" if code == 3 else "FAIL2") in (failure/"WARNINGS.md").read_text(encoding="utf8")
                and not list(failure.glob("*.tsv")), "admitted failed family")
    check_source(args.ldsc)
    require(counts["delete"] == 3600 and counts["se_ratio"] > 0, "insufficient independent checks")
    summary = dict(source=panels.COMMIT, study_revision=STUDY, synthetic=True, fits=6, blocks=200,
                   retained_reference=1760, all_reference=2640, compared=sum(counts.values()),
                   numbers=counts, max_errors=maxima, logged_h2_max_roundoff=max(precision),
                   rejected_mismatch=2, skipped_missing=3, rejected_incomplete=2,
                   paired_tests_per_format=len(ref_rows), sensitivity_replaced_deletes=changes,
                   family=read(folder/"compare-ldsc"/"families.tsv")[0],
                   implementation_sha256=digest(Path(__file__)), r_sha256=digest(Path(__file__).with_suffix(".R")))
    with (folder/"comparison.json").open("x", encoding="utf8", newline="\n") as f:
        json.dump(summary, f, allow_nan=False, sort_keys=True, indent=2)
        f.write("\n")
    print("Checked", summary["compared"], "values, largest absolute error", max(maxima.values()), summary["family"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("ldsc", "java", "rscript", "jar", "out"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    args.out = args.out.resolve()
    for name in ("ldsc", "java", "rscript", "jar"):
        setattr(args, name, getattr(args, name).resolve(strict=True))
    check_source(args.ldsc)
    sys.path.insert(0, str(args.ldsc))
    verify(args)


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError, ImportError) as error:
        print("SKIP3. Restore the indicated executable, inputs or reference environment.", error, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, TypeError, KeyError, ArithmeticError, IndexError, subprocess.TimeoutExpired) as error:
        print("FAIL2. Check both runtimes, sources and inputs. Retry in a new directory.", error, file=sys.stderr)
        sys.exit(2)
