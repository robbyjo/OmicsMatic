#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare a packaged Java h2-batch against the unmodified CBIIT LDSC 3.0.2 reader and estimator."""

import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

sys.dont_write_bytecode = True
COMMIT = "6c673952cee74bd5c57aef1555a03b1c015399a0"
SOURCES = {
    "__init__.py": "2e94cea154085cf70658e7fbe7257687bcf27da783a57dfd886f532eb23c21b6",
    "sumstats.py": "56d1fc8b76b26ff0f93257610c5c2f20298f261747ae6d1ca07e139b0fd4936e",
    "regressions.py": "676625e556d94dae08c8b31c9426e84ee74acd6d8689f87f76d898a551ed010e",
    "irwls.py": "e0a8e7712b4cd3958c96cb37b464675dc591926aeadbc8ac1c62dd6aef153867",
    "jackknife.py": "e41eaa7126f422ab7dccb6669efa112e658a1ea6f9d5b4522bf9daafe990bc0c",
    "parse.py": "6135c9a287994669e472c49d109a2f8b302eab918f49c957ace2e9b53ca5f3bc",
    "ldscore.py": "df98f324ca775ece05a6e8f93e0584c88bde9535c360fda6ff96bb7f475e726b",
    "ldsc_utils.py": "c45145b031478e5cd374cde281803117f72044a74d61a0a75d01b37da9f27e59",
}
BLOCKS = 10
M = 220000
TRAITS = {"quant": (None, None), "binary": (.23, .047), "balanced": (.5, .005)}
# Requested options. A free intercept defaults to 30 in estimate_h2, while
# the one-step extension uses the original Hsq constructor directly.
MODELS = {
    "default": {},
    "fixed": {"intercept": 1},
    "other_fixed": {"intercept": 1.08, "maximum": 49},
    "custom": {"step": 16, "maximum": 49},
    "one_step": {"step": "off"},
    "chromosomes": {"split": True},
    "all_frequency": {"all_m": True},
    "combined": {"combined": True},
}
ABS, REL = 1e-9, 1e-8


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_source(root):
    for file, expected in SOURCES.items():
        require(digest(root / "ldscore" / file) == expected, f"Restore {COMMIT} ldscore/{file} with LF bytes")


def write(path, columns, rows):
    text = ["\t".join(columns.split())]
    text.extend("\t".join(map(str, row)) for row in rows)
    payload = ("\n".join(text) + "\n").encode("ascii")
    path.write_bytes(gzip.compress(payload, mtime=0) if path.suffix == ".gz" else payload)


def read(path):
    with path.open("r", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def generate(folder):
    rng = random.Random(390723)
    refs, weights, common = [], [], []
    traits = {key: [] for key in TRAITS}
    for i in range(2200):
        chrom = 1 + i // 100
        snp = f"rs{i+1000}"
        key = [chrom, snp, 1000 + (i % 100) * 10]
        ld = rng.randint(2, 155) / 4
        weight = rng.randint(1, 90) / 4
        # Different row populations force both reference and weight intersections.
        if i % 67 != 66:
            refs.append(key + [ld])
        if i % 71 != 70:
            weights.append(key + [weight])
        if i % 67 != 66 and i % 71 != 70:
            common.append(key + [ld, weight])
        for j, label in enumerate(TRAITS):
            if (i + 2*j) % (29 + 5*j) == 10:
                continue
            n = rng.randint(48000, 106000)
            z = rng.gauss(0, 1) * math.sqrt(1 + (.15 + .02*j) * ld * n / M)
            # Exact equality at both user cutoffs, plus a score above 30.
            z = {0: 4, 1: -7, 2: 6}.get(i, round(z, 10))
            traits[label].append([snp, z, n])
    for base, rows in (("ref", refs), ("wt", weights)):
        write(folder / f"{base}.l2.ldscore.gz", "CHR SNP BP L2", rows)
        for c in range(1, 23):
            write(folder / f"{base}.{c}.l2.ldscore.gz", "CHR SNP BP L2", (r for r in rows if r[0] == c))
    for c in range(1, 23):
        (folder / f"ref.{c}.l2.M_5_50").write_bytes(f"{M // 22}\n".encode())
    (folder / "ref.l2.M_5_50").write_bytes(f"{M}\n".encode())
    (folder / "ref.l2.M").write_bytes(f"{M * 2}\n".encode())
    write(folder / "combined.tsv.gz", "CHR SNP BP L2 W_L2", common)
    files = {}
    for label, rows in traits.items():
        rows.append(["off_panel", 8, 52000])
        rng.shuffle(rows)
        files[label] = label + (".tsv" if label == "quant" else ".sumstats.gz")
        write(folder / files[label], "SNP Z N", rows)
    write(folder / "traits.tsv", "trait file sample_prevalence population_prevalence",
          [[label, files[label], p or "NA", k or "NA"] for label, (p, k) in TRAITS.items()])
    return files


class QuietLog:
    def log(self, *_args):
        pass


def original(ss, reg, folder, file, label, opts):
    """Use the pinned source reader for the roster, including its merge order."""
    p, k = TRAITS[label]
    split = opts.get("split", False)
    fixed, step, maximum = (opts.get(a) for a in ("intercept", "step", "maximum"))
    args = SimpleNamespace(h2=str(folder / file), ref_ld=None if split else str(folder / "ref"),
                           w_ld=None if split else str(folder / "wt"),
                           ref_ld_chr=str(folder / "ref.@") if split else None,
                           w_ld_chr=str(folder / "wt.") if split else None,
                           M=None, not_M_5_50=opts.get("all_m", False),
                           samp_prev=p, pop_prev=k, no_intercept=False, intercept_h2=fixed,
                           two_step=step, chisq_max=maximum, n_blocks=BLOCKS, invert_anyway=False,
                           print_cov=False, print_delete_vals=False, overlap_annot=False)
    m, w, cols, rows, _ = ss._read_ld_sumstats(args, QuietLog(), args.h2)
    require(m.shape == (1, 1) and m[0, 0] == M * (2 if args.not_M_5_50 else 1), "Incorrect reference M")
    merged = len(rows)
    if maximum is not None:
        rows = rows.loc[rows.Z**2 < maximum]
        require("rs1001" not in set(rows.SNP), "Equality must be excluded at the global cutoff")
    z2 = (rows.Z**2).to_numpy().reshape((-1, 1))
    if step == "off":
        # A freely estimated one-step intercept is available through the API only.
        fit = reg.Hsq(z2, rows[cols].to_numpy(), rows[[w]].to_numpy(), rows[["N"]].to_numpy(),
                      m, n_blocks=BLOCKS)
    else:
        fit = ss.estimate_h2(args, QuietLog())
    if fixed is None and step != "off":
        mask = z2 < (30 if step is None else step)
        excluded = len(rows) - int(mask.sum())
        require(excluded == fit.twostep_filtered and excluded > 0, "Unexpected step-one population")
        bounds = reg.update_separators(reg.jk.Jackknife.get_separators(len(rows) - excluded, BLOCKS), mask)
    else:
        excluded = 0
        bounds = reg.jk.Jackknife.get_separators(len(rows), BLOCKS)
    factor = 1 if p is None else reg.h2_obs_to_liab(1, p, k)
    expected = dict(observed_h2=fit.tot, observed_se=fit.tot_se, intercept=fit.intercept,
                    intercept_se=fit.intercept_se, mean_chisq=fit.mean_chisq, lambda_gc=fit.lambda_gc,
                    ratio=getattr(fit, "ratio", "NA"), ratio_se=getattr(fit, "ratio_se", "NA"),
                    h2=fit.tot * factor, se=fit.tot_se * factor)
    deletes = [(int(bounds[b]), int(bounds[b+1]), fit.tot_delete_values[b, 0],
                fixed if fixed is not None else fit.intercept_delete_values[b]) for b in range(BLOCKS)]
    return rows.SNP.tolist(), expected, deletes, merged - len(rows), excluded


def invoke(args, folder, case, opts):
    command = [args.java, "-jar", args.jar, "ldsc-tools", "h2-batch", "--traits", "traits.tsv",
               "--n-blocks", str(BLOCKS), "--out", case, "--audit-variants", "yes", "--no-config", "--no-log"]
    if opts.get("combined"):
        command.extend(["--reference", "combined.tsv.gz", "--m", str(M)])
    elif opts.get("split"):
        command.extend(["--ref-ld-chr", "ref.@", "--w-ld-chr", "wt."])
    else:
        command.extend(["--ref-ld", "ref", "--w-ld", "wt"])
    if opts.get("all_m"):
        command.extend(["--not-m-5-50", "true"])
    for opt, flag in [("intercept", "intercept-h2"), ("step", "two-step"), ("maximum", "chisq-max")]:
        if opt in opts:
            command.extend(["--" + flag, str(opts[opt])])
    proc = subprocess.run(command, cwd=folder, capture_output=True, text=True, timeout=180)
    if proc.returncode:
        raise ValueError(f"{case} exited {proc.returncode}. {(proc.stdout + proc.stderr)[-1600:]}")
    return folder / case


def compare(args, ss, reg, folder, files, case, opts):
    result = invoke(args, folder, case, opts)
    summary, estimates, deletes, variants = (read(result / f"{table}.tsv")
                                             for table in ("traits", "estimates", "deletes", "variants"))
    for table in (summary, estimates):
        require([r["trait"] for r in table] == list(TRAITS), f"{case} trait roster mismatch")
    require(len(deletes) == len(TRAITS) * BLOCKS, f"{case} wrong delete count")
    require(all(r["trait"] in TRAITS for r in variants), f"{case} unknown variant trait")
    maxima, traits = {}, {}
    numbers = missing = 0

    def check(name, actual, expected):
        nonlocal numbers, missing
        if str(expected) == "NA":
            require(actual == "NA", f"{case} {label} {name} expected NA, received {actual}")
            missing += 1
            return
        a, e = float(actual), float(expected)
        require(math.isfinite(a) and math.isfinite(e) and math.isclose(a, e, abs_tol=ABS, rel_tol=REL),
                f"{case} {label} {name} expected {e}, received {a}")
        maxima[name] = max(maxima.get(name, 0), abs(a - e))
        numbers += 1

    for status, row in zip(summary, estimates, strict=True):
        label = row["trait"]
        ids, expected, blocks, removed, withheld = original(ss, reg, folder, files[label], label, opts)
        require(status["status"] == "OK" and int(status["retained"]) == len(ids), f"{case} {label} status")
        kept = [v["snp"] for v in variants if v["trait"] == label and v["status"] == "RETAINED"]
        require(kept == ids, f"{case} {label} retained SNP identity or order differs from LDSC")
        scale = "observed" if TRAITS[label][0] is None else "liability"
        require(row["scale"] == scale, f"{case} {label} scale")
        for field, value in expected.items():
            check(field, row[field], value)
        actual = [d for d in deletes if d["trait"] == label]
        for i, (d, (start, end, h2, intercept)) in enumerate(zip(actual, blocks, strict=True), 1):
            require((int(d["block"]), int(d["start"]), int(d["end"])) == (i, start, end),
                    f"{case} {label} block {i} boundaries")
            check("delete_h2", d["h2"], h2)
            check("delete_intercept", d["intercept"], intercept)
        traits[label] = dict(retained=len(ids), chisq_filtered=removed, intercept_stage_filtered=withheld,
                             order_sha256=hashlib.sha256("\n".join(ids).encode()).hexdigest(),
                             scale=scale, h2=float(row["h2"]), se=float(row["se"]))
    require(len({v["retained"] for v in traits.values()}) > 1, "Need distinct per-trait intersections")
    return dict(options=opts, traits=traits, checked_numbers=numbers, checked_na=missing,
                delete_blocks=len(deletes), maximum_absolute_errors=maxima)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("ldsc", "jar", "report"):
        parser.add_argument("--" + key, required=True, type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    require(not args.report.exists(), "Choose a new --report path")
    if not args.report.parent.is_dir():
        raise FileNotFoundError(f"Missing output directory {args.report.parent}")
    args.jar = args.jar.resolve(strict=True)
    args.ldsc = args.ldsc.resolve(strict=True)
    java = shutil.which(args.java)
    if not java:
        raise FileNotFoundError(f"Java not found: {args.java}")
    args.java = Path(java).resolve(strict=True)
    jar, script = digest(args.jar), digest(Path(__file__))
    check_source(args.ldsc)
    sys.path.insert(0, str(args.ldsc))
    from ldscore import sumstats, regressions
    import numpy, scipy, pandas, bitarray
    for name, module in sys.modules.copy().items():
        if name == "ldscore" or name.startswith("ldscore."):
            path = Path(module.__file__).resolve()
            require(path.parent == args.ldsc / "ldscore" and path.name in SOURCES,
                    f"Unexpected imported LDSC module {name} from {path}")
    versions = dict(python=sys.version.split()[0], numpy=numpy.__version__, scipy=scipy.__version__,
                    pandas=pandas.__version__, bitarray=bitarray.__version__)
    with tempfile.TemporaryDirectory(prefix="h2-batch-") as td:
        folder = Path(td).resolve()
        files = generate(folder)
        fixtures = {p.name: digest(p) for p in folder.iterdir()}
        reports = {name: compare(args, sumstats, regressions, folder, files, name, opts)
                   for name, opts in MODELS.items()}
        require(all(digest(folder / f) == h for f, h in fixtures.items()), "Generated inputs changed")
    check_source(args.ldsc)
    require((jar, script) == (digest(args.jar), digest(Path(__file__))), "JAR or verifier changed")
    totals = {k: sum(v[k] for v in reports.values()) for k in ("checked_numbers", "checked_na", "delete_blocks")}
    report = dict(jar_sha256=jar, verifier_sha256=script, source_revision=COMMIT, sources=SOURCES,
                  synthetic=True, versions=versions, relative_tolerance=REL, absolute_tolerance=ABS,
                  fits=len(MODELS)*len(TRAITS), reports=reports, **totals,
                  retained_rows=sum(t["retained"] for r in reports.values() for t in r["traits"].values()),
                  maximum_absolute_error=max(max(r["maximum_absolute_errors"].values()) for r in reports.values()))
    with args.report.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print(f"Verified {report['fits']} fits, {report['delete_blocks']} deletes and "
          f"{report['retained_rows']} ordered SNPs. Maximum absolute difference {report['maximum_absolute_error']:.6g}.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError, ImportError) as exc:
        print(f"SKIP3. {exc}. Restore the pinned sources, Python dependencies, Java and JAR "
              "and check file access.", file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, TypeError, IndexError, ArithmeticError, subprocess.TimeoutExpired) as exc:
        print(f"FAIL2. {exc}. Check the source release, Java build and inputs. Retry with a new report.", file=sys.stderr)
        sys.exit(2)
