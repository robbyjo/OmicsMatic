#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare a packaged Java multi-panel stratified fit against the unmodified CBIIT LDSC 3.0.2 reader and estimator."""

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
TRAITS = {"height": "height.tsv", "waist": "waist.sumstats.gz"}
NAMES = ["baseL2_0", "gcL2_0", "tissueL2_1", "enhancerL2_1"]
MODELS = {
    "common": {},
    "split": {"split": True},
    "fixed": {"intercept": 1},
    "cutoff": {"maximum": 49},
    "all": {"all_m": True},
    "split_all": {"split": True, "all_m": True, "intercept": 1, "maximum": 49},
}
# For the all-SNP base, two SEs are analytically zero. The implementations
# evaluate a covariance quadratic form, then take a square root of roundoff.
BASE_SE_ABS = 1e-7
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
    """Make split and concatenated versions from the same ordered chromosome rows."""
    rng = random.Random(397303)
    annotations, frequencies, scores, weights = [], [], [], []
    traits = {t: [] for t in TRAITS}
    for i in range(2640):
        chrom, k = divmod(i, 120)
        snp = f"rs{i+1000}"
        key = [chrom + 1, snp, 1000 + 100*k]
        # Ties at both frequency boundaries. Continuous annotation is binary-exact.
        freq = (.05, .95, .02, .98, .06, .94, .25, .7, .8, .42, .2, .51)[k % 12]
        gc = rng.randrange(9) / 8
        tissue = int(rng.random() < .42)
        enhancer = int(rng.random() < (.74 if tissue else .25))
        annotations.append(key + [k / 1000, 1, gc, tissue, enhancer])
        frequencies.append([snp, freq])
        # The reference universe includes sites outside the regression SNPs.
        if k >= 104:
            continue
        ld = rng.randint(6, 36)
        values = [ld, ld * (.15 + .5 * gc) + rng.random(),
                  ld * (.1 + .34 * tissue) + 2*rng.random(),
                  ld * (.05 + .23 * enhancer) + rng.random()]
        if i % 61 != 60:
            scores.append(key + values)
        if i % 83 != 82:
            weights.append(key + [rng.randint(1, 96) / 4])
        for j, label in enumerate(TRAITS):
            if (i + j) % (31 + 6*j) == 24:
                continue
            n = rng.randint(40000, (70000, 100000)[j])
            # Different maxima induce the 80-floor and the max(N)*0.001 branch.
            if i == 0:
                n = (70000, 100000)[j]
            scale = (1 + .00000034 * n * (ld + values[1] + values[2] * (1+j) + values[3]))
            z = {0: 7, 1: -10, 2: 9, 3: 11}.get(i, round(rng.gauss(0, math.sqrt(scale)), 10))
            traits[label].append([snp, z, n])
    for chrom in [None, *range(1, 23)]:
        suffix = "" if chrom is None else f".{chrom}"
        def select(rows):
            return rows if chrom is None else [r for r in rows if r[0] == chrom]
        annot_rows = select(annotations)
        frq_rows = frequencies if chrom is None else frequencies[(chrom-1)*120:chrom*120]
        write(folder / f"freq{suffix}.frq", "SNP FRQ", frq_rows)
        write(folder / f"wt{suffix}.l2.ldscore.gz", "CHR SNP BP L2", select(weights))
        for panel, names, offset in (("base", ["base", "gc"], 0), ("target", ["tissue", "enhancer"], 2)):
            prefix = panel + suffix
            write(folder / f"{prefix}.l2.ldscore.gz", "CHR SNP BP " + " ".join(n+"L2" for n in names),
                  (r[:3] + r[3+offset:5+offset] for r in select(scores)))
            write(folder / f"{prefix}.annot.gz", "CHR SNP BP CM " + " ".join(names),
                  (r[:4] + r[4+offset:6+offset] for r in annot_rows))
            for ext in ("M", "M_5_50"):
                keep = [r for r, (_, freq) in zip(annot_rows, frq_rows, strict=True)
                        if ext == "M" or .05 < freq < .95]
                m = [sum(r[4 + offset + j] for r in keep) for j in range(2)]
                (folder / f"{prefix}.l2.{ext}").write_bytes(("%.17g\t%.17g\n" % tuple(m)).encode("ascii"))
    for label, rows in traits.items():
        rows.append(["off_panel", 100, 500000])  # must not enter the cutoff calculation
        rng.shuffle(rows)
        write(folder / TRAITS[label], "SNP Z N", rows)
    write(folder / "traits.tsv", "trait file", TRAITS.items())
    return dict(TRAITS)


class QuietLog:
    def log(self, *_args):
        pass


def original(ss, reg, folder, file, opts):
    """Parse LD and M in the requested layout, then fit the original Hsq model."""
    split, all_m = opts.get("split", False), opts.get("all_m", False)
    ref = ",".join(str(folder / n) for n in ("base", "target"))
    ref_chr = ",".join(str(folder / n) for n in ("base.@", "target.@"))
    args = SimpleNamespace(ref_ld=None if split else ref, ref_ld_chr=ref_chr if split else None,
                           w_ld=None if split else str(folder / "wt"),
                           w_ld_chr=str(folder / "wt.@") if split else None,
                           M=None, not_M_5_50=all_m)
    m, w, cols, rows, _ = ss._read_ld_sumstats(args, QuietLog(), str(folder / file))
    require(cols.tolist() == NAMES, "Unexpected LD score columns")
    # In this revision the split annot() references fh before assignment on
    # Python 3. Read the same annotation rows concatenated in chromosome order.
    ov, universe = ss.ps.annot(ref.split(","), frqfile=None if all_m else str(folder / "freq"))
    require(universe == (2640 if all_m else 1760), "Frequency mask or reference count differs")
    require([float(ov[0, i]) for i in range(len(cols))] == list(m[0]), "Inconsistent M and annotation sums")
    require(0 < ov[1, 1] < m[0, 1], "Expected a nonbinary annotation")
    joined = len(rows)
    maximum = opts.get("maximum", max(80.0, .001 * rows.N.max()))
    rows = rows.loc[rows.Z**2 < maximum]
    ids = rows.SNP.tolist()
    require(("rs1000" in ids) == (maximum > 49) and "rs1001" not in ids
            and ("rs1002" in ids) == (maximum > 81), "Unexpected cutoff behavior")
    fixed = opts.get("intercept")
    fit = reg.Hsq((rows.Z**2).to_numpy().reshape((-1, 1)), rows[cols].to_numpy(),
                  rows[[w]].to_numpy(), rows[["N"]].to_numpy(), m, n_blocks=min(joined, BLOCKS),
                  intercept=fixed, old_weights=True)
    overlap = fit._overlap_output(cols, ov, m, universe, True).to_dict(orient="records")
    totals = dict(h2=fit.tot, se=fit.tot_se, intercept=fit.intercept,
                  intercept_se=fit.intercept_se, mean_chisq=fit.mean_chisq, lambda_gc=fit.lambda_gc)
    bounds = reg.jk.Jackknife.get_separators(len(ids), BLOCKS)
    deletes = [(int(bounds[b]), int(bounds[b+1]), fit.part_delete_values[b],
                fixed if fixed is not None else fit.intercept_delete_values[b]) for b in range(BLOCKS)]
    meta = dict(reference_universe=universe, m=m[0].tolist(), joined=joined, retained=len(ids),
                chisq_max=float(maximum), chisq_filtered=joined-len(ids),
                order_sha256=hashlib.sha256("\n".join(ids).encode()).hexdigest())
    return ids, totals, overlap, deletes, meta


def invoke(args, folder, case, opts):
    cmd = [args.java, "-jar", args.jar, "ldsc-tools", "partitioned", "--traits", "traits.tsv",
           "--n-blocks", str(BLOCKS), "--out", case, "--audit-variants", "yes",
           "--overlap-annot", "true", "--no-config", "--no-log"]
    flag = "-chr" if opts.get("split") else ""
    suffix = ".@" if flag else ""
    cmd.extend(["--ref-ld" + flag, "base" + suffix + ",target" + suffix, "--w-ld" + flag, "wt" + suffix])
    if opts.get("all_m"):
        cmd.extend(["--not-m-5-50", "true"])
    else:
        cmd.extend(["--frqfile" + flag, "freq" + suffix])
    for name, option in [("intercept", "intercept-h2"), ("maximum", "chisq-max")]:
        if name in opts:
            cmd.extend(["--" + option, str(opts[name])])
    proc = subprocess.run(cmd, cwd=folder, capture_output=True, text=True, timeout=180)
    if proc.returncode:
        raise ValueError(f"{case} exited {proc.returncode}. {(proc.stdout + proc.stderr)[-1600:]}")
    return folder / case


FIELDS = {
    "proportion_snps": "Prop._SNPs",
    "proportion_h2": "Prop._h2",
    "proportion_h2_se": "Prop._h2_std_error",
    "enrichment": "Enrichment",
    "enrichment_se": "Enrichment_std_error",
    "enrichment_p": "Enrichment_p",
    "coefficient": "Coefficient",
    "coefficient_se": "Coefficient_std_error",
    "coefficient_z": "Coefficient_z-score",
}


def compare(args, ss, reg, folder, files, case, opts):
    result = invoke(args, folder, case, opts)
    estimates = read(result / "estimates.tsv")
    require([r["trait"] for r in estimates] == list(files), f"{case} trait roster mismatch")
    maxima, traits = {}, {}
    numbers = missing = 0

    def check(name, actual, expected, base=False):
        nonlocal numbers, missing
        if str(expected) == "NA":
            require(actual == "NA", f"{case} {label} {name} expected NA, received {actual}")
            missing += 1
            return
        a, e = float(actual), float(expected)
        if base and name in ("proportion_h2_se", "enrichment_se"):
            name = "base_" + name
            require(0 <= a <= BASE_SE_ABS and 0 <= e <= BASE_SE_ABS,
                    f"{case} {label} {name} expected analytical zero, received {a} vs {e}")
        else:
            require(math.isfinite(a) and math.isfinite(e) and math.isclose(a, e, abs_tol=ABS, rel_tol=REL),
                    f"{case} {label} {name} expected {e}, received {a}")
        maxima[name] = max(maxima.get(name, 0), abs(a-e))
        numbers += 1

    for sequence, row in enumerate(estimates, 1):
        label = row["trait"]
        output = result / f"trait-{sequence}"
        ids, expected, overlap, blocks, meta = original(ss, reg, folder, files[label], opts)
        require(int(row["retained"]) == len(ids), f"{case} {label} retention")
        require([r["SNP"] for r in read(output / "snps.tsv")] == ids, f"{case} {label} SNP identity or order")
        for field, value in expected.items():
            check(field, row[field], value)
        annotations = read(output / "overlap.tsv")
        require([r["annotation"] for r in annotations] == NAMES, f"{case} {label} LD columns")
        for a, o in zip(annotations, overlap, strict=True):
            require(a["annotation"] == o["Category"], "Annotation order differs from upstream")
            for field, key in FIELDS.items():
                check(field, a[field], o[key], a["annotation"] == "baseL2_0")
            check("enrichment_log_p", a["enrichment_log_p"],
                  "NA" if o["Enrichment_p"] == "NA" else math.log(float(o["Enrichment_p"])))
        deletes = read(output / "deletes.tsv")
        require(len(deletes) == BLOCKS, f"{case} {label} delete count")
        for i, (d, (start, end, coef, intercept)) in enumerate(zip(deletes, blocks, strict=True), 1):
            require((int(d["block"]), int(d["start"]), int(d["end"])) == (i, start, end),
                    f"{case} {label} block {i} boundaries")
            for name, value in zip(NAMES, coef, strict=True):
                check("delete_coefficient", d[name], value)
            check("delete_intercept", d["intercept"], intercept)
        traits[label] = dict(**meta, h2=float(row["h2"]), se=float(row["se"]))
    require(len({v["retained"] for v in traits.values()}) > 1, "Need distinct per-trait intersections")
    return dict(options=opts, traits=traits, checked_numbers=numbers, checked_na=missing,
                delete_blocks=BLOCKS * len(traits), maximum_absolute_errors=maxima)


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
    with tempfile.TemporaryDirectory(prefix="stratified-panels-") as td:
        folder = Path(td).resolve()
        files = generate(folder)
        fixtures = {p.name: digest(p) for p in folder.iterdir()}
        reports = {name: compare(args, sumstats, regressions, folder, files, name, opts)
                   for name, opts in MODELS.items()}
        require(all(digest(folder / f) == h for f, h in fixtures.items()), "Generated inputs changed")
    check_source(args.ldsc)
    require((jar, script) == (digest(args.jar), digest(Path(__file__))), "JAR or verifier changed")
    totals = {k: sum(v[k] for v in reports.values()) for k in ("checked_numbers", "checked_na", "delete_blocks")}
    require(reports["common"]["traits"] == reports["split"]["traits"], "Split and whole results differ")
    report = dict(jar_sha256=jar, verifier_sha256=script, source_revision=COMMIT, sources=SOURCES,
                  synthetic=True, versions=versions, relative_tolerance=REL, absolute_tolerance=ABS,
                  fits=len(MODELS) * len(TRAITS), cases=reports, **totals,
                  base_se_absolute_tolerance=BASE_SE_ABS, annotations=NAMES,
                  overlap_reference="Full .annot and .frq files concatenated in chromosome order; "
                                    "split LD, weight and M readers used for the split cases.",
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
