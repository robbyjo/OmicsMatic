# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native LDSC-SEG with the Python 3 CLI and the archived CBIIT Hsq core."""

import csv
import hashlib
import importlib
import math
import os
from pathlib import Path
import subprocess
import sys
import types
import zipfile

import numpy as np
from scipy.stats import norm


HEADER = ["Name", "Coefficient", "Coefficient_std_error", "Coefficient_P_value"]
ANNOTATIONS = ["family", "family_size", "trait", "annotation", "coefficient", "coefficient_se"]
TESTS = {
    "Solo": ("Target1",),
    "SharedA": ("Target2", "Common"),
    "SharedB": ("Target3", "Common"),
    "Distinct": ("Target4", "Other"),
    "Joint": ("Target5", "Common", "Other"),
}
BLOCKS = 20
ABS_TOL = (1e-15, 1e-15, 1e-10)
REL_TOL = 1e-8
CBIIT = {
    "regressions.py": "676625e556d94dae08c8b31c9426e84ee74acd6d8689f87f76d898a551ed010e",
    "irwls.py": "e0a8e7712b4cd3958c96cb37b464675dc591926aeadbc8ac1c62dd6aef153867",
    "jackknife.py": "e41eaa7126f422ab7dccb6669efa112e658a1ea6f9d5b4522bf9daafe990bc0c",
}


def _core(archive):
    # As in the stratified LDSC qualification, bypass the web package initializer.
    with zipfile.ZipFile(archive) as source:
        for name, digest in CBIIT.items():
            if hashlib.sha256(source.read("original-cbiit/ldscore/" + name)).hexdigest() != digest:
                raise ValueError(f"Unexpected archived CBIIT source for {name}")
    module = "_seg_cbiit_" + hashlib.sha256(os.fsencode(archive)).hexdigest()[:16]
    package = types.ModuleType(module)
    package.__path__ = [str(archive / "original-cbiit" / "ldscore")]
    sys.modules[module] = package
    return importlib.import_module(module + ".regressions")


def _write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def _read(path, header):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        if next(reader, []) != header:
            raise ValueError(f"Unexpected header in {path}")
        rows = list(reader)
    if len(rows) != len(TESTS) or any(len(row) != len(header) for row in rows):
        raise ValueError(f"Unexpected dimensions in {path}")
    return rows


def _fixture(work, width):
    """Both file layouts encode the same ordered panel and chromosome-summed M."""
    rng = np.random.default_rng(14539 + width)
    n = 503
    baseline = [f"Base{i}" for i in range(width)]
    targets = [model[0] for model in TESTS.values()]
    names = baseline + targets + ["Common", "Other"]
    scores = rng.integers(-50, 1050, (n, len(names))) / 100
    weight = rng.integers(75, 1400, n) / 100
    size = rng.integers(34000, 97000, n)
    size[0] = 100000
    z = rng.integers(-2100, 2101, n) / 1000
    # The default bound is 100. A Z of 9 distinguishes it from the floor of 80.
    z[:7] = [0.4, 10, -11, 9, -4, 4, 3.99]
    counts = rng.integers(500, 5000, (2, len(names)))
    m = counts.sum(axis=0)
    snps = [f"rs{i+1}" for i in range(n)]
    _write(work / "scores.tsv", [["SNP", "Z", "N", "weight_ld_score", *names],
                                 *zip(snps, z, size, weight, *scores.T)])
    roles = ["baseline"] * width + ["target"] * len(targets) + ["control"] * 2
    _write(work / "counts.tsv", [["annotation", "M", "role"], *zip(names, m, roles)])
    _write(work / "tests.tsv", [["name", "target", "controls"],
                                *[[k, v[0], ",".join(v[1:]) or "-"] for k, v in TESTS.items()]])
    _write(work / "trait.tsv", [["SNP", "Z", "N"], *zip(snps, z, size)])
    _write(work / "panel.ldcts", [[k, ",".join(f"{work.name}/{s}." for s in v)]
                                  for k, v in TESTS.items()])
    groups = {"base": baseline, **{s: [s] for s in names[width:]}}
    for chrom, idx in enumerate(np.array_split(np.arange(n), 2), 1):
        positions = [(chrom, snps[i], 1000 + 50 * int(i)) for i in idx]
        for key, group in groups.items():
            cols = [names.index(s) for s in group]
            prefix = f"{key}.{chrom}.l2."
            _write(work / (prefix + "ldscore"), [["CHR", "SNP", "BP", *group],
                                                *[(*pos, *scores[i, cols]) for pos, i in zip(positions, idx)]])
            _write(work / (prefix + "M_5_50"), [counts[chrom-1, cols]])
        _write(work / f"weights.{chrom}.l2.ldscore", [["CHR", "SNP", "BP", "L2"],
                                                      *[(*p, weight[i]) for p, i in zip(positions, idx)]])
    return names, scores, weight, size, z, m


def _run(command, output, log, env):
    with log.open("xb") as f:
        result = subprocess.run(command, cwd=output, env=env, stdout=f, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"Exit {result.returncode}, see {log}")


def _compare(work, core, width, fixed, java, jar, ldsc, env):
    work.mkdir()
    names, scores, weight, size, z, m = _fixture(work, width)
    case = work.name
    oracle = [sys.executable, "-B", str(ldsc), "--h2-cts", case + "/trait.tsv",
              "--ref-ld-chr", case + "/base.", "--w-ld-chr", case + "/weights.",
              "--ref-ld-chr-cts", case + "/panel.ldcts", "--n-blocks", str(BLOCKS),
              "--out", case + "/upstream"]
    native = [java, "-jar", str(jar), "ldsc-tools", "h2-cts", "--scores", case + "/scores.tsv",
              "--counts", case + "/counts.tsv", "--tests", case + "/tests.tsv",
              "--trait", "Trait", "--family", "Panel", "--blocks", str(BLOCKS),
              "--out", case + "/native"]
    if fixed:
        oracle.extend(["--intercept-h2", "1", "--chisq-max", "16"])
        native.extend(["--intercept", "1", "--chisq-max", "16"])
    _run(oracle, work.parent, work / "upstream.stdout", env)
    _run(native, work.parent, work / "native.stdout", env)
    ref = _read(work / "upstream.cell_type_results.txt", HEADER)
    actual = _read(work / "native/cell_type_results.txt", HEADER)
    annotations = _read(work / "native/annotations.tsv", ANNOTATIONS)
    order = [row[0] for row in ref]
    if set(order) != set(TESTS) or order != [row[0] for row in actual]:
        raise ValueError(f"Unexpected result names or P-value order in {work}")
    if {row[3] for row in annotations} != set(TESTS) or any(
            row[:3] != ["Panel", str(len(TESTS)), "Trait"] for row in annotations):
        raise ValueError(f"Unexpected annotation labels in {work}")

    # A second reference operates on the original arrays, independently of both file parsers.
    bound = 16 if fixed else max(80, 0.001 * size.max())
    keep = z**2 < bound
    direct = {}
    for label, model in TESTS.items():
        cols = [names.index(s) for s in model] + list(range(width))
        fit = core.Hsq(z[keep, None]**2, scores[keep][:, cols], weight[keep, None],
                       size[keep, None].astype(float), m[None, cols].astype(float),
                       n_blocks=BLOCKS, intercept=1 if fixed else None,
                       twostep=None, old_weights=True)
        coef, se = fit.coef[0], fit.coef_se[0]
        direct[label] = (coef, se, norm.sf(coef / se))
    _write(work / "cbiit.tsv", [HEADER, *[[k, *v] for k, v in direct.items()]])
    lookup = {r[3]: r[4:] for r in annotations}
    worst = [0.0] * 3
    errors = []
    for upstream, row in zip(ref, actual):
        name = row[0]
        for source, values in (("ldsc-2.0.1", upstream[1:]), ("CBIIT", direct[name]),
                               ("annotations.tsv", lookup[name])):
            for i, value in enumerate(values):
                expected, observed = float(value), float(row[i+1])
                if not (math.isfinite(observed) and math.isfinite(expected) and
                        math.isclose(expected, observed, abs_tol=ABS_TOL[i], rel_tol=REL_TOL)):
                    errors.append([source, name, HEADER[i+1], expected, observed])
                worst[i] = max(worst[i], abs(expected - observed))
    if errors:
        _write(work / "mismatches.tsv", [["source", "name", "field", "reference", "native"], *errors])
        raise AssertionError(f"{len(errors)} differences in {work / 'mismatches.tsv'}")
    return dict(models=len(TESTS), baseline_columns=width, largest_fit=width + max(map(len, TESTS.values())),
                intercept=1 if fixed else "free", chisq_max=float(bound), snps=len(z),
                retained=int(keep.sum()), max_abs_error=dict(zip(HEADER[1:], worst)))


def check_models(output: Path, java: str, jar: Path, ldsc: Path, archive: Path) -> dict:
    """Use an empty directory. Leave the inputs, logs and compared tables available for review."""
    output, jar, ldsc, archive = (p.resolve(strict=True) for p in (output, jar, ldsc, archive))
    if any(output.iterdir()):
        raise ValueError(f"Expected an empty directory at {output}")
    root = next(p for p in ldsc.parents if (p / "ldscore/sumstats.py").is_file())
    if hashlib.sha256((root / "ldscore/sumstats.py").read_bytes()).hexdigest() != (
            "e0aaedb41e1c09547ecafc909893668790b94e3e2afa1735e28c586ac278a3b5"):
        raise ValueError("Expected the Python 3 ldsc 2.0.1 wheel")
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(root), env.get("PYTHONPATH")]))
    with np.errstate():
        core = _core(archive)
        cases = {case: _compare(output / case, core, width, fixed, java, jar, ldsc, env)
                 for case, width, fixed in [("default", 4, False), ("fixed", 52, True)]}
    return dict(status="PASS", scope="Synthetic prepared scores", models=sum(c["models"] for c in cases.values()),
                references=["ldsc 2.0.1 --h2-cts", "CBIIT 6c67395 Hsq"], blocks=BLOCKS,
                abs_tolerance=dict(zip(HEADER[1:], ABS_TOL)), rel_tolerance=REL_TOL, cases=cases)
