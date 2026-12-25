# SPDX-License-Identifier: GPL-3.0-or-later
"""Two P097-inspired QC passes and exact PCA on the synthetic make-bed panel."""

import math
from pathlib import Path
import subprocess


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _run(work, label, command):
    result = subprocess.run([str(arg) for arg in command], cwd=work, capture_output=True,
                            encoding="utf-8", errors="replace", timeout=300)
    if result.returncode:
        warnings = work / label / "WARNINGS.md"
        detail = warnings.read_text(encoding="utf-8")[:1000] if warnings.is_file() else ""
        raise RuntimeError(f"{label} exited {result.returncode}. Review the inputs and runtime "
                           f"before retrying in new scratch space.\n{result.stdout[-600:]}\n"
                           f"{result.stderr[-1200:]}\n{detail}")


def _rows(path):
    return [line.split() for line in path.read_text(encoding="utf-8").splitlines()]


def _samples(prefix):
    fam = _rows(prefix.with_suffix(".fam"))
    _require(fam and all(len(r) == 6 and r[0] == "0" and r[2:4] == ["0", "0"] for r in fam),
             f"{prefix.name} must contain founders with FID 0")
    ids = [r[1] for r in fam]
    _require(len(set(ids)) == len(ids), f"Repeated IID in {prefix.name}")
    return ids


def _variants(prefix):
    bim = _rows(prefix.with_suffix(".bim"))
    _require(bim and all(len(r) == 6 for r in bim), f"Missing or malformed BIM in {prefix.name}")
    _require(len({r[1] for r in bim}) == len(bim), f"Repeated variant ID in {prefix.name}")
    return [(chrom, vid, pos, a1, a2) for chrom, vid, cm, pos, a1, a2 in bim]


def _compare_panel(native, upstream, ids, source):
    _require(_samples(native) == _samples(upstream) == ids, f"{native.parent.name} sample order differs")
    kept = _variants(native)
    _require(kept == _variants(upstream), f"{native.parent.name} variant IDs, order, positions or alleles differ")
    selected = {r[1] for r in kept}
    _require([r for r in source if r[1] in selected] == kept, "QC changed input marker coding or order")
    packed = native.with_suffix(".bed").read_bytes()
    stride = (len(ids) + 3) // 4
    _require(packed[:3] == b"\x6c\x1b\x01" and len(packed) == 3 + stride * len(kept),
             f"{native.parent.name} invalid BED header or dimensions")
    _require(packed == upstream.with_suffix(".bed").read_bytes(), f"{native.parent.name} packed BED differs")
    return kept


def _checked_error(actual, printed, tolerance, field):
    # PLINK 2 prints six significant digits and can omit trailing zeroes.
    magnitude = min(abs(actual), abs(printed))
    radius = 0.5 * 10 ** (math.floor(math.log10(magnitude)) - 5) if magnitude else 0
    error = abs(actual - printed)
    _require(error <= radius + tolerance, f"{field} differs from PLINK 2 ({actual} vs {printed})")
    return error


def _compare_pca(work, ids):
    native = work / "pca"
    labels = [str(i) for i in range(1, 11)]
    stats = _rows(native / "eigenvalues.tsv")
    other = _rows(work / "original.eigenval")
    _require(stats[0] == ["component", "eigenvalue"] and [r[0] for r in stats[1:]] == labels
             and all(len(r) == 2 for r in stats) and len(other) == 10 and all(len(r) == 1 for r in other),
             "Expected ten PCA eigenvalues")
    values = [float(r[1]) for r in stats[1:]]
    printed = [float(r[0]) for r in other]
    for series in (values, printed):
        _require(all(math.isfinite(x) and x > 0 for x in series)
                 and all(a > b for a, b in zip(series, series[1:])), "Invalid or tied PCA eigenvalues")
    value_error = max(_checked_error(x, y, 1e-10, "Eigenvalue") for x, y in zip(values, printed))

    components = ["PC" + i for i in labels]
    matrices = []
    for path, header in [(native / "eigenvectors.tsv", ["fid", "iid"]),
                         (work / "original.eigenvec", ["#FID", "IID"])]:
        rows = _rows(path)
        _require(rows[0] == header + components and all(len(r) == 12 for r in rows)
                 and [r[:2] for r in rows[1:]] == [["0", iid] for iid in ids],
                 f"{path.name} PCA dimensions or sample order differ")
        columns = [[float(row[i]) for row in rows[1:]] for i in range(2, 12)]
        _require(all(math.isfinite(x) for col in columns for x in col), f"{path.name} nonfinite coordinate")
        matrices.append(columns)
    left, right = matrices
    gram_error = max(abs(math.fsum(x * y for x, y in zip(a, b)) - int(i == j))
                     for i, a in enumerate(left) for j, b in enumerate(left))
    _require(gram_error <= 1e-8, "Native eigenvectors are not orthonormal")
    coordinate_error = 0.0
    for pc, a, b in zip(components, left, right):
        sign = -1 if math.fsum(x * y for x, y in zip(a, b)) < 0 else 1
        for x, y in zip(a, b):
            coordinate_error = max(coordinate_error, _checked_error(sign * x, y, 1e-9, pc))
    return dict(algorithm="exact", missing="mean", samples=len(ids), components=10,
                coordinates_checked=10 * len(ids), max_abs_eigenvalue_error=value_error,
                max_abs_sign_aligned_coordinate_error=coordinate_error, max_native_gram_error=gram_error)


def verify_qc(java, jar, plink, root, panel):
    """Check two independent native and PLINK 2 pipelines. All outputs stay under root/p097."""
    work = Path(root).resolve() / "p097"
    work.mkdir()
    panel = Path(panel).resolve()
    native = upstream = panel / "panel"
    ids = _samples(native)
    _require(len(ids) == 180, "Expected the 180-founder synthetic panel")
    variants = _variants(native)
    samples = panel / "qc-samples.tsv"
    common = [java, "-jar", jar, "plink-tools", "--engine", "native", "--no-config", "--no-log",
              "--genome-build", "GRCh38", "--chromosome-scope", "autosomes", "--unresolved-alleles", "error"]
    original = [plink, "--threads", "1", "--memory", "640"]
    report = dict(order="samples-then-variants", frequency_population="founders",
                  hwe="exact", hwe_k=0, keep_fewhet=False, stages=[])
    for stage, geno, mac, hwe in [(1, "0.10", 10, "1e-15"), (2, "0.02", 0, "1e-6")]:
        out = work / f"qc{stage}"
        prefix = work / f"plink{stage}"
        subset = []
        if stage == 2:
            # The native mask names every FAM record. PLINK 2 receives only the selected pairs.
            samples = work / "subset.tsv"
            samples.write_text("fid\tiid\tinclude\tgroup\n" + "".join(
                f"0\t{iid}\t{'yes' if i < 126 else 'no'}\tunassigned\n" for i, iid in enumerate(ids)),
                encoding="utf-8")
            ids = ids[:126]
            keep = work / "subset.keep"
            keep.write_text("#FID\tIID\n" + "".join(f"0\t{iid}\n" for iid in ids), encoding="utf-8")
            subset = ["--keep", keep]

        _run(work, out.name, common + [
            "--task", "qc", "--bfile", native, "--samples", samples, "--out", out,
            "--qc-order", "samples-then-variants", "--maximum-sample-missing", "1",
            "--maximum-variant-missing", geno, "--minimum-maf", "0.05", "--minimum-mac", mac,
            "--frequency-population", "founders", "--hwe-mode", "exact", "--hwe-p", hwe,
            "--hwe-k", "0", "--hwe-keep-fewhet", "no", "--hwe-population", "all",
            "--hwe-founders", "founders", "--hwe-unreportable", "exclude", "--final-check", "fail"])
        # No --mind restriction, midp or keep-fewhet. The positional zero fixes HWE k.
        _run(work, prefix.name, original + ["--bfile", upstream] + subset
             + ["--geno", geno, "--maf", "0.05"] + (["--mac", mac] if mac else [])
             + ["--hwe", hwe, "0", "--make-bed", "--out", prefix])
        native, upstream = out / "genotypes", prefix
        kept = _compare_panel(native, upstream, ids, variants)
        report["stages"].append(dict(stage=stage, geno=float(geno), mac=mac, maf=0.05, hwe_p=float(hwe),
                                     samples=len(ids), input_variants=len(variants), retained_variants=len(kept),
                                     packed_calls_checked=len(ids) * len(kept)))
        variants = kept

    fit = work / "fit.tsv"
    fit.write_text("fid\tiid\tfit\tfrequency_reference\n" + "".join(
        f"0\t{iid}\tyes\tyes\n" for iid in ids), encoding="utf-8")
    markers = work / "variants.txt"
    markers.write_text("".join(r[1] + "\n" for r in variants), encoding="utf-8")
    _run(work, "pca", common + [
        "--task", "pca", "--bfile", native, "--samples", fit, "--variants", markers,
        "--algorithm", "exact", "--components", "10", "--pca-missing", "mean",
        "--missing-genotypes", "allow", "--minimum-reference-calls", "2",
        "--pca-weights", "plink2", "--out", work / "pca"])
    _run(work, "original", original + ["--bfile", upstream, "--pca", "10", "meanimpute",
                                       "scols=fid", "--out", work / "original"])
    report["pca"] = _compare_pca(work, ids)
    return report
