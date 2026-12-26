# SPDX-License-Identifier: GPL-3.0-or-later
"""Check a native sample merge on the public QTLtools chr22 panel, then replay LD and PCA.

Python 3.11+. Supply the same VCF and Windows PLINK binaries as plink-subset/RESULTS.json.
All individual data, intermediate trios and logs stay in a private temporary directory.
Only aggregate control results are written to --out/comparison.json.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import shutil
import subprocess
import tempfile
from decimal import Decimal, InvalidOperation
from pathlib import Path


PINS = {
    "vcf": "28ec28eede71d3bfe3ed06a5da1c818924459380ddd1ee16201f334361e345c0",
    "plink1": "efc55270aba7216e4fcebdf781ee04e9fa556c2fe5be1f71c836ba73930a6b6b",
    "plink2": "f498c754dd97b0010ae907fb92561f9cf5e2bca6fa15e0c527375077985f8105",
}
N, M, HALF, PANEL, K = 358, 85485, 179, 128, 5


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(root, stage, command):
    result = subprocess.run(command, cwd=root, timeout=1200, capture_output=True)
    # Never echo PLINK/Java streams, which can include paths or participant identifiers.
    if result.returncode == 3 and "-jar" in command:
        raise FileNotFoundError(stage)
    require(result.returncode == 0, f"{stage} exited {result.returncode}. Check tool versions and input files.")


def metadata(path):
    rows = []
    for line in path.read_text(encoding="utf8").splitlines():
        row = line.split()
        require(len(row) == 6, "Expected six BIM or FAM columns.")
        for i in ((2, 3) if path.suffix == ".bim" else (4, 5)):
            row[i] = Decimal(row[i])
            require(row[i].is_finite(), "Invalid numeric metadata.")
        rows.append(tuple(row))
    return rows


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def panel(prefix, samples):
    data = prefix.with_suffix(".bed").read_bytes()
    require(data[:3] == b"\x6c\x1b\x01" and len(data) == 3 + M * ((samples + 3) // 4),
            "Wrong BED header or dimensions.")
    return data


def check_split(root, source, fam, bim):
    """Recover both 179-person bit strings from the uncut row, including padding."""
    for label, people in (("first", fam[:HALF]), ("second", fam[HALF:])):
        require(metadata(root / (label + ".fam")) == people, "Split FAM mismatch.")
        require(metadata(root / (label + ".bim")) == bim, "Split BIM mismatch.")
    first, second = (panel(root / name, HALF) for name in ("first", "second"))
    width, stride = (HALF + 3) // 4, (N + 3) // 4
    mask = (1 << (2 * HALF)) - 1
    for i in range(M):
        pos, start = 3 + i * stride, 3 + i * width
        calls = int.from_bytes(source[pos:pos + stride], "little")
        require(calls >> (2 * N) == 0, "Unexpected source padding.")
        require(first[start:start + width] == (calls & mask).to_bytes(width, "little")
                and second[start:start + width] == (calls >> (2 * HALF)).to_bytes(width, "little"),
                "Split BED differs from bit projection or contains nonzero padding.")


def select(source, bim):
    """First 128 complete, polymorphic nonpalindromic SNPs with MAF >= 0.05."""
    selected = {}
    width = (N + 3) // 4
    for i, (_, name, _, _, a1, a2) in enumerate(bim):
        if "".join(sorted((a1, a2))) not in {"AC", "AG", "CT", "GT"}:
            continue
        start = 3 + i * width
        # BED 00,01,10,11 are 2,missing,1,0 copies of BIM A1.
        calls = [(2, None, 1, 0)[(source[start + j // 4] >> (2 * (j % 4))) & 3] for j in range(N)]
        if None in calls or len(set(calls)) < 2:
            continue
        count = sum(calls)
        if 20 * min(count, 2 * N - count) >= 2 * N:
            selected[name] = calls
            if len(selected) == PANEL:
                return selected
    raise ValueError("Too few complete common nonpalindromic markers.")


def dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b, strict=True))


def verify_ld(folder, selected):
    pairs = list(itertools.combinations(selected, 2))
    audit = table(folder / "pair-audit.tsv")
    require(len(audit) == len(pairs), "LD did not test the entire extracted panel.")
    passed = {}
    for (a, b), row in zip(pairs, audit, strict=True):
        require((row["SNP_A"], row["SNP_B"], int(row["N"])) == (a, b, N), "LD pair or sample count changed.")
        x, y = selected[a], selected[b]
        sx, sy = sum(x), sum(y)
        num = (N * sum(i * j for i, j in zip(x, y)) - sx * sy) ** 2
        den = (N * sum(i * i for i in x) - sx * sx) * (N * sum(j * j for j in y) - sy * sy)
        keep = 5 * num > 4 * den
        require(row["STATUS"] == ("PASS" if keep else "R2_FILTERED")
                and abs(float(row["R2"]) - num / den) <= 1e-12, "LD correlation or strict cutoff mismatch.")
        if keep:
            passed[a, b] = num / den
    report = table(folder / "plink.ld")
    require(0 < len(passed) == len(report) < len(pairs), "Expected both retained and excluded LD pairs.")
    for ((a, b), r2), row in zip(passed.items(), report, strict=True):
        require((row["SNP_A"], row["SNP_B"]) == (a, b) and abs(float(row["R2"]) - r2) <= 1e-12,
                "LD report mismatch.")
    return dict(pairs=len(pairs), r2_gt_0_8=len(passed), filtered=len(pairs) - len(passed),
                max_allowed_absolute_error=1e-12, before_after_identical=True)


def verify_pca(folder, selected, fam):
    values = table(folder / "eigenvalues.tsv")
    vectors = table(folder / "eigenvectors.tsv")
    require(len(values) == K and [(r["fid"], r["iid"]) for r in vectors] == [r[:2] for r in fam],
            "PCA dimension or fitted participant order changed.")
    # Independently evaluate (Z' Z / M) v using the original BED, without a dense GRM.
    z = []
    for calls in selected.values():
        p = sum(calls) / (2 * N)
        z.append([(d - 2 * p) / math.sqrt(2 * p * (1 - p)) for d in calls])
    previous, axes = math.inf, []
    for j, row in enumerate(values, 1):
        lam = float(row["eigenvalue"])
        axis = [float(r[f"PC{j}"]) for r in vectors]
        require(int(row["component"]) == j and 0 < lam <= previous and math.isfinite(lam),
                "Check PCA eigenvalues.")
        require(abs(dot(axis, axis) - 1) <= 1e-8 and all(abs(dot(axis, u)) <= 1e-8 for u in axes),
                "PCA orthonormality check failed.")
        projection = [dot(marker, axis) / len(z) for marker in z]
        error = [dot(column, projection) - lam * v for column, v in zip(zip(*z), axis, strict=True)]
        require(math.sqrt(dot(error, error)) / lam <= 1e-7, "PCA residual check failed.")
        axes.append(axis)
        previous = lam
    return dict(components=K, algorithm="exact", pca_missing="mean", before_after_identical=True,
                relative_residual_limit=1e-7, orthonormality_limit=1e-8)


def downstream(root, java, source, fam, bim):
    selected = select(source, bim)
    (root / "markers.txt").write_text("\n".join(selected) + "\n", encoding="utf8")
    (root / "samples.tsv").write_text("fid\tiid\tfit\tfrequency_reference\n" +
        "".join(f"{r[0]}\t{r[1]}\tyes\tyes\n" for r in fam), encoding="utf8")
    for name, prefix in (("before", "source"), ("after", "native/merged")):
        common = ["--bfile", prefix, "--no-log", "--no-config"]
        run(root, name + " LD", [*java, "ld", *common, "--extract", "markers.txt", "--format", "table",
            "--stat", "r2", "--allele-order", "bim", "--ld-window", str(PANEL), "--ld-window-kb", "100000",
            "--ld-window-r2", "0.8", "--r2-rule", "gt", "--out", name + "-ld"])
        run(root, name + " PCA", [*java, "pca", *common, "--engine", "native", "--pca-weights", "plink2",
            "--samples", "samples.tsv", "--variants", "markers.txt", "--genome-build", "GRCh37",
            "--chromosome-scope", "autosomes", "--unresolved-alleles", "error", "--algorithm", "exact",
            "--components", str(K), "--pca-missing", "mean", "--missing-genotypes", "allow",
            "--minimum-reference-calls", "2", "--out", name + "-pca"])
    for task, outputs in (("ld", ["markers.tsv", "pair-audit.tsv", "plink.ld"]),
                          ("pca", ["eigenvalues.tsv", "eigenvectors.tsv", "spectrum.tsv",
                                   "variant-weights.tsv", "projection-weights.tsv"])):
        for name in outputs:
            require(digest(root / ("before-" + task) / name) == digest(root / ("after-" + task) / name),
                    f"Pre-merge and post-merge {name} differ.")
    return dict(markers=PANEL, selection="First complete nonpalindromic SNPs with variation and MAF >= 0.05",
                ld=verify_ld(root / "after-ld", selected), pca=verify_pca(root / "after-pca", selected, fam))


def verify(root, paths):
    run(root, "PLINK 2 import", [paths["plink2"], "--vcf", paths["vcf"], "--snps-only", "just-acgt",
        "--max-alleles", "2", "--threads", "1", "--make-bed", "--out", "source"])
    fam, bim = (metadata(root / ("source." + ext)) for ext in ("fam", "bim"))
    require(len(fam) == N == len({r[:2] for r in fam}) and all(r[2:4] == ("0", "0") for r in fam),
            "Expected exactly 358 distinct founders.")
    require(len(bim) == M == len({r[1] for r in bim}) and all(r[0] == "22" for r in bim),
            "Expected 85,485 unique chromosome 22 SNPs.")
    source = panel(root / "source", N)
    common = [paths["plink1"], "--keep-allele-order", "--allow-no-sex", "--threads", "1", "--make-bed"]
    for name, people in (("first", fam[:HALF]), ("second", fam[HALF:])):
        keep = root / (name + ".txt")
        keep.write_text("".join(f"{r[0]} {r[1]}\n" for r in people), encoding="utf8")
        run(root, "PLINK 1.9 sample split", [*common, "--bfile", "source", "--keep", keep, "--out", name])
    check_split(root, source, fam, bim)
    merge = ["--bfile", "first", "--bmerge", "second", "--merge-mode", "1"]
    run(root, "PLINK 1.9 merge", [*common, *merge, "--indiv-sort", "0", "--out", "original"])
    java = [paths["java"], "-jar", paths["jar"], "plink-tools", "--task"]
    run(root, "Java merge", [*java, "merge", *merge, "--genome-build", "GRCh37", "--out", "native",
                             "--no-log", "--no-config"])
    for label, prefix in (("PLINK 1.9", root / "original"), ("Java", root / "native/merged")):
        require(metadata(prefix.with_suffix(".fam")) == fam, label + " merged FAM mismatch.")
        require(metadata(prefix.with_suffix(".bim")) == bim, label + " merged BIM mismatch.")
        require(panel(prefix, N) == source, label + " merged BED mismatch including padding.")
    missing_per_byte = [sum(((v >> j) & 3) == 1 for j in (0, 2, 4, 6)) for v in range(256)]
    missing = sum(missing_per_byte[v] for v in source[3:])
    audit = {r["measure"]: int(r["count"]) for r in table(root / "native/merge.tsv")}
    expected = dict(samples_first=HALF, samples_second=HALF, samples_union=N, samples_shared=0,
                    variants_first=M, variants_second=M, variants_shared=M, variants_written=M,
                    variants_union=M, variants_swapped=0, overlapping_cells=0, discordant_nonmissing=0,
                    missing_output_genotypes=missing)
    require(all(audit.get(k) == v for k, v in expected.items()), "Unexpected native merge audit counts.")
    result = downstream(root, java, source, fam, bim)
    return dict(status="verified", source="QTLtools 1.3.1 example_files/genotypes.chr22.vcf.gz",
                scope="Disjoint samples, identical sites. Numerical control only. No study cohort was reproduced.",
                pins=PINS, merge_mode=1, samples=N, variants=M, genotypes=N * M, missing=missing,
                split_samples=[HALF, HALF], split_bit_projection=True, bed_bytes=len(source),
                bed_sha256=hashlib.sha256(source).hexdigest(), bed_and_padding_identical=True,
                six_field_bim_fam_identical=True, merge_audit=expected, downstream=result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "plink1", "plink2", "vcf", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    out = args.out.absolute()
    if out.exists() or out.is_symlink():
        parser.exit(2, "FAIL2. Choose a new output directory.\n")
    try:
        paths = {k: p.resolve() for k, p in vars(args).items() if k != "out"}
        for key in ("java", "plink1", "plink2"):
            located = shutil.which(str(getattr(args, key)))
            if located:
                paths[key] = Path(located).resolve()
        if not all(p.is_file() for p in paths.values()):
            raise FileNotFoundError
        before = {k: digest(p) for k, p in paths.items()}
        for key, expected in PINS.items():
            require(before[key] == expected, f"Restore the pinned {key} from the plink-subset validation record.")
        out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out.parent, prefix="chr22-merge-") as tmp:
            result = verify(Path(tmp), paths)
        require(all(digest(paths[k]) == h for k, h in before.items()), "An input or tool changed during verification.")
        out.mkdir()
        (out / "comparison.json").write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
                                              encoding="utf8", newline="\n")
    except FileNotFoundError:
        parser.exit(3, "SKIP3. Restore the pinned inputs, JAR, Java and permitted PLINK binaries. Check generated files.\n")
    except ValueError as exc:
        parser.exit(2, f"FAIL2. {exc}\n")
    except (OSError, KeyError, InvalidOperation, subprocess.TimeoutExpired):
        parser.exit(2, "FAIL2. Check local execution, disk space, time limits and report formats.\n")


if __name__ == "__main__":
    main()
