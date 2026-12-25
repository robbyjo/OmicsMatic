# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native PLINK subsetting to PLINK 2 and an independent bit projection."""

import argparse
import hashlib
import json
import subprocess
from decimal import Decimal
from pathlib import Path


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command, directory):
    proc = subprocess.run(command, cwd=directory, text=True, capture_output=True,
                          encoding="utf-8", errors="replace")
    if proc.returncode:
        raise ValueError(f"{command} exited {proc.returncode}\n{proc.stdout}\n{proc.stderr}")
    return proc.stdout.strip()


def metadata(path):
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        r = line.split()
        if len(r) != 6:
            raise ValueError(f"Expected six fields at {path}:{len(rows)+1}")
        for i in ((2, 3) if path.suffix == ".bim" else (4, 5)):
            r[i] = Decimal(r[i])
        rows.append(tuple(r))
    return rows


def project(bed, n, samples, variants):
    stride = (n + 3) // 4
    width = (len(samples) + 3) // 4
    result = bytearray(b"\x6c\x1b\x01")
    for v in variants:
        row = bytearray(width)
        for j, i in enumerate(samples):
            code = (bed[3 + v * stride + i // 4] >> (2 * (i % 4))) & 3
            row[j // 4] |= code << (2 * (j % 4))
        result.extend(row)
    return bytes(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "plink2", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--fixture", type=Path, default=Path(__file__).resolve().parents[3]
                        / "examples/plink-tools/pruning/known")
    args = parser.parse_args()
    out = args.out.resolve()
    prefix = args.fixture.resolve()
    paths = {ext: Path(str(prefix) + "." + ext) for ext in ("bed", "bim", "fam")}
    bed = paths["bed"].read_bytes()
    fam, bim = metadata(paths["fam"]), metadata(paths["bim"])
    if (len(fam) < 30 or len(bim) < 24 or bed[:3] != b"\x6c\x1b\x01" or
            len(bed) != 3 + len(bim) * ((len(fam) + 3) // 4)):
        raise ValueError("Expected the complete variant-major known pruning fixture")
    ids = [row[:2] for row in fam]
    markers = [row[1] for row in bim]
    absent = ("missing_family", "missing_sample")
    # Endpoints are markers. Include an overlapping interval and a one-base range.
    ranges = [(bim[i][0], int(bim[i][3]), int(bim[j][3]), f"r{i}")
              for i, j in ((14, 14), (5, 9), (2, 5))]
    cases = {
        "ranges": {"exclude-range": ranges},
        "remove": {"remove": [ids[-1], absent, ids[3], ids[1]]},
        "keep_extract": {"keep": [absent, *ids[17::-1]],
                         "extract": [*markers[::-3], "missing_snp"]},
        "exclude": {"exclude": [markers[-1], "missing_snp", markers[0]]},
        "combined": {"keep": [*ids[23::-1], (ids[0][0], ids[-2][1])],
                     "remove": [ids[4], ids[-1], absent],
                     "extract": [*markers[::-2], "missing_snp"],
                     "exclude": [markers[20], markers[1], "missing_snp"],
                     "exclude-range": ranges},
    }
    out.mkdir(parents=True)
    java, plink = (str(p.resolve()) if p.is_file() else str(p) for p in (args.java, args.plink2))
    report = {"plink_version": run([plink, "--version"], out).splitlines()[0],
              "source_sha256": digest(Path(__file__)),
              "fixture_sha256": {key: digest(path) for key, path in paths.items()}, "cases": {}}
    for name, filters in cases.items():
        work = out / name
        work.mkdir()
        native = [java, "-jar", args.jar.resolve(), "plink-tools", "--task", "subset",
                  "--bfile", prefix, "--genome-build", "GRCh37", "--out", "java"]
        original = [plink, "--bfile", prefix, "--make-bed", "--out", "original"]
        for option, values in filters.items():
            file = option + ".txt"
            data = ["\t".join(map(str, v)) if isinstance(v, tuple) else v for v in values]
            (work / file).write_text("\n".join(data) + "\n", encoding="utf-8", newline="\n")
            native.extend(["--" + option, file])
            if option not in ("exclude-range", "exclude"):
                original.extend(["--" + option, file])
        # Expand closed intervals separately from the Java implementation.
        excluded = set(filters.get("exclude", []))
        for chrom, start, stop, _ in filters.get("exclude-range", []):
            excluded.update(r[1] for r in bim if r[0] == chrom and start <= r[3] <= stop)
        if excluded:
            (work / "excluded.ids").write_text("\n".join(sorted(excluded)) + "\n",
                                               encoding="utf-8", newline="\n")
            original.extend(["--exclude", "excluded.ids"])
        samples = [i for i, pair in enumerate(ids) if pair in filters.get("keep", ids)
                   and pair not in filters.get("remove", [])]
        variants = [i for i, snp in enumerate(markers) if snp in filters.get("extract", markers)
                    and snp not in excluded]
        expected = project(bed, len(fam), samples, variants)
        run(original, work)
        run(native, work)
        for panel in (work / "original", work / "java/panel"):
            for suffix, target in ((".fam", [fam[i] for i in samples]),
                                   (".bim", [bim[i] for i in variants])):
                path = panel.with_suffix(suffix)
                if metadata(path) != target:
                    raise ValueError(f"Metadata or order mismatch in {path}")
            path = panel.with_suffix(".bed")
            if path.read_bytes() != expected:
                raise ValueError(f"BED header, genotype or padding mismatch in {path}")
        report["cases"][name] = {"samples": len(samples), "variants": len(variants),
                                 "genotypes": len(samples) * len(variants), "bed_bytes": len(expected),
                                 "bed_sha256": hashlib.sha256(expected).hexdigest()}
    if {case["samples"] % 4 for case in report["cases"].values()} != set(range(4)):
        raise ValueError("Fixture failed to cover all four BED padding cases")
    (out / "checks.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n",
                                     encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
