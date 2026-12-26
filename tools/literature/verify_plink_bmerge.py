# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the native two-panel BED merge against an installed PLINK 1.9.

Python 3.11+. Uses synthetic data only. Keep the scratch directory until the
comparison has been reviewed. Only comparison.json is a success record.
"""
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path
import shutil
import subprocess
import sys


def require(ok, message):
    if not ok:
        raise ValueError(message)


def file_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def digest(value):
    raw = json.dumps(value, separators=(",", ":"), sort_keys=True).encode()
    return hashlib.sha256(raw).hexdigest()


def run(args, cwd):
    proc = subprocess.run(args, cwd=cwd, capture_output=True, timeout=120)
    text = (proc.stdout + proc.stderr).decode("utf-8", "replace")
    require(proc.returncode == 0, f"{cwd.name} {Path(args[0]).name} exited {proc.returncode}\n{text[-1600:]}")
    return text


# BED codes in low-bit-first order: A1/A1, missing, heterozygote, A2/A2.
def alleles(code, a1, a2):
    return (a1 + "/" + a1, ".", "/".join(sorted([a1, a2])), a2 + "/" + a2)[code]


def write_panel(folder, name, ids, sites):
    # Each site gives the chromosome, marker, bp, ordered A1/A2 and BED codes.
    fam = [(f"F{i // 3 + 1}", f"I{i % 5 + 1}", "0", "0", str(1 + i % 2), "-9") for i in ids]
    require(len({r[:2] for r in fam}) == len(fam), "Bad synthetic sample identities")
    bim = [(str(ch), snp, "0", str(bp), a, b) for ch, snp, bp, a, b, _ in sites]
    for ext, rows in [("fam", fam), ("bim", bim)]:
        (folder / f"{name}.{ext}").write_text(
            "".join("\t".join(row) + "\n" for row in rows), encoding="ascii", newline="\n")
    bed = bytearray(b"\x6c\x1b\x01")
    calls = {}
    for _, snp, _, a1, a2, codes in sites:
        require(len(codes) == len(ids), "Bad synthetic genotype count")
        for i in range(0, len(codes), 4):
            bed.append(sum(c << (j * 2) for j, c in enumerate(codes[i:i + 4])))
        for (fid, iid, *_), code in zip(fam, codes, strict=True):
            calls[snp, fid, iid] = alleles(code, a1, a2)
    (folder / f"{name}.bed").write_bytes(bed)
    return calls


def fixtures():
    # Every ordered pair of the four hard-call states, with the second panel
    # permuted, and one extra sample to exercise BED byte boundaries.
    old = list(range(17))
    new = old[6::2] + old[1::2] + old[:6:2]
    pairs = list(itertools.product(range(4), repeat=2)) + [(2, 2)]
    yield "all_pairs", old, new, [
        (1, "rs1", 100, "A", "G", [pairs[i][0] for i in old]),
        (2, "rs2", 200, "T", "C", [pairs[i][0] for i in old]),
    ], [
        (1, "rs1", 100, "A", "G", [pairs[i][1] for i in new]),
        (2, "rs2", 200, "C", "T", [pairs[i][1] for i in new]),
    ]

    # Non-sorted sample IDs. Some subjects share the same IID across families.
    yield "partial", [7, 0, 2, 5, 1], [2, 9, 5, 0, 1, 10], [
        (1, "rs10", 10, "G", "A", [3, 2, 1, 0, 2]),
        (1, "rs30", 30, "C", "T", [1, 3, 0, 2, 1]),
        (2, "rs50", 50, "T", "C", [2, 1, 2, 3, 0]),
    ], [
        (1, "rs20", 20, "A", "G", [1, 2, 3, 0, 3, 2]),
        (1, "rs30", 30, "T", "C", [2, 3, 2, 0, 3, 0]),
        (2, "rs40", 40, "G", "A", [3, 0, 2, 1, 2, 0]),
        (2, "rs50", 50, "T", "C", [0, 2, 2, 1, 1, 3]),
    ]
    yield "disjoint", [8, 1, 6], [4, 9, 10, 3, 11, 7], [
        (1, "rs11", 11, "C", "T", [2, 3, 0]),
        (2, "rs12", 12, "G", "A", [0, 2, 1]),
    ], [
        (1, "rs11", 11, "T", "C", [3, 0, 2, 1, 2, 0]),
        (2, "rs12", 12, "G", "A", [0, 2, 3, 2, 0, 1]),
    ]


def rows(prefix, suffix):
    lines = prefix.with_suffix(suffix).read_text(encoding="ascii").splitlines()
    result = [line.split() for line in lines]
    require(result and all(len(row) == 6 for row in result), f"Invalid {prefix.name}{suffix}")
    return result


def read_panel(prefix):
    samples = rows(prefix, ".fam")
    variants = [(int(c), snp, float(cm), int(pos), a, b)
                for c, snp, cm, pos, a, b in rows(prefix, ".bim")]
    bed = prefix.with_suffix(".bed").read_bytes()
    stride = (len(samples) + 3) // 4
    require(bed[:3] == b"\x6c\x1b\x01" and len(bed) == 3 + stride * len(variants),
            f"Bad BED size or encoding for {prefix.name}")
    calls = [[alleles((bed[3 + i * stride + j // 4] >> (2 * (j % 4))) & 3, a, b)
              for j in range(len(samples))] for i, (*_, a, b) in enumerate(variants)]
    return samples, variants, calls


def normalize(raw):
    if raw in {"0", "0/0", "00", ".", "./.", "NA"}:
        return "."
    pair = raw.split("/")
    require(len(pair) == 2 and all(x in ("A", "G", "T", "C") for x in pair),
            f"Invalid reported genotype {raw!r}")
    return "/".join(sorted(pair))


def differences(path, native):
    fields = ("SNP", "FID", "IID", "NEW", "OLD")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        table = csv.reader(stream, delimiter="\t") if native else (line.split() for line in stream)
        header = next(table, [])
        require(set(fields) <= set(header) and len(header) == len(set(header)), "Bad mismatch header")
        result = {}
        for line in table:
            row = dict(zip(header, line, strict=True))
            key = (row["SNP"], row["FID"], row["IID"])
            require(key not in result, f"Duplicate difference {key}")
            result[key] = (normalize(row["NEW"]), normalize(row["OLD"]))
    return result

def compare_panels(root, calls, label):
    upstream = read_panel(root / "upstream")
    native = read_panel(root / "native" / "merged")
    samples, variants, values = upstream
    require(len(samples) == len({k[1:] for k in calls}), label + " incomplete sample union")
    require(len(variants) == len({k[0] for k in calls}), label + " incomplete marker union")
    for field, left, right in zip(("FAM", "BIM", "calls"), upstream, native, strict=True):
        if left != right:
            for i, (a, b) in enumerate(itertools.zip_longest(left, right), 1):
                if a != b:
                    raise ValueError(f"{label} {field} row {i} differs. PLINK {a!r}, Java {b!r}")
    return dict(samples=len(samples), variants=len(variants), genotypes=len(samples) * len(variants),
                missing=sum(row.count(".") for row in values), decoded_sha256=digest(upstream))


def compare_diff(root, left, right, mode, label):
    for suffix in ("bed", "bim", "fam"):
        require(not (root / "native" / f"merged.{suffix}").exists(),
                label + " unexpected merged panel for a report-only mode")
    upstream = differences(root / "upstream.diff", False)
    native = differences(root / "native" / "differences.tsv", True)
    expected = {key: (right[key], left[key]) for key in left.keys() & right.keys()
                if right[key] != left[key] and (mode == 6 or "." not in (left[key], right[key]))}
    require(expected, label + " empty control")
    for name, actual in [("PLINK", upstream), ("Java", native)]:
        for key in sorted(expected.keys() | actual.keys()):
            if actual.get(key) != expected.get(key):
                raise ValueError(f"{label} {name} difference {key} expected {expected.get(key)!r}, "
                                 f"observed {actual.get(key)!r}")
    # Keep the original unsorted upstream discrepancies visible. Never relabel an observed row.
    natural = differences(root / "natural.diff", False)
    require(natural == expected, label + " natural order differs from input truth")
    unsorted = differences(root / "original.diff", False)
    roster = list(dict.fromkeys(tuple(r[:2]) for name in ("first", "second")
                                for r in rows(root.parent / name, ".fam")))
    ordinal = dict(zip(roster, sorted(roster), strict=True))
    alternate = {(snp, *ordinal[fid, iid]): pair for (snp, fid, iid), pair in expected.items()}
    mismatch = sorted(k for k in unsorted.keys() | expected.keys() if unsorted.get(k) != expected.get(k))
    require(unsorted == expected or unsorted == alternate, label + " unrecognized order-0 discrepancy")
    details = [dict(key=list(k), expected=list(expected[k]) if k in expected else None,
                    observed=list(unsorted[k]) if k in unsorted else None) for k in mismatch]
    return dict(compared=len(left.keys() & right.keys()), differences=len(expected),
                ascii_matches=True, natural_matches=True, original_order_unequal_keys=len(mismatch),
                original_order_discrepancies=details, original_order_sha256=digest(sorted(unsorted.items())),
                decoded_sha256=digest(sorted(expected.items())))


def verify(java, jar, plink, dest):
    version = run([plink, "--version"], dest).splitlines()[0].strip()
    require(version.startswith("PLINK v1.9"), "Choose a PLINK 1.9 executable")
    cases = {}
    for name, first, second, old_sites, new_sites in fixtures():
        folder = dest / name
        folder.mkdir()
        left = write_panel(folder, "first", first, old_sites)
        right = write_panel(folder, "second", second, new_sites)
        controls = {f.name: file_hash(f) for f in folder.iterdir()}
        modes = {}
        for mode in range(1, 8 if left.keys() & right.keys() else 6):
            label = f"{name} mode {mode}"
            local = folder / f"mode{mode}"
            local.mkdir()
            cmd = ["--bfile", folder / "first", "--bmerge", folder / "second", "--merge-mode", str(mode)]
            orders = [("0", "upstream")] if mode <= 5 else [
                ("ascii", "upstream"), ("natural", "natural"), ("0", "original")]
            for order, prefix in orders:
                run([plink, *cmd, "--keep-allele-order", "--indiv-sort", order, "--threads", "1",
                     "--memory", "64", "--out", prefix], local)
            run([java, "-jar", jar, "plink-tools", "--task", "merge", *cmd, "--genome-build", "GRCh38",
                 "--out", "native", "--no-log", "--no-config"], local)
            modes[str(mode)] = (compare_panels(local, left.keys() | right.keys(), label) if mode <= 5
                                else compare_diff(local, left, right, mode, label))
            require(all(file_hash(folder / f) == sha for f, sha in controls.items()),
                    label + " changed an input")
        cases[name] = dict(fixture_sha256=digest(controls), modes=modes)
    results = [r for case in cases.values() for r in case["modes"].values()]
    different = sum(r.get("original_order_unequal_keys", 0) > 0 for r in results)
    if different:
        print(f"WARNING. {different} upstream --indiv-sort 0 reports disagree with known sample keys. "
              "Inspect comparison.json and use --indiv-sort ascii to cross-check.", file=sys.stderr)
    return dict(status="verified", synthetic=True, version=version, plink_sha256=file_hash(plink),
                upstream_original_order_reports_with_discrepancies=different,
                cases=cases, comparisons=len(results), merged_panels=sum("genotypes" in r for r in results),
                genotypes=sum(r.get("genotypes", 0) for r in results),
                discrepancy_tables=sum("differences" in r for r in results),
                discrepancies=sum(r.get("differences", 0) for r in results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--plink", required=True)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.out.exists():
        parser.exit(2, "FAIL2. Supply a fresh scratch directory.\n")
    java, plink = shutil.which(args.java), shutil.which(args.plink)
    if not java or not plink or not args.jar.is_file():
        parser.exit(3, "SKIP3. Supply Java, a built JAR and PLINK 1.9. Skip if installation is prohibited.\n")
    try:
        files = [Path(java).resolve(), args.jar.resolve(), Path(plink).resolve()]
        before = [file_hash(f) for f in files]
        root = args.out.resolve()
        root.mkdir(parents=True)
        result = verify(*files, root)
        require(before == [file_hash(f) for f in files], "An executable or JAR changed during verification")
        with (root / "comparison.json").open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(result, stream, indent=2, sort_keys=True)
            stream.write("\n")
    except (ValueError, OSError, IndexError, csv.Error, subprocess.SubprocessError) as error:
        parser.exit(2, f"FAIL2. Review the generated panels and tool logs in the scratch directory.\n{error}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
