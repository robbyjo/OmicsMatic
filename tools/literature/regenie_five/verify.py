#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check literal study memberships, assigned BIM rows and native scores against REGENIE 4.1.3."""
import argparse
from collections import defaultdict
import csv
from decimal import Decimal
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

N = 500
# Reported stratum frequencies and counts deliberately differ from the 500 complete analysis samples.
# ID, POS, REF, ALT, GENE, functional group, AAF, ALT count
SITES = [
    ("L", 100, "A", "T", "G1", "loss", "0.000002", 1),
    ("X", 101, "A", "C", "G1", "five", "0.000002", 1),
    ("M", 101, "A", "G", "G1", "some", "0.00001", 5),
    ("Z", 102, "T", "C", "G1", "zero", "0.000002", 1),
    ("B", 103, "C", "T", "G1", "five", "0.005", 2500),
    ("C", 104, "G", "C", "G1", "some", "0.001", 500),
    ("D", 105, "T", "G", "G1", "zero", "0.01", 5000),
    ("F", 106, "AC", "A", "G1", "loss", "0.0001", 50),
    ("J", 107, "G", "A", "G1", "some", "0.0051", 2550),
    ("U", 108, "A", "C", "G1", "other", ".", "."),
    ("X", 101, "A", "C", "G2", "loss", "0.000002", 1),
    ("Z", 102, "T", "C", "G2", "five", "0.000002", 1),
]
PROFILES = {
    "p127-regenie": ["0.01", "0.001", "0.00001"],
    "p127-meta": ["0.01", "0.005", "0.001", "0.00001"],
    "p152-methods": ["0.01", "0.005", "0.001", "0.0001"],
    "p152-results": ["0.01", "0.001", "0.0001", "0.00001"],
}
HEADER = ("genome_build chrom pos ref alt gene transcript consequence SIFT_pred Polyphen2_HDIV_pred "
          "Polyphen2_HVAR_pred LRT_pred MutationTaster_pred aaf alt_count").split()


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def write(path, lines):
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def panel(root, first):
    write(root / "g.fam", [f"F p{i} 0 0 1 -9" for i in range(N)])
    write(root / "pheno", ["FID IID Y"] +
          [f"F p{i} {(i * 241 + i*i*3) % 937 - 468}" for i in range(N)])
    write(root / "binary", ["FID IID Y"] + [f"F p{i} {int(i % 7 < 3)}" for i in range(N)])
    write(root / "loco", ["FID_IID " + " ".join(f"F_p{i}" for i in range(N)), "1" + " 0"*N])
    bim, data, dosages = [], bytearray([108, 27, 1]), {}
    for j, (vid, pos, ref, alt, *_) in enumerate(SITES):
        if vid in dosages:
            continue
        bim.append(f"1 {vid} 0 {pos} " + (ref + " " + alt if first else alt + " " + ref))
        calls = [int((i + 5*j) % (31 + j) == 0) for i in range(N)]
        calls[3] = 1
        calls[23 + j] = 2
        if vid == "J":
            calls = [0]*N
            calls[120] = 1
        dosages[vid] = calls
        code = [0, 2, 3] if first else [3, 2, 0]
        for k in range(0, N, 4):
            data.append(sum(code[calls[k+i]] << (2*i) for i in range(4)))
    write(root / "g.bim", bim)
    (root / "g.bed").write_bytes(data)
    rows = ["\t".join(HEADER)]
    for vid, pos, ref, alt, gene, cat, aaf, count in reversed(SITES):
        term = {"loss": "frameshift_variant" if vid == "F" else "stop_gained",
                "other": "synonymous_variant"}.get(cat, "missense_variant")
        votes = {"five": "11111", "some": "01100", "zero": "00000"}.get(cat, ".....")
        rows.append("\t".join(["GRCh38", "chr1", str(pos), ref, alt, gene, "T"+gene, term, *votes, aaf, str(count)]))
    write(root / "calls.tsv", rows)
    return dosages


def expected(root, profile, zero):
    """Give upstream one set per literal gene-mask-bin and select only its all-frequency output."""
    groups = {"plof": {"loss"}, "five": {"five"}, "any": {"five", "some"},
              "all": {"zero"} if zero else {"five", "some", "zero"}}
    for name in ("five", "any", "all"):
        groups["plof_" + name] = groups[name] | {"loss"}
    include_eq = profile == "p152-methods"
    sets, anno, mapping = [], [], {}
    anchors = {"G1": 100, "G2": 101}
    for gene in anchors:
        for name, categories in groups.items():
            for threshold in PROFILES[profile] + [None]:
                eligible = []
                for vid, _, _, _, g, cat, aaf, count in SITES:
                    if g != gene or cat not in categories:
                        continue
                    if threshold is None:
                        take = count == 1
                    elif include_eq:
                        take = Decimal(aaf) <= Decimal(threshold)
                    else:
                        take = Decimal(aaf) < Decimal(threshold)
                    if take:
                        eligible.append(vid)
                if not eligible:
                    continue
                label = ("LE_" if include_eq else "LT_") + threshold if threshold else "SINGLETON"
                target = f"{gene}.{name}.{label}"
                key = f"S{len(sets)}"
                sets.append(f"{key} 1 {anchors[gene]} " + ",".join(eligible))
                anno.extend(f"{vid} {key} A" for vid in eligible)
                mapping[key + ".M.all"] = (target, eligible)
    write(root / "sets", sets)
    write(root / "annotations", anno)
    write(root / "defs", ["M A"])
    return mapping


def compare(root, binary, expected_sets, calls):
    raw = (root / "ref_Y.regenie").read_text().splitlines()
    rows = [dict(zip(raw[1].split(), row.split(), strict=True)) for row in raw[2:]]
    reference = {row["ID"]: row for row in rows if row["ID"].endswith(".all")}
    # REGENIE also scores observed singletons within each set, independent of the supplied stratum.
    extras = {k.removesuffix(".all") + ".singleton": ["J"]
              for k, (_, members) in expected_sets.items() if "J" in members}
    all_keys = set(expected_sets) | set(extras)
    check(len(rows) == len(all_keys) and {row["ID"] for row in rows} == all_keys, "Unexplained reference scores")
    check(len(reference) == len(expected_sets) and reference.keys() == expected_sets.keys(),
          ("missing, extra or repeated reference masks", reference.keys() ^ expected_sets.keys()))
    out = root / "java"
    results = table(out / "results.tsv")
    actual = {row["ID"]: row for row in results}
    check(len(results) == len(actual) == len(reference), "score count")
    variants = defaultdict(list)
    for row in table(out / "membership.tsv"):
        check(row["ORIGIN"] == "fixed", row)
        variants[row["ID"]].append(row["VARIANT"])
    printed = {}
    for line in (root / "ref_masks.snplist").read_text().splitlines():
        key, chrom, pos, ids = line.split()
        check(key not in printed, key)
        printed[key] = ids.split(",")
    check(printed.keys() == all_keys and all(printed[k] == v for k, v in extras.items()) and variants.keys() == actual.keys(), "membership coverage")
    exported = (root / "ref_masks.bed").read_bytes()
    bim = (root / "ref_masks.bim").read_text().splitlines()
    check(exported[:3] == bytes([108, 27, 1]) and len(exported) == 3 + len(bim)*N//4, "mask BED")
    check((root / "ref_masks.fam").read_text().splitlines()[0].split()[:2] == ["F", "p0"], "sample order")
    check([r.split()[:2] for r in (root / "ref_masks.fam").read_text().splitlines()] ==
          [r.split()[:2] for r in (root / "g.fam").read_text().splitlines()], "sample identity")
    ids = [line.split()[1] for line in bim]
    check(len(ids) == len(set(ids)) and set(ids) == all_keys, "exported genotype identities")
    fields = ["BETA", "SE", "CHISQ", "LOG10P", "A1FREQ"]
    exact = ["CHROM", "GENPOS", "ALLELE0", "N", "TEST"]
    if binary:
        fields += ["A1FREQ_CASES", "A1FREQ_CONTROLS"]
        exact += ["N_CASES", "N_CONTROLS"]
    errors = dict.fromkeys(fields, 0.)
    for key, (target, members) in expected_sets.items():
        check(printed[key] == members == variants[target], (key, target, printed[key], members, variants[target]))
        start = 3 + ids.index(key)*N//4
        collapsed = [[2, -1, 1, 0][(exported[start + i//4] >> (2*(i % 4))) & 3] for i in range(N)]
        check(collapsed == [max(calls[v][i] for v in members) for i in range(N)], ("max dosage", key))
        row = actual[target]
        check(row["ALLELE1"] == target.split(".", 1)[1], (key, row))
        check(math.isclose(float(row["A1FREQ"]), sum(collapsed)/(2*N), abs_tol=1e-12), (key, "frequency"))
        for field in exact:
            check(reference[key][field] == row[field], (key, field, reference[key][field], row[field]))
        for field in fields:
            a, b = float(reference[key][field]), float(row[field])
            check(math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=5.1e-6, abs_tol=1e-12),
                  (target, field, a, b))
            errors[field] = max(errors[field], abs(a-b))
    for key in extras:
        start = 3 + ids.index(key)*N//4
        observed = [[2, -1, 1, 0][(exported[start + i//4] >> (2*(i % 4))) & 3] for i in range(N)]
        check(observed == calls["J"], ("observed singleton", key))
    return dict(observed_only_singleton_masks=len(extras), scores=len(reference), memberships=sum(map(len, variants.values())),
                checked_dosages=N*len(reference), max_absolute_error=errors)


def verify(args):
    args.out.mkdir()
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", LC_ALL="C")
    executable = str(args.regenie.resolve())
    java = [args.java, "-jar", str(args.jar.resolve())]

    def run(folder, command, expected_code=0):
        p = subprocess.run(command, cwd=folder, env=env, timeout=180, capture_output=True)
        check(p.returncode == expected_code, (command[0], folder.name, p.returncode, p.stdout[-650:], p.stderr[-650:]))
        if expected_code:
            dest = folder / command[command.index("--out")+1]
            marker = {2: "FAIL2", 3: "SKIP3"}[expected_code]
            check(marker in (dest / "WARNINGS.md").read_text() and marker.encode() in p.stderr
                  and not list(dest.glob("*.tsv")), ("partial results", dest))
        return p.stdout.strip()

    check(run(args.out, [executable, "--version"]) == b"v4.1.3", "Supply original REGENIE 4.1.3")
    cases = {}
    for i, profile in enumerate(PROFILES):
        for binary in (False, True):
            first = bool(i % 2) != binary
            zero = profile.startswith("p127") and first
            label = profile + ("-bt" if binary else "-qt")
            root = args.out / label
            root.mkdir()
            doses = panel(root, first)
            mapping = expected(root, profile, zero)
            source = java + ["missense-votes", "five", "--input", "calls.tsv", "--build", "GRCh38",
                             "--calls", "binary", "--profile", profile, "--out", "votes"]
            if profile.startswith("p127"):
                source.extend(["--p127-all", "zero" if zero else "inclusive"])
            run(root, source)
            pheno = "binary" if binary else "pheno"
            ref = [executable, "--step", "2", "--bed", "g", "--ignore-pred", "--bt" if binary else "--qt",
                   "--threads", "1", "--seed", "17", "--bsize", "100", "--minMAC", "1", "--phenoFile", pheno,
                   "--phenoColList", "Y", "--set-list", "sets", "--anno-file", "annotations", "--mask-def", "defs",
                   "--aaf-bins", "1", "--build-mask", "max", "--write-mask-snplist", "--write-mask",
                   "--strict-check-burden", "--out", "ref"]
            if binary:
                ref.append("--af-cc")
            if first:
                ref.append("--ref-first")
            run(root, ref)
            cmd = java + ["regenie-tools", "--method", "bt-burden-java" if binary else "burden-java",
                          "--phenotypes", pheno, "--phenotype-columns", "Y", "--loco", "loco", "--genotypes", "g",
                          "--allele-order", "first" if first else "last", "--genome-build", "b38", "--min-mac", "1",
                          "--mask-rule", "max", "--five-votes", "votes", "--no-log", "--no-config"]
            run(root, cmd + ["--out", "java"])
            cases[label] = dict(first_reference=first, zero_only=zero, **compare(root, binary, mapping, doses))
            if label == "p152-methods-qt":
                run(root, cmd + ["--aaf-bins", ".01", "--out", "conflict"], 2)
                altered = root / "votes" / "rows.tsv"
                original = altered.read_bytes()
                altered.write_bytes(original + b"\n")
                run(root, cmd + ["--out", "edited"], 2)
                altered.write_bytes(original)
                # A regenerated checksum must not make a changed scientific decision acceptable.
                manifest = root / "votes" / "manifest.yaml"
                metadata = manifest.read_bytes()
                membership = root / "votes" / "memberships.tsv"
                cells = membership.read_bytes()
                fields = cells.splitlines()[1].split(b"\t")
                fields[9] = b"0" if fields[9] == b"1" else b"1"
                modified = cells.replace(cells.splitlines()[1], b"\t".join(fields), 1)
                def digest(data):
                    return hashlib.sha256(data).hexdigest().encode()
                check(digest(cells) in metadata, "Membership hash")
                membership.write_bytes(modified)
                manifest.write_bytes(metadata.replace(digest(cells), digest(modified)))
                run(root, cmd + ["--out", "inconsistent"], 2)
                check("Inconsistent plof" in (root / "inconsistent" / "WARNINGS.md").read_text(),
                      "Semantic membership check")
                membership.write_bytes(cells)
                manifest.write_bytes(metadata)
                unavailable = list(cmd)
                unavailable[unavailable.index("votes")] = "absent"
                run(root, unavailable + ["--out", "missing"], 3)
    result = dict(cases=cases, subjects=N, skipped_missing=3, rejected_changed_file=2, rejected_inconsistent_vote=2, rejected_second_frequency_filter=2,
                  version="4.1.3", executable_sha256=hashlib.sha256(args.regenie.read_bytes()).hexdigest(),
                  source="https://github.com/rgcgithub/regenie/tree/v4.1.3",
                  scope="Synthetic autosomal PLINK BED, max dosage, quantitative and binary scores with zero offsets.",
                  relative_tolerance=5.1e-6, absolute_tolerance=1e-12)
    for field in ("scores", "memberships", "checked_dosages", "observed_only_singleton_masks"):
        result[field] = sum(r[field] for r in cases.values())
    write(args.out / "comparison.json", [json.dumps(result, sort_keys=True, indent=2)])
    print("PASS", len(cases), "comparisons,", result["scores"], "scores,", result["memberships"],
          "memberships,", result["checked_dosages"], "upstream dosages")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--regenie", type=Path, required=True)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    for path in (args.jar, args.regenie):
        if not path.is_file():
            print("SKIP3. Restore", path, file=sys.stderr)
            return 3
    try:
        verify(args)
    except (ValueError, KeyError, OSError, subprocess.SubprocessError) as error:
        print("FAIL2. Check the runtime, masks and comparison details. Retry in a fresh directory.", error, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
