#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay Java unphased dosage LD and clumping against the pinned PLINK 2 on synthetic panels."""
import argparse
from decimal import Decimal
import gzip
import json
import math
from pathlib import Path
import struct

from check_clump import VCF, VCF_SHA256, associations, eligible, table
from check_glm import read_tsv, require, run, sha
from check_ld import TOLERANCE
from check_native_score import fixture

REPO = Path(__file__).resolve().parents[3]
P107 = ["--clump-p1", "2.5e-8", "--clump-r2", "0.01", "--clump-p2", "1", "--clump-kb", "500"]


def compare_counts(out, direct, ids):
    for suffix, columns in (("acount", ("#CHROM", "ID", "REF", "ALT", "OBS_CT")),
                            ("vmiss", ("#CHROM", "POS", "ID", "MISSING_DOSAGE_CT", "MISSING_CT", "OBS_CT"))):
        observed = read_tsv(out / ("panel."+suffix))
        expected = read_tsv(direct.with_suffix("."+suffix))
        require(len(observed) == len(expected) == len(ids), "Wrong count report length")
        for name, row, ref in zip(ids, observed, expected):
            require(name == row["ID"] and all(row[k] == ref[k] for k in columns),
                    f"{direct.name} {name} {suffix} differs: {row} vs {ref}")
            # PLINK 2 displays fractional counts to six significant figures.
            if suffix == "acount":
                require(math.isclose(float(row["ALT_CTS"]), float(ref["ALT_CTS"]), rel_tol=5.01e-6),
                        f"{direct.name} {name} ALT_CTS differs: {row} vs {ref}")


def compare_ld(out, direct, stat, ids, phase="unphased", symmetric=None):
    suffix = "." + phase + ".vcor" + ("1" if stat == "r" else "2") + ".bin"
    reports = [(out / "panel").with_suffix(suffix), direct.with_suffix(suffix)]
    n = len(ids)
    require([r["ID"] for r in read_tsv(out / "markers.tsv")] == ids, "Incorrect marker order")
    for file in reports:
        require(Path(str(file)+".vars").read_text().splitlines() == ids, "Incorrect .vars order")
        require(file.stat().st_size == n*n*8, "Wrong matrix dimensions")
    largest = 0.
    undefined = negative = 0
    ties = set()
    if phase == "phased":
        for m in read_tsv(out / "phase-ties.tsv"):
            u, v = m["ID_A"], m["ID_B"]
            require((u, v) not in ties and symmetric(u, v), "Incorrect symmetry claim")
            ties.update(((u, v), (v, u)))
    opposite = 0
    rows = struct.Struct(f"<{n}d")
    with reports[0].open("rb") as actual, reports[1].open("rb") as expected:
        for i in range(n):
            a = rows.unpack(actual.read(rows.size))
            b = rows.unpack(expected.read(rows.size))
            for j, (x, y) in enumerate(zip(a, b)):
                if math.isnan(x) and math.isnan(y):
                    undefined += 1
                    continue
                error = abs(x-y)
                if stat == "r" and (ids[i], ids[j]) in ties:
                    require(x < 0, "Expected lower root for equal-likelihood alternatives")
                    if y > 0:
                        opposite += 1
                    error = abs(abs(x)-abs(y))
                if not error <= TOLERANCE:
                    raise ValueError(f"{direct.name} {ids[i]},{ids[j]} differs: {x} vs {y}")
                negative += x < 0
                largest = max(largest, error)
    require(undefined < n*n, "No finite correlations")
    compare_counts(out, direct, ids)
    result = dict(cells=n*n, undefined=undefined, negative=negative, max_abs_error=largest,
                  count_rows=n, missingness_rows=n, ordered_ids=True)
    if phase == "phased":
        result.update(tied_cells=len(ties), opposite_tied_signs=opposite)
    return result


def compare_clump(work, command, direct, rows, profile, options, phase="unphased"):
    wanted = eligible(rows) if profile else rows
    fields = ["ID", "A1", "P"]
    (work / "assoc.tsv").write_bytes(table(fields + (["INFO"] if profile else []), rows))
    control = table(fields, wanted)
    (work / "control.tsv").write_bytes(control)
    out = work / "clump"
    native = ["--profile", "p107"] if profile else options
    mode = "unphased" if phase == "unphased" else "haplotype"
    run([*command, "--operation", "clump", "--ld-mode", mode, "--association", "assoc.tsv",
         *native, "--out", out], work)
    require((out / "candidates.tsv").read_bytes() == control, "Candidate selection, order or tokens differ")
    flags = ["--clump-unphased"] if phase == "unphased" else []
    run([*direct, "--clump", "control.tsv", *flags, *options, "--out", "original"], work)
    observed = read_tsv(out / "result.clumps")
    expected = read_tsv(work / "original.clumps")
    require(len(observed) == len(expected) > 0, f"{work.name} index count differs")
    for row, ref in zip(observed, expected):
        require(row.keys() == ref.keys(), "Clump column mismatch")
        for key, value in ref.items():
            if key == "P":
                # Permit only display rounding, preserving tiny probabilities and exact zero.
                match = abs(Decimal(row[key])-Decimal(value)) <= Decimal("5.01e-6") * Decimal(value)
            else:
                match = row[key] == value
            require(match, f"{work.name} {ref['ID']} {key} differs: {row[key]} vs {value}")
    ledger = read_tsv(out / "clump-members.tsv")
    grouped = {r["ID"]: [] for r in expected}
    require(len(set(m["ID"] for m in ledger)) == len(ledger), "Repeated clump member")
    require(set(m["ID"] for m in ledger).isdisjoint(grouped), "Lead claimed as member")
    p = {r[0]: Decimal(r[2]) for r in wanted}
    if (work / f"direct-r2-ref.{phase}.vcor2.bin").exists():
        binary = work / f"direct-r2-ref.{phase}.vcor2.bin"
        ids = Path(str(binary)+".vars").read_text().splitlines()
        index = {v: i for i, v in enumerate(ids)}
        values = binary.read_bytes()
        for m in ledger:
            cell = index[m["INDEX"]] * len(ids) + index[m["ID"]]
            control_r2 = struct.unpack_from("<d", values, 8 * cell)[0]
            require(abs(float(m["R2"])-control_r2) <= TOLERANCE, "Member r2 differs from direct LD")
    for m in ledger:
        require(Decimal(m["P"]) == p[m["ID"]] and int(m["N_PAIR"]) >= 2, "Invalid membership")
        grouped[m["INDEX"]].append(m)
    for row in expected:
        members = grouped[row["ID"]]
        sp2 = ",".join(m["ID"] for m in members if m["IN_SP2"] == "true") or "."
        require(sp2 == row["SP2"] and len(members) == int(row["TOTAL"]), "Member report differs")
    return dict(associations=len(rows), candidates=len(wanted), indices=len(expected),
                secondary=sum(int(r["TOTAL"]) for r in expected), all_columns=True, ledger_rows=len(ledger),
                leads=[r["ID"] for r in expected])


def boundary(work, java, base):
    work.mkdir()
    # In panel order, tied leads, an r² tie, reporting and histogram boundaries,
    # then markers just inside and exactly on the window edge.
    entries = [(100, "1e-6"), (101, "1e-6"), (102, "1e-5"), (103, "0.01"), (104, "0.05"),
               (105, "0.001"), (106, "0.0001"), (1099, "0.2"), (1100, "0.2")]
    rows = []
    with (work / "edge.vcf").open("x", encoding="ascii", newline="\n") as f:
        print("##fileformat=VCFv4.2", file=f)
        print('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Synthetic dosage">', file=f)
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
              *(f"s{i}" for i in range(60)), sep="\t", file=f)
        for j, (pos, p) in enumerate(entries):
            x = [0, 1, 1, 2, 1, 1] if j == 2 else [1, 1, 0, 2, 1, 1]
            print(1, pos, f"e{j}", "A", "G", ".", "PASS", ".", "DS", *(10*x), sep="\t", file=f)
            rows.append((f"e{j}", "G", p))
    run([*base, "--vcf", "edge.vcf", "dosage=DS", "--make-pgen", "--out", "panel"], work)
    return compare_clump(work, [*java, "--vcf", "edge.vcf", "--dosage", "DS"],
                         [*base, "--pfile", "panel"], rows[::-1], False,
                         ["--clump-r2", "0.25", "--clump-kb", "1", "--clump-p1", "1e-5", "--clump-p2", "0.01"])


def verify(work, java, plink, source):
    base = [plink, "--threads", "1", "--memory", "768"]
    rows = associations(source)
    require(len(eligible(rows)) == 295, "Unexpected synthetic eligibility controls")
    # Remove phase before exporting a diploid unphased layout-2 BGEN.
    with gzip.open(source, "rt", encoding="ascii") as f:
        unphased = "".join(line if line.startswith("#") else line.replace("|", "/") for line in f)
    (work / "unphased.vcf").write_bytes(unphased.encode("ascii"))
    run([*base, "--vcf", "unphased.vcf", "dosage=DS", "--export", "bgen-1.2", "bits=16",
         "id-paste=iid", "--out", "export"], work)
    # This second panel also exercises fallback GT, missing calls and all-missing markers.
    fixture(work)
    cases = {}
    for name in ("DS", "GP", "ref-first", "ref-last", "missing-GP"):
        folder = work / name
        folder.mkdir()
        if name.startswith("ref-"):
            panel = ["--bgen", work / "export.bgen", "--ref-mode", name]
            original = ["--bgen", work / "export.bgen", name]
            if name == "ref-first":
                panel.extend(["--sample", work / "export.sample"])
                original.extend(["--sample", work / "export.sample"])
        else:
            vcf = work / "GP.vcf" if name == "missing-GP" else source
            field = "DS" if name == "DS" else "GP"
            panel = ["--vcf", vcf, "--dosage", field]
            original = ["--vcf", vcf, "dosage=DS" if field == "DS" else "dosage=GP-force"]
        run([*base, *original, "--autosome", "--make-pgen", "--out", "imported"], folder)
        ids = [line.split("\t")[2] for line in (folder / "imported.pvar").read_text().splitlines()
               if not line.startswith("#")]
        require(len(ids) == len(set(ids)) == (20 if name == "missing-GP" else 300), "Unexpected marker set")
        direct = [*base, "--pfile", "imported"]
        command = [*java, *panel]
        matrices = {}
        for stat in ("r", "r2"):
            for order in ("ref", "major"):
                key = stat+"-"+order
                out = folder / key
                control = folder / ("direct-"+key)
                run([*command, "--operation", "ld", "--stat", stat, "--allele-order", order, "--out", out], folder)
                ref = ["ref-based"] if order == "ref" else []
                run([*direct, "--"+stat+"-unphased", "square", "bin", *ref, "--freq", "counts",
                     "--missing", "variant-only", "vcols=chrom,pos,nmissdosage,nmiss,nobs", "--out", control],
                    folder)
                matrices[key] = compare_ld(out, control, stat, ids)
        cases[name] = dict(variants=len(ids), matrices=matrices)
        if name != "missing-GP":
            cases[name]["p107"] = compare_clump(folder, command, direct, rows, True, P107)
        else:
            require(all(m["undefined"] > 0 for m in matrices.values()), "Missingness control ineffective")
            # Use a second chromosome, partially overlapping calls and two fully missing sites.
            mixed = [(v, "A", str((i % 7 + 1)*1e-7)) for i, v in enumerate(ids)]
            cases[name]["standard"] = compare_clump(folder, command, direct, mixed[::-1], False,
                                                     ["--clump-r2", "0.1", "--clump-kb", "1"])
    results = [m for case in cases.values() for m in case["matrices"].values()]
    return dict(status="PASS", fixture="synthetic", cases=cases, tolerance=TOLERANCE,
                standard_boundary=boundary(work / "boundary", java, base),
                matrices=len(results), matrix_cells=sum(m["cells"] for m in results),
                undefined=sum(m["undefined"] for m in results),
                max_abs_error=max(m["max_abs_error"] for m in results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "home", "work", "out"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    require(not args.out.exists(), "Choose a new report path")
    java, jar, home = (p.resolve(strict=True) for p in (args.java, args.jar, args.home))
    plink = home / "plink2/plink2.exe"
    lock = json.loads((REPO / "tools/literature/plink-runtime-lock.json").read_text())
    expected = lock["archives"]["plink2"]["members"]["plink2.exe"]
    source = REPO / VCF
    require(sha(plink) == expected and sha(source) == VCF_SHA256, "Expected pinned PLINK 2 and Beagle fixture")
    baseline = sha(jar)
    work = args.work.resolve()
    work.mkdir()
    command = [java, "-jar", jar, "plink-tools", "--task", "dosage", "--engine", "native",
               "--no-config", "--no-log"]
    report = verify(work, command, plink, source)
    require(sha(plink) == expected and sha(jar) == baseline and sha(source) == VCF_SHA256,
            "Validation input changed")
    report.update(plink_sha256=expected, vcf_sha256=VCF_SHA256,
                  plink_version=lock["engines"]["plink2"]["version_stdout"])
    with args.out.open("x", encoding="utf8", newline="\n") as out:
        json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
