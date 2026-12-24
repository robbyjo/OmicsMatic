#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Test multi-panel LD using the public BridgePRS example, not the R033 cohort.

Python >=3.11. Provide local paths. No installation, network or user genotype data.
The validation directory contains teaching genotypes and is disposable.
"""

import argparse
import bisect
import csv
import json
import math
from pathlib import Path
import subprocess
from zipfile import BadZipFile, ZipFile

import bridge as b

POPS = ("eur", "afr")
OPTIONS = ["--p1", "0.01", "--p2", "0.01", "--kb", "1000", "--r2", "0.01"]
SOURCES = {"bed": ("NA", "NA"), "plink1": ("old.ld", "old.ld"),
           "plink2": ("new.vcor", "new.vcor"), "mixed": ("NA", "new.vcor")}


def tsv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def reference(folder, exe1, exe2):
    b.plink(folder, exe1, "all", "freq", "--freq", "counts")
    fields = (folder / "freq.frq.counts").read_text(encoding="ascii").splitlines()
    b.require(fields[0].split() == "CHR SNP A1 A2 C1 C2 G0".split(), "Unexpected counts header")
    variable = set()
    for line in fields[1:]:
        _, snp, _, _, a, c, missing = line.split()
        b.require(int(a) + int(c) + 2 * int(missing) == 2000, "Unexpected sample count")
        if min(int(a), int(c)) > 0:
            variable.add(snp)
    for exe, flags, name in [(exe1, ["--r2", "dprime"], "old"), (exe2, ["--r2-phased"], "new")]:
        b.run(folder, exe, "--bfile", "all", "--memory", 768, "--threads", 1, "--out", name,
              *flags, "--ld-window", 99999, "--ld-window-kb", 1000, "--ld-window-r2", 0)
    return variable


def read_ld(path, eligible):
    pairs = {}
    with path.open(encoding="ascii") as f:
        header = next(f).split()
        b.require(header[6] in {"R2", "PHASED_R2"}, "Unexpected LD header")
        for line in f:
            fields = line.split()
            a, c = fields[2], fields[5]
            if a in eligible and c in eligible:
                key = tuple(sorted([a, c]))
                b.require(key not in pairs, "Duplicate reference pair")
                pairs[key] = float(fields[6])
    return pairs


def greedy(assoc, eligible, tables):
    """Independently select leads and members in BIM order using displayed PLINK LD."""
    ordered = [snp for snp in assoc if snp in eligible]
    by_pos = [(assoc[s].chrom, assoc[s].bp) for s in ordered]
    b.require(by_pos == sorted(by_pos), "Broken chromosome order")
    used, leads, members, tested = set(), [], [], {}
    for index in sorted(ordered, key=lambda s: assoc[s].p):
        chrom, bp, p = assoc[index]
        if p > .01:
            break
        if index in used:
            continue
        leads.append(index)
        used.add(index)
        lo = bisect.bisect_right(by_pos, (chrom, bp - 1_000_000))
        hi = bisect.bisect_left(by_pos, (chrom, bp + 1_000_000))
        for other in ordered[lo:hi]:
            if other in used:
                continue
            key = tuple(sorted([index, other]))
            for pop in POPS:
                value = tables[pop][key]
                b.require(0 <= value <= 1, "Undefined LD in the comparison subset")
                tested[index, other, pop] = value
            if max(tested[index, other, pop] for pop in POPS) > .01:
                used.add(other)
                members.append((index, other))
    return leads, members, tested


def clump(folder, java, jar, name, *flags):
    b.run(folder, java, "-Xmx1g", "-jar", jar, "plink-clump", "--input", "eur/assoc.tsv",
          "--snp-field", "ID", "--extract", "shared.txt", *flags, *OPTIONS, "--out", name,
          "--no-config", "--no-log")
    return folder / name


def manifest(folder, name, sources):
    path = folder / (name + ".tsv")
    with path.open("x", encoding="ascii", newline="\n") as f:
        f.write("panel\tbfile\tkeep\tpairs\n")
        for pop, source in sources:
            pairs = "NA" if source == "NA" else f"{pop}/{source}"
            f.write(f"{pop}\t{pop}/all\tNA\t{pairs}\n")
    return path


def check_single(folder, java, jar, plink, pop):
    direct = clump(folder, java, jar, pop + "-direct", "--bfile", pop + "/all",
                   "--compare-plink", plink)
    b.require((direct / "upstream.clumped").stat().st_size and not tsv(direct / "differences.tsv"),
              f"PLINK 1.9 comparison failed in {pop}")
    path = manifest(folder, pop, [(pop, "NA")])
    single = clump(folder, java, jar, pop + "-single", "--ld-panels", path)
    for filename in ["clumped.tsv", "members.tsv", "missing-index.tsv"]:
        b.require(b.sha(single / filename) == b.sha(direct / filename),
                  f"Single-panel mismatch in {pop} {filename}")
    return dict(clumps=len(tsv(single / "clumped.tsv")), members=len(tsv(single / "members.tsv")),
                plink_report_differences=0, direct_and_manifest_tables_identical=True)


def check_multi(folder, java, jar, name, sources, expected):
    leads, members, tested = expected
    path = manifest(folder, name, zip(POPS, sources))
    multi = clump(folder, java, jar, name, "--ld-panels", path)
    rows = tsv(multi / "members.tsv")
    b.require([r["SNP"] for r in tsv(multi / "clumped.tsv")] == leads, f"{name} lead order")
    b.require([(r["INDEX"], r["SNP"]) for r in rows] == members, f"{name} membership")
    evidence = tsv(multi / "ld-evidence.tsv")
    values = {(r["index_id"], r["other_id"], r["panel"]): float(r["r2"]) for r in evidence}
    b.require(values.keys() == tested.keys() and len(values) == len(evidence), f"{name} tested pairs")
    for key, value in tested.items():
        b.require(math.isclose(values[key], value, rel_tol=6e-6, abs_tol=1e-12)
                  and (values[key] > .01) == (value > .01), f"{name} LD mismatch {key}")
    for row in rows:
        best = max(values[row["INDEX"], row["SNP"], pop] for pop in POPS)
        b.require(float(row["R2"]) == best and best > .01, f"{name} member LD")
    return dict(clumped_sha256=b.sha(multi / "clumped.tsv"), members_sha256=b.sha(multi / "members.tsv"),
                evidence_sha256=b.sha(multi / "ld-evidence.tsv"), comparisons=len(values),
                ld_mismatches=0, membership_mismatches=0, lead_mismatches=0)


def validate(java, jar, plink1, plink2, archive, work):
    b.require(b.sha(archive) == b.ARCHIVE, "Restore the BridgePRS 0.1 archive from Zenodo 8385984")
    work.mkdir()
    inputs = {}
    with ZipFile(archive) as source:
        for pop in POPS:
            folder = work / pop
            folder.mkdir()
            data, counts = b.prepare(source, pop, folder, plink1)
            if pop == "eur":
                assoc = data
                eligible = set(assoc)
            polymorphic = reference(folder, plink1, plink2)
            eligible.intersection_update(polymorphic)
            inputs[pop] = dict(counts, polymorphic=len(polymorphic))
    b.require(len(eligible) == 19564, "Expected 19,564 shared polymorphic EUR association markers")
    shared = work / "shared.txt"
    shared.write_text("".join(k + "\n" for k in sorted(eligible)), encoding="ascii", newline="\n")
    singles = {p: check_single(work, java, jar, plink1, p) for p in POPS}
    oracle = {}
    for name, filename in [("plink1", "old.ld"), ("plink2", "new.vcor")]:
        tables = {p: read_ld(work / p / filename, eligible) for p in POPS}
        oracle[name] = greedy(assoc, eligible, tables)
        del tables
    leads, members, tested = oracle["plink1"]
    b.require((leads, members) == oracle["plink2"][:2], "PLINK versions disagree on membership")
    multi = {name: check_multi(work, java, jar, name, sources, oracle.get(name, oracle["plink1"]))
             for name, sources in SOURCES.items()}
    b.require(len({v["clumped_sha256"] for v in multi.values()}) == 1, "Different clumping reports")
    only = {p: sum(tested[a, c, p] > .01 and tested[a, c, q] <= .01 for a, c in members)
            for p, q in [POPS, POPS[::-1]]}
    b.require(min(only.values()) > 0, "Example must exercise both panels")
    return dict(source="https://zenodo.org/records/8385984", archive_sha256=b.ARCHIVE,
                plink1_sha256=b.sha(plink1), plink2_sha256=b.sha(plink2), jar_sha256=b.sha(jar),
                script_sha256=b.sha(Path(__file__)), bridge_sha256=b.sha(Path(b.__file__)),
                scope="Teaching data only. EUR statistics with variants polymorphic in both panels.",
                inputs=inputs, shared_variants=len(eligible), excluded_association_rows=len(assoc)-len(eligible),
                selection_sha256=b.sha(shared), options=OPTIONS, lead_count=len(leads), members=len(members),
                assigned_by_only_one_panel=only, single_panel=singles, multi_panel=multi,
                ld_tolerance=dict(relative=6e-6, absolute=1e-12))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for attr in ["java", "jar", "plink1", "plink2", "archive", "work", "out"]:
        parser.add_argument("--" + attr, required=True, type=lambda s: Path(s).resolve())
    args = vars(parser.parse_args())
    out = args.pop("out")
    if out.exists() or not out.parent.is_dir() or args["work"].exists():
        parser.error("Supply a new output file and a new work directory with existing parents")
    try:
        for name in ["java", "jar", "plink1", "plink2", "archive"]:
            if not args[name].is_file():
                raise FileNotFoundError(args[name])
        result = validate(**args)
        with out.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(result, f, indent=2)
            f.write("\n")
        print("PASS. Inspect the teaching-data comparison in", out)
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. Missing {exc}. Restore the input or executable and retry with new paths.\n")
    except (ValueError, KeyError, OSError, IndexError, BadZipFile, RuntimeError, subprocess.TimeoutExpired) as exc:
        parser.exit(2, f"FAIL2. {exc}. Check the archive, LD coverage and PLINK versions before retrying.\n")


if __name__ == "__main__":
    main()
