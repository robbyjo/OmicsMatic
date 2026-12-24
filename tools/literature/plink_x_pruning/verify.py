#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline R051 pruning comparison with pinned PLINK 1.9. All genotypes are synthetic."""
import argparse
from collections import Counter
import csv
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
import sys


LOCK = Path(__file__).resolve().parents[1] / "plink-runtime-lock.json"
PLINK_SHA = "efc55270aba7216e4fcebdf781ee04e9fa556c2fe5be1f71c836ba73930a6b6b"
BOUNDS = {"GRCh37": (2699520, 154931044), "GRCh38": (2781479, 155701383)}
COLUMNS = "SNP CHR BP called maf decision conflict_with paired_calls r2 region founders".split()


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


@dataclass(frozen=True)
class Marker:
    name: str
    chrom: int
    bp: int
    region: str
    calls: tuple


def simulate(build, dense):
    # Sex codes 2 and 1 are explicit founders. The last two groups are
    # founders of unknown sex and children with both parents in the FAM.
    females, males = (73, 58) if dense else (24, 20)
    n = females + males
    samples = [(2 if i < females else 1, "0", "0") for i in range(n)]
    samples += [(0, "0", "0")] * 13 + [(1 + i % 2, f"I{females}", "I0") for i in range(17)]
    rng = random.Random(31054 + int(dense) + 2 * int(build == "GRCh38"))
    last, first = BOUNDS[build]
    markers = []

    def add(chrom, pos, region, calls):
        # The omitted samples have systematically different calls. A mask
        # error changes counts even when an LD decision happens to agree.
        values = list(calls)
        if region == "X_NONPAR":
            values[females:] = [2 * (len(markers) % 2)] * males
        values += [2 * (len(markers) % 2)] * 13 + [2 * ((len(markers) + 1) % 2)] * 17
        check(len(values) == len(samples), "Bad simulated sample axis")
        markers.append(Marker(f"v{len(markers):04d}", chrom, pos, region, tuple(values)))

    def block(chrom, positions, region):
        previous = []
        for i, bp in enumerate(positions):
            if i == 0:
                # The first markers of the two PARs are identical. A sample
                # keep-list selecting even indices makes each invariant.
                v = [2 * (j % 2) for j in range(n)]
            elif i == 1:
                v = [2 - x for x in previous[0]]  # perfect LD, same MAF
            elif i in (2, 3, 4):
                v = [{2: None, 3: 0, 4: 1}[i]] * n
            elif i in (49, 50, 51, 55):
                v = previous[{49: 0, 50: 5, 51: 45, 55: 5}[i]].copy()
            elif i % 7 in (0, 1):
                v = previous[-1].copy()
                if i % 7 == 1:
                    v[i % n] = None
            else:
                freq = rng.choice((0.07, 0.21, 0.45, 0.68, 0.83))
                v = [None if rng.random() < 0.12 else
                     int(rng.random() < freq) + int(rng.random() < freq) for _ in range(n)]
            previous.append(v)
            add(chrom, bp, region, v)

    k = 119 if dense else 9
    block(1, range(1, k + 1), "AUTOSOME")
    if not dense:
        # Nested carriers give r-squared exactly 0.1 on 44 founders. The next
        # chromosome has variable marginal genotypes but zero paired calls.
        for i, count in enumerate((22, 4)):
            add(2, 100 + i, "AUTOSOME", [2] * count + [0] * (n - count))
        for i in range(2):
            add(3, 200 + i, "AUTOSOME", [2 * (j % 2) if (j < 22) == bool(i) else None for j in range(n)])
    # Assign regions by construction, including both bases at each transition.
    block(23, range(last - k + 1, last + 1), "PAR1")
    left = k // 2
    block(23, [*range(last + 1, last + left + 1), *range(first - k + left, first)], "X_NONPAR")
    block(23, range(first, first + k), "PAR2")
    return samples, markers


def write_panel(folder, samples, markers, indices, reference=False):
    fam = []
    for i in indices:
        sex, father, mother = samples[i]
        fam.append(f"F I{i} {father} {mother} {sex} -9\n")
    (folder / "panel.fam").write_bytes("".join(fam).encode())
    bim = []
    bed = bytearray(b"\x6c\x1b\x01")
    for m in markers:
        # X is unsplit in the candidate panel. In the reference runs label
        # diploid PAR markers XY (25), retaining X (23) only in female samples.
        chrom = 25 if reference and m.region in ("PAR1", "PAR2") else m.chrom
        bim.append(f"{chrom} {m.name} 0 {m.bp} A G\n")
        packed = bytearray((len(indices) + 3) // 4)
        for j, i in enumerate(indices):
            packed[j // 4] |= {0: 3, 1: 2, 2: 0, None: 1}[m.calls[i]] << (2 * (j % 4))
        bed.extend(packed)
    (folder / "panel.bim").write_bytes("".join(bim).encode())
    (folder / "panel.bed").write_bytes(bed)


def invoke(folder, command):
    with (folder / "console.log").open("wb") as log:
        status = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT, timeout=180).returncode
    if status == 3:
        raise FileNotFoundError(f"Missing analysis prerequisite. Inspect {folder / 'console.log'}")
    check(status == 0, f"Exit {status}. Inspect {folder / 'console.log'}")


def partition(folder):
    for name in ("prune.in", "prune.out", "decisions.tsv"):
        check((folder / name).is_file(), f"Missing native output {name}")
    return {suffix: (folder / ("prune." + suffix)).read_text().splitlines() for suffix in ("in", "out")}


def group(m, joined):
    return "XY" if joined and m.region in ("PAR1", "PAR2") else m.region


def original(plink, folder, samples, selected, masks, joined):
    decisions = {}
    groups = dict.fromkeys(group(m, joined) for m in selected)
    for key in groups:
        panel = folder / key
        panel.mkdir()
        markers = [m for m in selected if group(m, joined) == key]
        write_panel(panel, samples, markers, masks[markers[0].region], reference=True)
        invoke(panel, [plink, "--bfile", "panel", "--keep-allele-order", "--allow-no-sex",
                       "--memory", "640", "--threads", "1", "--indep-pairwise", "50", "5", "0.1",
                       "--out", "original"])
        sets = {}
        for suffix in ("in", "out"):
            filename = panel / ("original.prune." + suffix)
            check(filename.is_file(), f"{key} missing PLINK list {suffix}")
            ids = filename.read_text().splitlines()
            sets[suffix] = set(ids)
            check(ids == [m.name for m in markers if m.name in sets[suffix]], f"{key} source order")
            decisions.update(dict.fromkeys(ids, suffix))
        check(sets["in"].isdisjoint(sets["out"]) and
              sets["in"] | sets["out"] == {m.name for m in markers}, f"{key} incomplete PLINK partition")
    # The joined XY run skips the X non-PAR interval. Restore source BIM
    # order before comparing the two complete lists.
    return {s: [m.name for m in selected if decisions[m.name] == s] for s in ("in", "out")}


def audit(folder, markers, masks, joined, retained):
    lookup = {m.name: m for m in markers}
    offsets, next_offset = {}, Counter()
    for m in markers:
        key = (m.chrom, group(m, joined))
        offsets[m.name] = next_offset[key]
        next_offset[key] += 1
    with (folder / "decisions.tsv").open(encoding="utf-8", newline="") as handle:
        table = csv.DictReader(handle, delimiter="\t")
        check(table.fieldnames == COLUMNS, "Unexpected decision columns")
        rows = list(table)
    check([r["SNP"] for r in rows] == list(lookup), "Missing or unordered decision rows")
    counts = Counter()
    for m, row in zip(markers, rows):
        mask = masks[m.region]
        label = f"{folder.parent.name} {m.name}"
        check(row["region"] == m.region and int(row["founders"]) == len(mask), label + " founder set")
        check(row["CHR"] in (str(m.chrom), "X" if m.chrom == 23 else str(m.chrom))
              and int(row["BP"]) == m.bp, label + " coordinate")
        called = [i for i in mask if m.calls[i] is not None]
        check(int(row["called"]) == len(called), label + " called")
        if called:
            freq = sum(m.calls[i] for i in called) / (2 * len(called))
            check(abs(float(row["maf"]) - min(freq, 1 - freq)) <= 1e-14, label + " MAF")
        else:
            check(row["maf"] == "NA", label + " unobserved frequency")
        variable = len({m.calls[i] for i in called}) > 1
        if m.name in retained:
            check(variable, label + " unexpectedly retained invariant marker")
            expected = "KEEP"
        else:
            expected = "DROP_LD" if variable else ("DROP_CONSTANT" if called else "DROP_UNOBSERVED")
        check(row["decision"] == expected, label + " " + expected)
        counts[expected] += 1
        if expected != "DROP_LD":
            check(all(row[k] == "NA" for k in ("conflict_with", "paired_calls", "r2")), label + " conflict")
            continue
        other = lookup[row["conflict_with"]]
        check(other.name != m.name and other.chrom == m.chrom and group(m, joined) == group(other, joined),
              label + " cross-region conflict")
        left, right = sorted((offsets[m.name], offsets[other.name]))
        check(right < (left // 5) * 5 + 50, label + " conflict outside all windows")
        shared = [i for i in called if other.calls[i] is not None]
        x = [m.calls[i] for i in shared]
        y = [other.calls[i] for i in shared]
        n = len(shared)
        check(n == int(row["paired_calls"]), label + " paired calls")
        xy = n * sum(a * b for a, b in zip(x, y)) - sum(x) * sum(y)
        xx = n * sum(a * a for a in x) - sum(x) ** 2
        yy = n * sum(b * b for b in y) - sum(y) ** 2
        check(xx * yy > 0 and 10 * xy ** 2 > xx * yy, label + " r2 threshold")
        check(abs(float(row["r2"]) - xy ** 2 / (xx * yy)) <= 1e-13, label + " paired r2")
    return dict(sorted(counts.items()))


def case(root, java, jar, plink, build, dense, joined, keep, extract):
    scope = "r051-joined-par" if joined else "r051"
    name = "-".join([build, "dense" if dense else "boundary", scope])
    if keep:
        name += "-keep"
    if extract:
        name += "-extract"
    folder = root / name
    folder.mkdir()
    samples, markers = simulate(build, dense)
    write_panel(folder, samples, markers, range(len(samples)))
    command = [java, f"-Djava.io.tmpdir={folder}", "-jar", jar, "plink-tools", "--task", "prune",
               "--engine", "native", "--chromosome-scope", scope, "--genome-build", build,
               "--bfile", "panel", "--out", "native", "--no-config", "--no-log"]
    indices = list(range(len(samples)))
    if keep:
        indices = [i for i in indices if i % 2 == 0]
        (folder / "keep.txt").write_bytes("".join(f"F I{i}\n" for i in reversed(indices)).encode())
        command.extend(["--keep", "keep.txt"])
    if extract:
        markers = [m for i, m in enumerate(markers) if i % 11 != 7]
        (folder / "extract.txt").write_bytes("".join(m.name + "\n" for m in reversed(markers)).encode())
        command.extend(["--extract", "extract.txt"])
    # Construct PLINK inputs independently of any mask reported by Java.
    # Both FAM parents must be absent and sex must be explicitly 1 or 2.
    eligible = [i for i in indices if samples[i] in ((2, "0", "0"), (1, "0", "0"))]
    masks = {r: eligible for r in ("AUTOSOME", "PAR1", "PAR2")}
    masks["X_NONPAR"] = [i for i in eligible if samples[i][0] == 2]
    expected = original(plink, folder, samples, markers, masks, joined)
    retained = set(expected["in"])
    if not dense and not keep:
        check(all(m.name in retained for m in markers if m.chrom in (2, 3)),
              name + " exact r2 boundary or disjoint calls")
    invoke(folder, command)
    actual = partition(folder / "native")
    for suffix in ("in", "out"):
        check(actual[suffix] == expected[suffix], name + " ordered prune." + suffix + " mismatch")
    counts = audit(folder / "native", markers, masks, joined, retained)
    return dict(name=name, build=build, scope=scope, keep=keep, extract=extract,
                plink_runs=3 if joined else 4, founders={k: len(v) for k, v in masks.items()},
                selected=len(markers), retained=len(retained), removed=len(expected["out"]),
                decisions=counts), retained


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def verify(args):
    lock = json.loads(LOCK.read_text(encoding="utf-8"))
    check(lock["archives"]["plink1"]["members"]["plink.exe"] == PLINK_SHA, "PLINK 1.9 lock changed")
    plink = args.plink.resolve()
    if not plink.is_file():
        raise FileNotFoundError("Supply --plink with the PLINK 1.9 executable from the project runtime lock.")
    check(digest(plink) == PLINK_SHA, "Wrong --plink binary. Use the pinned 27 Sep 2026 PLINK 1.9 build.")
    java = shutil.which(args.java)
    if not java or not args.jar.is_file():
        raise FileNotFoundError("Supply --java with Java 17+ and --jar with the executable project JAR.")
    java = str(Path(java).resolve())
    jar = args.jar.resolve()
    before = digest(jar)
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    version = subprocess.check_output([plink, "--version"], cwd=root, timeout=30).decode().strip()
    check(version == lock["engines"]["plink1"]["version_stdout"], "Unexpected PLINK release")
    help_text = subprocess.check_output(
        [java, "-Dstdout.encoding=UTF-8", "-jar", jar, "plink-tools", "--task", "prune", "--help"],
        cwd=root, timeout=60).decode("utf-8")
    check("r051-joined-par" in help_text and "--window-unit" in help_text,
          "Rebuild the complete JAR to refresh the native and adapter help")
    cases = []
    joined_changes, sample_changes = {}, {}
    for build in BOUNDS:
        baseline = {}
        for dense, joined, keep, extract in [
            (False, False, False, False), (False, True, False, False), (False, False, True, False),
            (True, False, False, False), (True, True, False, False),
            (True, False, False, True), (True, True, True, True),
        ]:
            result, retained = case(root, java, jar, plink, build, dense, joined, keep, extract)
            cases.append(result)
            if not dense:
                baseline[joined, keep] = retained
        joined_changes[build] = len(baseline[False, False] ^ baseline[True, False])
        sample_changes[build] = len(baseline[False, False] ^ baseline[False, True])
        check(joined_changes[build] and sample_changes[build], build + " uninformative controls")
    check(digest(plink) == PLINK_SHA and digest(jar) == before, "A comparison binary changed during the run")
    report = dict(status="PASS", packaged_help_checked=True, synthetic=True, study_reproduced=False,
                  plink_version=version, plink_sha256=PLINK_SHA, indep_pairwise=[50, 5, 0.1],
                  case_count=len(cases), plink_runs=sum(c["plink_runs"] for c in cases),
                  ordered_lists_checked=2 * len(cases), decisions_checked=sum(c["selected"] for c in cases),
                  conflicts_checked=sum(c["decisions"].get("DROP_LD", 0) for c in cases),
                  joined_changed_markers=joined_changes, sample_mask_changed_markers=sample_changes, cases=cases)
    (root / "comparison.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n",
                                          encoding="utf-8", newline="\n")
    print(f"PASS. Checked {len(cases)} synthetic panels and {report['decisions_checked']} marker decisions.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plink", type=Path, required=True)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    try:
        verify(parser.parse_args())
    except (FileNotFoundError, PermissionError) as exc:
        print(f"SKIP3. {exc} Restore access to the required files and retry with a new --out.", file=sys.stderr)
        return 3
    except (ValueError, OSError, subprocess.SubprocessError, KeyError) as exc:
        print(f"FAIL2. {exc} Inspect the comparison inputs and logs, then retry with a new --out.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
