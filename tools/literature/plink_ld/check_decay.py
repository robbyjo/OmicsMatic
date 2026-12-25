#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the packaged PLINK LD-decay command on the public BridgePRS example and edge cases."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET
import zipfile
from check_bridge import ARCHIVE, prepare, require, sha

PLINK = "efc55270aba7216e4fcebdf781ee04e9fa556c2fe5be1f71c836ba73930a6b6b"
HEADER = "panel\tbfile\tkeep\textract\n"
POP = ("afr", "eur")
WINDOW = 70000


def run(folder, command, code=0):
    command = [str(x) for x in command]
    result = subprocess.run(command, capture_output=True, cwd=folder, timeout=360)
    if result.returncode != code:
        raise RuntimeError(f"Expected exit {code}, got {result.returncode} from {command[0]}"
                           f"\n{result.stderr[-1400:]!r}\n{result.stdout[-520:]!r}")


def rows(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def decode(folder, pop, n):
    # Use Python integers as 3000-sample masks: keep the two BED bits
    # per person and count only the low bit after logical operations.
    fam = [tuple(r.split()[:2]) for r in (folder/"all.fam").read_text().splitlines()]
    keep = {tuple(r.split()) for r in (folder/(pop+".keep")).read_text().splitlines()}
    chosen = sum(1 << (2*i) for i, key in enumerate(fam) if key in keep)
    require(chosen.bit_count() == 1000, "Sample selection")
    result = []
    with (folder/"all.bed").open("rb") as stream:
        require(stream.read(3) == b"\x6c\x1b\x01", "BED header")
        for _ in range(n):
            packed = int.from_bytes(stream.read(750), "little")
            lo, hi = packed & chosen, (packed >> 1) & chosen
            # BED codes 00,10,11 denote 0,1,2 copies of A2.
            result.append((chosen & ~(lo & ~hi), hi & ~lo, hi & lo))
        require(not stream.read(1), "Unexpected trailing BED rows")
    return result


def exact_pair(a, b):
    calls = a[0] & b[0]
    n = calls.bit_count()
    if n < 2:
        return "insufficient", n
    x, y = (a[1] & calls).bit_count(), (b[1] & calls).bit_count()
    xx, yy = (a[2] & calls).bit_count(), (b[2] & calls).bit_count()
    sx, sy = x + 2*xx, y + 2*yy
    denom = (n*(x+4*xx) - sx*sx) * (n*(y+4*yy) - sy*sy)
    if not denom:
        return "constant", n
    cross = sum(i*j*(a[i] & b[j]).bit_count() for i in (1, 2) for j in (1, 2))
    return (cross*n-sx*sy)**2 / denom, n


def control(folder, pop, markers, plink, rank):
    key = f"{pop}-{rank}"
    run(folder, [plink, "--bfile", "all", "--keep", pop+".keep", "--memory", 256, "--threads", 1,
                 "--keep-allele-order", "--r2", "--ld-window", rank, "--ld-window-kb", 70,
                 "--ld-window-r2", 0, "--out", key])
    calls = decode(folder, pop, len(markers))
    pairs = []
    with (folder/(key+".ld")).open() as source:
        require(source.readline().split() == "CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2".split(), "PLINK header")
        for i, (ca, a, name_a, *_) in enumerate(markers):
            for j in range(i+1, min(i+rank, len(markers))):
                cb, b, name_b, *_ = markers[j]
                delta = int(b)-int(a)
                if cb != ca or delta > WINDOW:
                    break
                result, n = exact_pair(calls[i], calls[j])
                pairs.append((delta, result, n))
                if isinstance(result, str):
                    continue
                line = source.readline().split()
                require(line[:6] == [ca, a, name_a, cb, b, name_b], f"PLINK pair {name_a} {name_b}")
                require(math.isclose(result, float(line[6]), rel_tol=5.01e-6, abs_tol=1e-15),
                        f"PLINK displayed r2 differs for {name_a} {name_b}")
        require(not source.read().strip(), "Unexpected extra PLINK pairs")
    return pairs


def compare(folder, control_pairs, width, left):
    data = rows(folder/"decay.tsv")
    audit = rows(folder/"panels.tsv")
    report, used = {}, 0
    svg = ET.parse(folder/"decay.svg").getroot()
    groups = {g.get("data-panel"): g for g in svg.findall('{*}g[@class="series"]')}
    require(list(groups) == [s.upper() for s in POP] == [s["PANEL"] for s in audit], "Panel order")
    for p, pop in enumerate(POP):
        series = [r for r in data if r["PANEL"] == pop.upper()]
        require(len(series) == math.ceil(WINDOW/width), "Unexpected bin count")
        used += len(series)
        grouped = [[] for _ in series]
        for gap, r2, n in control_pairs[pop]:
            if gap > 0:
                index = min((gap if left else gap-1)//width, len(grouped)-1)
                grouped[index].append((r2, n))
        peak = 0.
        means = []
        count = defined = zero = 0
        for i, (row, values) in enumerate(zip(series, grouped)):
            lo = max(1, i*width + (0 if left else 1))
            hi = WINDOW if i+1 == len(grouped) else (i+1)*width - int(left)
            nums = [x for x, _ in values if not isinstance(x, str)]
            ns = [n for x, n in values if not isinstance(x, str)]
            expected = dict(BIN=i+1, START_BP=lo, END_BP=hi, PAIRS=len(values), DEFINED=len(nums),
                            ZERO_R2=nums.count(0), UNDEFINED=len(values)-len(nums),
                            CONSTANT=sum(x == "constant" for x, _ in values),
                            INSUFFICIENT=sum(x == "insufficient" for x, _ in values),
                            MIN_N=min(ns, default="NA"), MAX_N=max(ns, default="NA"))
            require(all(str(v) == row[k] for k, v in expected.items()), f"Incorrect counts {pop} bin {i+1}")
            count += len(values)
            defined += len(nums)
            zero += nums.count(0)
            require(math.isclose(float(row["SUM_R2"]), math.fsum(nums), rel_tol=1e-14), "Incorrect sum")
            if nums:
                error = abs(math.fsum(nums)/len(nums) - float(row["MEAN_R2"]))
                require(error < 2e-15, "Incorrect mean")
                peak = max(peak, error)
                means.append(float(row["MEAN_R2"]))
            else:
                require(row["MEAN_R2"] == "NA", "Missing bin became an estimate")
        require([int(audit[p][k]) for k in ("FOUNDERS", "MARKERS", "PAIRS", "DEFINED", "UNDEFINED")] ==
                [1000, 19734, count, defined, count-defined], "Incorrect panel summary")
        points = [float(dot.findtext("{*}title").split()[-1]) for dot in groups[pop.upper()].findall("{*}circle")]
        require(points == means, "SVG value or missing bin mismatch")
        report[pop] = dict(pairs=count, defined=defined, undefined=count-defined, zero=zero, bins=len(series),
                           plotted=len(points), max_abs_error=peak)
    require(used == len(data), "Unexpected panel")
    return report


def verify(folder, java, jar, plink, archive):
    require(sha(plink) == PLINK and sha(archive) == ARCHIVE, "Expected locked PLINK and BridgePRS 0.1")
    digest = sha(jar)
    with zipfile.ZipFile(archive) as z:
        markers = prepare(z, folder)
    body = "".join(f"{pop.upper()}\tall\t{pop}.keep\tNA\n" for pop in POP)
    (folder/"panels.tsv").write_bytes((HEADER+body).encode())
    core = [java, "-jar", jar, "plink-tools", "--task", "ld", "--format", "decay", "--no-log",
            "--no-config", "--ld-window-kb", 70]
    command = [*core, "--decay-panels", "panels.tsv"]
    controls = {}
    for rank in (99999, 10):
        controls[rank] = {pop: control(folder, pop, markers, plink, rank) for pop in POP}
    cases, outputs = {}, {}
    for label, width, left, rank in [("figure", 1000, False, 99999), ("methods", 70000, False, 99999),
                                    ("rank10", 1000, False, 10), ("left", 1000, True, 99999),
                                    ("uneven", 3200, False, 99999)]:
        run(folder, [*command, "--bin-bp", width, "--out", label,
                     *(["--bin-rule", "left"] if left else []),
                     *(["--ld-window", rank] if rank == 10 else [])])
        cases[label] = compare(folder/label, controls[rank], width, left)
        for name in ["decay.tsv", "panels.tsv", "decay.svg"]:
            outputs[label+"/"+name] = sha(folder/label/name)
    require(all(cases["figure"][pop]["pairs"] >= cases["rank10"][pop]["pairs"] for pop in POP),
            "Unexpected rank effects")
    for label, code, args in [("bad", 2, ["--bfile", "all", "--ld-window-r2", ".2"]),
                              ("absent", 3, ["--bfile", "absent"])]:
        run(folder, [*core, "--bin-bp", 1000, *args, "--out", label], code)
        path = folder / label
        require(("FAIL2" if code == 2 else "SKIP3") in (path/"WARNINGS.md").read_text() and
                not list(path.glob("*.tsv")) and not (path/"decay.svg").exists(), "Partial results on failure")
    require(sha(jar) == digest and sha(plink) == PLINK and sha(archive) == ARCHIVE, "Changed validation inputs")
    return dict(status="PASS", population_source="BridgePRS 0.1 public example only", cases=cases,
                outputs=outputs, plink_sha256=PLINK, archive_sha256=ARCHIVE, invalid_cutoff_exit=2,
                missing_input_exit=3, max_abs_error=max(r["max_abs_error"] for x in cases.values() for r in x.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "plink", "archive", "work", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Choose a new report path")
    work = args.work.resolve()
    work.mkdir()
    report = verify(work, *(p.resolve(strict=True) for p in (args.java, args.jar, args.plink, args.archive)))
    with args.out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
