#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare dosage hard calls to pinned PLINK 2 and replay synthetic COJO offline."""
import argparse
from decimal import Decimal
import json
from pathlib import Path

from check_glm import require, run, sha
from cojo_roundtrip import check_cojo

SCALE = 16384
UNITS = (0, 1, 1638, 1639, 3276, 3277, 8191, 8192, 8193, 14745, 14746,
         16384, 18022, 18023, 24576, 31129, 31130, 32767, 32768)
IDS = [f"person_{i:02d}" for i in range(len(UNITS))]
KEEP = IDS[1::3]
MARKERS = ["edge", "fallback", "missing", "discordant"]


def fixture(work):
    # Exact binary fractions around the default and custom thresholds. GP
    # gives the same expectation even without heterozygote probability.
    for field in ("DS", "GP"):
        with (work / (field + ".vcf")).open("x", encoding="ascii", newline="\n") as vcf:
            print("##fileformat=VCFv4.2", file=vcf)
            print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=vcf)
            print('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">', file=vcf)
            if field == "GP":
                print('##FORMAT=<ID=GP,Number=G,Type=Float,Description="Probabilities">', file=vcf)
            print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT", *IDS, sep="\t", file=vcf)
            values = []
            for units in UNITS:
                d = units / SCALE
                values.append(str(d) if field == "DS" else f"{1-d/2},0,{d/2}")
            print(1, 10, "edge", "A", "G", ".", "PASS", ".", field, *values, sep="\t", file=vcf)
            gt = ["0/0", "0/1", "1/1", "./."]
            print(1, 20, "fallback", "T", "C", ".", "PASS", ".", "GT:"+field,
                  *(gt[i % 4]+":." for i in range(len(IDS))), sep="\t", file=vcf)
            print(1, 30, "missing", "G", "A", ".", "PASS", ".", "GT:"+field,
                  *(["./.:."] * len(IDS)), sep="\t", file=vcf)
            # GT, and DS when present alongside GP, disagree with the chosen dosage.
            cells = []
            for u, value in zip(UNITS, values):
                call, copies = ("1/1", "2") if u <= SCALE else ("0/0", "0")
                cells.append(call + ":" + (copies + ":" if field == "GP" else "") + value)
            print(2, 10, "discordant", "C", "T", ".", "PASS", ".",
                  "GT:DS:GP" if field == "GP" else "GT:DS", *cells, sep="\t", file=vcf)
    # Reversed selection file. Both outputs must retain source order.
    (work / "keep.txt").write_bytes("".join(i + "\n" for i in reversed(KEEP)).encode("ascii"))


def tokens(path):
    return [line.split() for line in path.read_text(encoding="ascii").splitlines()]


def compare(folder, field, threshold, subset):
    name = folder.name
    panel = folder / "java/panel"
    reference = folder / "original"
    status = json.loads((folder / "java/analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == 0, f"{name}: Java did not complete")
    expected_ids = KEEP if subset else IDS
    bim = tokens(panel.with_suffix(".bim"))
    require(bim == tokens(reference.with_suffix(".bim")) and [r[1] for r in bim] == MARKERS,
            f"{name}: BIM mismatch (check marker order and alleles)")
    fam = [r[:2] for r in tokens(panel.with_suffix(".fam"))]
    require(fam == [r[:2] for r in tokens(reference.with_suffix(".fam"))]
            and [r[1] for r in fam] == expected_ids, f"{name}: FAM ID or sample order mismatch")
    n = len(fam)
    width = (n + 3) // 4
    bed = panel.with_suffix(".bed").read_bytes()
    direct = reference.with_suffix(".bed").read_bytes()
    require(bed[:3] == b"\x6c\x1b\x01" and len(bed) == len(direct) == 3 + width * len(bim),
            f"{name}: invalid BED dimensions or mode")
    if bed != direct:
        k = next(i for i in range(len(bed)) if bed[i] != direct[i])
        raise ValueError(f"{name}: BED byte {k} differs, Java {bed[k]:02x}, PLINK {direct[k]:02x}")
    calls = ["".join("2.10"[(bed[3 + j*width + i//4] >> (2*(i % 4))) & 3] for i in range(n))
             for j in range(len(bim))]
    require(calls[2] == "." * n, f"{name}: all-missing marker changed")
    if field in ("DS", "GP"):
        limit = int(Decimal(threshold or "0.1") * SCALE)
        indices = [IDS.index(i) for i in expected_ids]
        expected = "".join(str(round(UNITS[i]/SCALE)) if min(UNITS[i] % SCALE, SCALE - UNITS[i] % SCALE)
                           <= limit else "." for i in indices)
        fallback = "".join("012."[i % 4] for i in indices)
        require(calls == [expected, fallback, "." * n, expected],
                f"{name}: boundary or fallback control failed, observed {calls}")
    missing = sum(row.count(".") for row in calls)
    return dict(samples=n, variants=len(bim), cells=n*len(bim), missing=missing,
                threshold=threshold or "default", source=field, subset=subset,
                bed_bytes_identical=True, bim_tokens_identical=True, fam_ids_identical=True,
                output_sha256={ext: sha(panel.with_suffix("."+ext)) for ext in ("bed", "bim", "fam")})


def sweep(root, java, jar, plink):
    """Cover all 32769 dosage units three times, including a partial final BED byte."""
    root.mkdir()
    count, markers = 257, 383
    ids = [f"p{i:04d}" for i in range(count)]
    with (root / "sweep.vcf").open("x", encoding="ascii", newline="\n") as v:
        print("##fileformat=VCFv4.2", file=v)
        print('##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">', file=v)
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT", *ids, sep="\t", file=v)
        for j in range(markers):
            units = [((j*count + i)*1009) % (2*SCALE+1) for i in range(count)]
            print(1 + j//128, j+1, f"s{j}", "T", "A", ".", "PASS", ".", "DS",
                  *(u/SCALE for u in units), sep="\t", file=v)
    base = [plink, "--threads", "1", "--memory", "768"]
    vcf = ["--vcf", "sweep.vcf", "dosage=DS"]
    cases = {}
    for bits in (0, 8, 16):
        name = f"bgen{bits}" if bits else "ds"
        if bits:
            run([*base, *vcf, "--export", "bgen-1.2", "bits="+str(bits), "id-paste=iid",
                 "--out", name], root)
            original = ["--bgen", name+".bgen", "ref-last", "--sample", name+".sample"]
            native = ["--bgen", name+".bgen", "--ref-mode", "ref-last", "--sample", name+".sample"]
        else:
            original = vcf
            native = ["--vcf", "sweep.vcf", "--dosage", "DS"]
        ref = name+"-original"
        run([*base, *original, "--make-bed", "--out", ref], root)
        run([java, "-jar", jar, "plink-tools", "--task", "make-bed", *native,
             "--genome-build", "GRCh37", "--out", name], root)
        panel = root / name / "panel"
        bed = panel.with_suffix(".bed")
        require(bed.stat().st_size == 3 + ((count+3)//4)*markers
                and bed.read_bytes() == (root / (ref+".bed")).read_bytes(), name+" sweep BED mismatch")
        bim = tokens(panel.with_suffix(".bim"))
        require(len(bim) == markers and bim == tokens(root / (ref+".bim"))
                and all(row[4:] == ["A", "T"] for row in bim), name+" sweep BIM mismatch")
        fam = [r[:2] for r in tokens(panel.with_suffix(".fam"))]
        require(fam == [r[:2] for r in tokens(root / (ref+".fam"))]
                and [r[1] for r in fam] == ids, name+" sweep FAM mismatch")
        cases[name] = dict(samples=count, variants=markers, cells=count*markers,
                           bed_sha256=sha(bed), bed_bytes_identical=True,
                           bim_tokens_identical=True, fam_ids_identical=True)
    return cases


def verify(work, java, jar, plink):
    fixture(work)
    base = [plink, "--threads", "1", "--memory", "768"]
    run([*base, "--vcf", "DS.vcf", "dosage=DS", "--export", "bgen-1.2", "bits=16",
         "id-paste=iid", "--out", "export"], work)
    cases = {}
    for field in ("DS", "GP", "ref-first", "ref-last"):
        if field in ("DS", "GP"):
            vcf = work / (field + ".vcf")
            original = ["--vcf", vcf, "dosage=DS" if field == "DS" else "dosage=GP-force"]
            native = ["--vcf", vcf, "--dosage", field]
        else:
            bgen = work / "export.bgen"
            original = ["--bgen", bgen, field]
            native = ["--bgen", bgen, "--ref-mode", field]
            if field == "ref-first":
                for args in (original, native):
                    args.extend(["--sample", work / "export.sample"])
        for threshold in (None, "0", "0.2", "0.49999", "keep"):
            subset = threshold == "keep"
            if subset and field != "DS":
                continue
            folder = work / (field + "-" + (threshold or "default"))
            folder.mkdir()
            options = []
            if subset:
                threshold = None
                options = ["--keep", work / "keep.txt"]
            elif threshold:
                options = ["--hard-call-threshold", threshold]
            run([*base, *original, *options, "--autosome", "--make-bed", "--out", "original"], folder)
            run([java, "-jar", jar, "plink-tools", "--task", "make-bed", *native, *options,
                 "--genome-build", "GRCh37", "--out", "java"], folder)
            cases[folder.name] = compare(folder, field, threshold, subset)
    cases.update(sweep(work / "sweep", java, jar, plink))
    cojo = work / "cojo"
    cojo.mkdir()
    return dict(status="PASS", synthetic=True, plink_sha256=sha(plink), cases=cases,
                comparisons=len(cases), cells=sum(case["cells"] for case in cases.values()),
                cojo=check_cojo(cojo, java, jar, plink))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "plink", "out"):
        parser.add_argument("--" + option, required=True, type=Path)
    args = parser.parse_args()
    java, jar, plink = (p.resolve(strict=True) for p in (args.java, args.jar, args.plink))
    lock = Path(__file__).resolve().parents[1] / "plink-runtime-lock.json"
    expected = json.loads(lock.read_text(encoding="utf-8"))["archives"]["plink2"]["members"]["plink2.exe"]
    require(sha(plink) == expected, "Use the PLINK 2 executable from plink-runtime-lock.json")
    work = args.out.resolve()
    work.mkdir(parents=True, exist_ok=False)
    result = verify(work, java, jar, plink)
    (work / "checks.json").write_bytes((json.dumps(result, sort_keys=True, indent=2) + "\n").encode("utf-8"))
    print(f"PASS: {result['comparisons']} PLINK comparisons, {result['cells']} genotype cells and COJO")


if __name__ == "__main__":
    main()
