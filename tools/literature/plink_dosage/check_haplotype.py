#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare inferred haplotype LD and clumping with PLINK 2 b.1.2 on synthetic data."""
import argparse
import gzip
import json
from pathlib import Path
import struct

from check_clump import VCF, VCF_SHA256, associations, run
from check_glm import require, sha
from check_native_ld import P107, REPO, compare_clump, compare_ld, fixture


def strip_phase(source, out):
    # Construct a dosage-only test from the two selected fields. Do not pass
    # through phase-bearing GT, AP1 or AP2 from the original imputation example.
    with gzip.open(source, "rt", encoding="ascii") as f, out.open("x", newline="\n") as stream:
        for line in f:
            if line.startswith("#"):
                if not line.startswith("##FORMAT=") or line.startswith(("##FORMAT=<ID=DS,", "##FORMAT=<ID=GP,")):
                    stream.write(line)
                continue
            fields = line.rstrip().split("\t")
            keys = fields[8].split(":")
            columns = [keys.index(key) for key in ("DS", "GP")]
            cells = [sample.split(":") for sample in fields[9:]]
            print(*fields[:8], "DS:GP", *(":".join(cell[i] for i in columns) for cell in cells),
                  sep="\t", file=stream)


def symmetry(path, field):
    """Prove invariance to an allele flip directly from integer sufficient statistics."""
    def quantize(value, gt):
        if value == ".":
            return None if "." in gt else gt.count("1") * 16384
        if field == "GP":
            a, b, c = map(float, value.split(","))
            return int(.5 + 16384*(b + 2*c)/(a + b + c))
        return int(.5 + 16384*float(value))

    dosage = {}
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        _, _, marker, *rest = line.split("\t")
        fmt = rest[5].split(":")
        pos = fmt.index(field)
        dosage[marker] = [quantize(s.split(":")[pos], s.split(":")[0]) for s in rest[6:]]

    def symmetric(x, y):
        pairs = [(a, b) for a, b in zip(dosage[x], dosage[y]) if a is not None and b is not None]
        # At each observation, the minimum number of copies of any ordered
        # allele pair is max(0, count1+count2-2). Swap rows or columns.
        fixed = [sum(max(0, i*(a-16384) + j*(b-16384)) for a, b in pairs)
                 for i in (-1, 1) for j in (-1, 1)]
        a, b, c, d = fixed
        return (a == b and c == d) or (a == c and b == d)
    return symmetric


def compare_panel(folder, java, base, panel, original, rows, symmetric, profile):
    folder.mkdir()
    run([*base, *original, "--autosome", "--make-pgen", "--out", "data"], folder)
    direct = [*base, "--pfile", "data"]
    ids = [line.split("\t")[2] for line in (folder / "data.pvar").read_text().splitlines()
           if not line.startswith("#")]
    require(len(ids) == len(set(ids)) == (300 if profile else 20), "Unexpected panel size")
    matrices = {}
    for order in ("ref", "major"):
        for stat in ("r", "r2"):
            key = stat+"-"+order
            out = folder / key
            control = folder / ("direct-"+key)
            run([*java, *panel, "--operation", "ld", "--ld-mode", "haplotype", "--stat", stat,
                 "--allele-order", order, "--out", out], folder)
            run([*direct, "--"+stat+"-phased", "square", "bin", *(["ref-based"] if order == "ref" else []),
                 "--freq", "counts", "--missing", "variant-only", "vcols=chrom,pos,nmissdosage,nmiss,nobs",
                 "--out", control], folder)
            matrices[key] = compare_ld(out, control, stat, ids, "phased", symmetric)
    if profile:
        options = P107
    else:
        rows = [(v, "A", str((i % 7 + 1)*1e-7)) for i, v in enumerate(ids)][::-1]
        options = ["--clump-r2", "0.1", "--clump-kb", "1"]
        require(all(m["undefined"] > 0 for m in matrices.values()), "Missingness control ineffective")
    clump = compare_clump(folder, [*java, *panel], direct, rows, profile, options, "phased")
    return dict(matrices=matrices, clump=clump)


def missing_control(folder, java, base):
    """The two tested sites have four shared calls, giving |r|=1/2 exactly."""
    folder.mkdir()
    header = ('##fileformat=VCFv4.2\n##FORMAT=<ID=DS,Number=1,Type=Float,Description="ALT dosage">\n'
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\te\tf\n')
    pair = ('1\t10\tx\tA\tG\t.\tPASS\t.\tDS\t0\t0\t2\t2\t2\t.\n'
            '1\t20\ty\tA\tG\t.\tPASS\t.\tDS\t0\t1\t1\t2\t.\t0\n')
    first = '1\t1\tz\tA\tG\t.\tPASS\t.\tDS\t0.5\t0.5\t0.5\t0.5\t0.5\t0.5\n'
    result = {}
    for prefix in ("alone", "preceded"):
        inp = folder / (prefix+".vcf")
        inp.write_bytes((header + (first if prefix == "preceded" else "") + pair).encode())
        for order, expected in (("ref", .5), ("major", -.5)):
            key = prefix+"-"+order
            run([*java, "--vcf", inp, "--dosage", "DS", "--operation", "ld", "--ld-mode", "haplotype",
                 "--allele-order", order, "--out", key], folder)
            run([*base, "--vcf", inp, "dosage=DS", "--r-phased", "square", "bin",
                 *(["ref-based"] if order == "ref" else []), "--out", key+"-direct"], folder)
            def cell(path):
                return struct.unpack_from("<d", path.read_bytes(), 8 if prefix == "alone" else 40)[0]
            observed = cell(folder / key / "panel.phased.vcor1.bin")
            original = cell(folder / (key+"-direct.phased.vcor1.bin"))
            require(abs(observed-expected) <= 2e-12, "Not pairwise complete")
            if prefix == "alone":
                require(abs(original-expected) <= 2e-12, "Unexpected standalone PLINK control")
            result[key] = dict(native=observed, expected=expected, upstream=original,
                               upstream_discrepancy=abs(original-expected) > 2e-12)
    return result


def verify(work, java, plink, home, source):
    base = [plink, "--threads", "1", "--memory", "768"]
    rows = associations(source)
    native = [*java, "--engine", "native"]
    unphased = work / "dosage.vcf"
    strip_phase(source, unphased)
    run([*base, "--vcf", unphased, "dosage=DS", "--export", "bgen-1.2", "bits=16",
         "id-paste=iid", "--out", "export"], work)
    fixture(work)
    cases = {}
    for name in ("DS", "GP", "ref-first", "ref-last", "missing-GP"):
        print(name, flush=True)
        vcf = work / "GP.vcf" if name == "missing-GP" else unphased
        field = "GP" if name.endswith("GP") else "DS"
        if name.startswith("ref-"):
            panel = ["--bgen", work / "export.bgen", "--ref-mode", name]
            original = ["--bgen", work / "export.bgen", name]
            if name == "ref-first":
                for args in (panel, original):
                    args.extend(["--sample", work / "export.sample"])
        else:
            panel = ["--vcf", vcf, "--dosage", field]
            original = ["--vcf", vcf, "dosage=DS" if field == "DS" else "dosage=GP-force"]
        cases[name] = compare_panel(work / name, native, base, panel, original, rows, symmetry(vcf, field),
                                    name != "missing-GP")
    # Also exercise the actual adapter with the phase-bearing source.
    run([*base, "--vcf", source, "dosage=DS", "--r2-phased", "square", "bin", "ref-based",
         "--out", "observed"], work)
    args = ["--vcf", source, "--dosage", "DS", "--operation", "ld", "--stat", "r2",
            "--ld-mode", "haplotype"]
    run([*java, "--home", home, *args, "--out", "adapter"], work)
    for suffix in (".bin", ".bin.vars"):
        require(sha(work / "adapter" / ("panel.phased.vcor2"+suffix)) ==
                sha(work / ("observed.phased.vcor2"+suffix)), "Adapter output differs")
    run([*base, "--vcf", source, "dosage=DS", "--export", "bgen-1.2", "bits=16",
         "id-paste=iid", "--out", "phased"], work)
    for key, flags, code in [
            ("phased-vcf", args, 2),
            ("phased-bgen", ["--bgen", "phased.bgen", "--ref-mode", "ref-first",
                             "--operation", "ld", "--ld-mode", "haplotype"], 2),
            ("absent", ["--vcf", "absent.vcf", "--dosage", "DS", "--operation", "ld",
                        "--ld-mode", "haplotype"], 3)]:
        run([*native, *flags, "--out", key], work, code)
        require(("FAIL2" if code == 2 else "SKIP3") in (work / key / "WARNINGS.md").read_text()
                and not list((work/key).glob("*.bin")), "Expected diagnostic without output")
    results = [m for item in cases.values() for m in item["matrices"].values()]
    return dict(cases=cases, matrices=len(results), matrix_cells=sum(m["cells"] for m in results),
                unidentifiable_sign_differences=sum(m["opposite_tied_signs"] for m in results),
                max_abs_error_except_tied_sign=max(m["max_abs_error"] for m in results),
                missing_control=missing_control(work/"overlap", native, base),
                phase_rejection=["VCF", "BGEN"], missing_input_exit=3, adapter_binary_identical=True,
                fixture="synthetic", status="PASS_WITH_DOCUMENTED_DIFFERENCES")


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
    command = [java, "-jar", jar, "plink-tools", "--task", "dosage",
               "--no-config", "--no-log"]
    report = verify(work, command, plink, home, source)
    require(sha(plink) == expected and sha(jar) == baseline and sha(source) == VCF_SHA256,
            "Validation input changed")
    report.update(plink_sha256=expected, vcf_sha256=VCF_SHA256,
                  plink_version=lock["engines"]["plink2"]["version_stdout"])
    with args.out.open("x", encoding="utf8", newline="\n") as out:
        json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
