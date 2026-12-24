# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native external-LD models with original GCTA 1.94.1 on public teaching data."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import zipfile

import openpyxl

# Public study workbooks and teaching data. The Windows archive also supplies
# test.bed, test.bim, test.fam and test.phen on all comparison platforms.
FILES = {
    "gcta.zip": ("a0a9db460e5476a3f1e2c036ae16508eca248177f071c34493eadc9afe0673ef",
                 "https://yanglab.westlake.edu.cn/software/gcta/bin/gcta-1.94.1-Win-x86_64.zip"),
    "traitC.txt": ("81be37c82b386daede4b9ce32d31e1e1447d8149db4b97fade554a067120fe96",
                   "https://raw.githubusercontent.com/uqrmaie1/smtpred/563ba907aaf2bf13f817bf290a4c6ac86d62fa4f/data/snp_effects/OLS/traitC.txt"),
    "P126.xlsx": ("cb0c4c04d7934e24da0ef244af6e4027282af69aa904fdbcbd4b0dd038784fbc",
                  "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549050.1/41588_2024_1947_MOESM4_ESM.xlsx"),
    "R003.xlsx": ("06a184d1ce1ad1d913afe58160086e8c2ae295c4ab4d84d51778cc34875545ee",
                  "https://pmc-oa-opendata.s3.amazonaws.com/PMC11387196.1/41588_2024_1884_MOESM4_ESM.xlsx"),
    "P150.xlsx": ("da262037585d3247156b02c3fe2205b00a121c4002bf8f53669b670d0a46b506",
                  "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/41588_2024_1933_MOESM4_ESM.xlsx"),
    "R035.xlsx": ("57a57ed7dad78efd60f002868f2b97a035bc10c546effe91ab4554c350761713",
                  "https://pmc-oa-opendata.s3.amazonaws.com/PMC12119359.1/41586_2025_8771_MOESM3_ESM.xlsx"),
}
WINDOWS = "2529bccb2f685332f115726c3cb2bf8cab91f12ae3344a991e3a52d751bdb07e"
OMP = "ee9ce7570217bbccf87d569eb06e71fe9ec246899d2b2fe4fd918215e29e1c79"
LINUX = "dbb2b5e5d51e278328ff297a403d3dd8ee5f5280f0b6d3d8db74b3e7fead7b49"


def digest(p):
    with p.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def study_checks(data):
    report = {}
    for k, sheet, start, ix, count in [
        ("P126", "T2", 6, 17, 70), ("R003", "ST6 COJO PC1 PC2", 2, 10, 424),
        ("P150", "ST.12", 4, 7, 1307), ("R035", "ST3", 4, 14, 962)
    ]:
        w = openpyxl.load_workbook(data / (k + ".xlsx"), read_only=True, data_only=True)
        try:
            rows = list(w[sheet].iter_rows(min_row=start, max_col=ix + 3, values_only=True))
        finally:
            w.close()
        if k == "R035":
            valid = [r for r in rows if isinstance(r[6], bool)]
            assert len(valid) == count
            report[k] = dict(sheet=sheet, signal_rows=len(valid), index_rows=sum(r[6] for r in valid),
                             scope="Signal roster only. Reciprocal conditional inputs were unavailable.")
            continue
        maximum, changes, zero, seen, largest, selected = 0., 0, 0, 0, None, 0
        for number, row in enumerate(rows, start):
            b, se, p = row[ix:ix+3]
            if type(b) not in (int, float):
                assert (b, se, p) in (("-",)*3, ("NA",)*3, (None,)*3)
                continue
            assert se > 0 and 0 <= p <= 1
            if k == "P150":
                assert row[6] == "Yes"
            probability = math.erfc(abs(b/se) / math.sqrt(2))
            seen += 1
            selected += p < 5e-8
            changes += (probability < 5e-8) != (p < 5e-8)
            if p == 0 or probability == 0:
                zero += 1
            else:
                diff = abs(math.log10(probability) - math.log10(p))
                if diff > maximum:
                    largest, maximum = number, diff
        assert seen == count
        report[k] = dict(sheet=sheet, numeric_joint_rows=seen, published_below_5e_8=selected,
                         decision_differences_at_5e_8=changes, reported_or_computed_zero=zero,
                         max_abs_log10_difference_positive_pairs=maximum, worst_sheet_row=largest,
                         scope="Check joint P using rounded published joint effect and SE. No LD refit.")
    return report


def prepare(data, root):
    with zipfile.ZipFile(data / "gcta.zip") as src:
        for ext in ("bed", "bim", "fam", "phen"):
            name = "test." + ext
            (root / name).write_bytes(src.read("gcta-1.94.1-Win-x86_64/" + name))
    # Fit marginal regressions on observed calls in the unmodified teaching set.
    phen = [r.split() for r in (root / "test.phen").read_text().splitlines()]
    assert [r[:2] for r in phen] == [r.split()[:2] for r in (root / "test.fam").read_text().splitlines()]
    y = [float(r[2]) for r in phen]
    bed = (root / "test.bed").read_bytes()
    assert len(y) == 3925 and bed[:3] == b"\x6c\x1b\x01"
    width = (len(y)+3)//4
    table = ["SNP A1 A2 freq b se p N"]
    for i, line in enumerate((root / "test.bim").read_text().splitlines()):
        _, snp, _, _, a1, a2 = line.split()
        vals = [(2, None, 1, 0)[(bed[3+i*width+t//4] >> (2*(t%4))) & 3] for t in range(len(y))]
        obs = [(x, z) for x, z in zip(vals, y) if x is not None]
        n = len(obs)
        mean = sum(x for x, z in obs)/n
        mu = sum(z for x, z in obs)/n
        xx = sum((x-mean)**2 for x, z in obs)
        b = sum((x-mean)*(z-mu) for x, z in obs)/xx
        se = math.sqrt(sum((z-mu-(x-mean)*b)**2 for x, z in obs)/(n-2)/xx)
        table.append(" ".join(map(str, [snp, a1, a2, mean/2, b, se, math.erfc(abs(b/se)/math.sqrt(2)), n])))
    assert len(table) == 1001
    (root / "teaching.ma").write_text("\n".join(table)+"\n", encoding="ascii", newline="\n")
    (root / "traitC.ma").write_bytes((data / "traitC.txt").read_bytes())


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(actual, expected):
    # GCTA exports six significant figures. Require matching row/allele order,
    # missingness and every numeric field, including extreme P values.
    x = [line.rstrip().split("\t") for line in actual.read_text().splitlines()]
    y = [line.rstrip().split("\t") for line in expected.read_text().splitlines()]
    assert len(x) == len(y) and x[0] == y[0], (actual, expected, len(x), len(y), x[0], y[0])
    total = missing = 0
    peak = 0.
    for row, ref in zip(x[1:], y[1:]):
        assert len(row) == len(ref) == len(y[0])
        for j, (a, b) in enumerate(zip(row, ref)):
            if j == 0 or y[0][j] in ("Chr", "SNP", "bp", "refA") or "NA" in (a,b):
                assert a == b, (actual, row[0], y[0][j], a, b)
                missing += a == "NA"
            else:
                delta = abs(float(a)-float(b))
                scaled = delta / max(1e-300, abs(float(b)))
                assert scaled < 6e-6 or (not y[0][j].startswith("p") and delta < 1e-13), (
                    actual, row[:2], y[0][j], a, b, scaled)
                total += 1
                if abs(float(b)) > 1e-12:
                    peak = max(peak, scaled)
    return dict(rows=len(x)-1, numeric_fields=total, na_fields=missing, max_relative_above_1e_12=peak)


def backward_case(root):
    # The first lead has r=.5 with each of two uncorrelated markers.
    # Its own conditional signal disappears after the other two enter.
    a = [2,2,2,2,0,0,0,0]
    b = [2,2,2,0,2,0,0,0]
    c = [2,2,0,2,0,2,0,0]
    d = [0,2,0,2,0,2,0,2]
    bed = bytearray(b"\x6c\x1b\x01")
    bim = []
    ma = ["SNP A1 A2 freq b se p N"]
    for j, (calls, z) in enumerate(zip([a,b,c,b,d],[8,7.7,7.6,1,.2])):
        for i in range(0,8,4):
            code = sum(({0:3, 2:0}[x] << (2*k)) for k,x in enumerate(calls[i:i+4]))
            bed.append(code)
        bim.append(f"1 s{j} 0 {1000+j} A C")
        ma.append(f"s{j} A C .5 {z*.01} .01 {math.erfc(z/math.sqrt(2))} 10000")
    (root / "small.bed").write_bytes(bed)
    (root / "small.bim").write_text("\n".join(bim)+"\n")
    (root / "small.fam").write_text("".join(f"{i} {i} 0 0 1 -9\n" for i in range(1,9)))
    (root / "small.ma").write_text("\n".join(ma)+"\n")


def main():
    if not __debug__:
        raise RuntimeError("Run verification with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--gcta", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data, root, gcta = args.inputs.resolve(), args.out.resolve(), args.gcta.resolve()
    for name, (sha, url) in FILES.items():
        if not (data/name).is_file() or digest(data/name) != sha:
            raise ValueError(f"Supply the pinned {name} from {url} with SHA-256 {sha}")
    if not gcta.is_file() or digest(gcta) != (WINDOWS if os.name == "nt" else LINUX):
        raise ValueError("Supply the project-qualified GCTA 1.94.1 runtime or skip comparison")
    if os.name == "nt":
        assert digest(gcta.with_name("libomp.dll")) == OMP
    root.mkdir(parents=True, exist_ok=False)
    prepare(data, root)
    backward_case(root)
    results, failures, output_hashes = {}, {}, {}

    def native(name, source, mode, *extra, panel="test", expected=0):
        dest = root/name
        cmd = [args.java, "-Xmx2g", "-jar", args.jar.resolve(), "gcta-tools", "cojo", "--bfile",
               panel, "--cojo-file", source, "--mode", mode, "--out", name, *extra]
        p = subprocess.run(cmd, cwd=root, capture_output=True, text=True, timeout=180)
        assert p.returncode == expected, (name, p.returncode, p.stderr[-1000:])
        assert json.loads((dest/"analysis-status.json").read_text())["exit_code"] == expected
        warnings = (dest/"WARNINGS.md").read_text(encoding="utf-8")
        if expected:
            marker = {2: "FAIL2", 3: "SKIP3"}[expected]
            assert marker in p.stderr and marker in warnings and not list(dest.glob("*.tsv"))
            failures[name] = expected
        else:
            assert warnings.strip() and p.stderr.strip()
            output_hashes[name] = {p.name: digest(p) for p in sorted(dest.glob("*.tsv"))}
        return dest

    def upstream(name, source, *extra, panel="test"):
        prefix = "ref_" + name
        cmd = [gcta, "--bfile", panel, "--cojo-file", source, *extra,
               "--thread-num", "1", "--out", prefix]
        p = subprocess.run(cmd, cwd=root, capture_output=True, timeout=180)
        assert p.returncode == 0, (name, p.returncode, p.stdout[-900:], p.stderr[-400:])
        return prefix

    def check(name, dest, prefix, keys):
        suffix = dict(joint="jma", conditional="cma", given="given", ld="ldr")
        results[name] = {key: compare(dest/(key+".tsv"), root/(prefix+"."+suffix[key]+".cojo"))
                         for key in keys}
        print(name, {k: r["rows"] for k,r in results[name].items()}, flush=True)

    for name, source, panel, cutoff in [
            ("teaching", "teaching.ma", "test", ".001"),
            ("smt", "traitC.ma", "test", ".0001"),
            ("backward", "small.ma", "small", ".001")]:
        dest = native(name, source, "select", "--p", cutoff, panel=panel)
        ref = upstream(name, source, "--cojo-slct", "--cojo-p", cutoff, panel=panel)
        check(name,dest,ref,["joint","ld","conditional"])
    assert [r["action"] for r in rows(root/"backward/selection.tsv")] == ["LEAD","ENTER","ENTER","REMOVE"]
    assert [r["SNP"] for r in rows(root/"backward/joint.tsv")] == ["s1","s2"]
    assert [r["SNP"] for r in rows(root/"teaching/joint.tsv")] == ["rs7555293"]
    qc = Counter(row["reason"] for row in rows(root/"smt/excluded.tsv"))
    assert qc == {"ABSENT_FROM_REFERENCE": 299476, "ALLELE_MISMATCH": 67, "FREQUENCY_DIFFERENCE": 27}
    # At a relaxed threshold the original Windows stepwise command failed
    # during export. Check the final active set via two separate successful fits.
    for name, source in [("relaxed", "teaching.ma"), ("relaxed_smt", "traitC.ma")]:
        dest = native(name,source,"select","--p",".01")
        ids = [r["SNP"] for r in rows(dest/"joint.tsv")]
        assert len(ids) > 2
        (root/"selected.txt").write_text("".join(s+"\n" for s in ids))
        ref = upstream(name+"_joint",source,"--extract","selected.txt","--cojo-joint")
        check(name+"_joint",dest,ref,["joint","ld"])
        ref = upstream(name+"_cond",source,"--cojo-cond","selected.txt")
        check(name+"_cond",dest,ref,["conditional"])

    fixed = ["rs277672","rs12132135"]
    (root/"fixed").write_text("\n".join(fixed)+"\n")
    dest = native("window","traitC.ma","joint","--extract","fixed","--window-kb","500","--chr","1")
    ref = upstream("window","traitC.ma","--cojo-joint","--extract","fixed","--cojo-wind","500","--chr","1")
    check("window",dest,ref,["joint","ld"])
    (root/"pairs.tsv").write_text("first\tsecond\n" + "\t".join(fixed) + "\n")
    pair = native("reciprocal","traitC.ma","reciprocal","--other-file","teaching.ma","--pairs","pairs.tsv")
    r = rows(pair/"reciprocal.tsv")[0]
    for j, (label, source) in enumerate([("first","traitC.ma"),("second","teaching.ma")]):
        (root/"given").write_text(fixed[1-j]+"\n")
        dest = native(label,source,"condition","--condition","given")
        ref = upstream(label,source,"--cojo-cond","given")
        check(label,dest,ref,["given","conditional"])
        target, = [row for row in rows(dest/"conditional.tsv") if row["SNP"] == fixed[j]]
        for col, key in [("bC","bC"), ("se","bC_se"), ("pC","pC")]:
            assert target[key] == r[label+"_"+col]
    assert r["either_passes"] == ("YES" if min(float(r[k+"_pC"]) for k in ("first","second")) <= 1.3e-8 else "NO")
    dest = native("none","teaching.ma","select")
    assert not rows(dest/"joint.tsv") and "No signal" in (dest/"WARNINGS.md").read_text()
    ref = upstream("none","teaching.ma","--cojo-slct")
    assert not (root/(ref+".jma.cojo")).exists()
    native("missing","absent.ma","select",expected=3)
    native("missing_list","teaching.ma","condition","--condition","absent",expected=3)
    native("wrong_mode","teaching.ma","joint","--p",".001",expected=2)
    native("threshold","teaching.ma","select","--p","1.0",expected=2)
    native("singular","small.ma","joint",panel="small",expected=2)
    (root/"unknown").write_text("rs277672\nabsent\n")
    native("lost_id","teaching.ma","condition","--condition","unknown",expected=2)
    (root/"broken.ma").write_text("SNP A1 A2 freq b se p N\ns0 A C .5 NaN .01 1 200\n")
    native("invalid","broken.ma","select",panel="small",expected=2)
    report = dict(comparisons=results, study_checks=study_checks(data), smt_exclusions=dict(qc),
                  backward_events=rows(root/"backward/selection.tsv"), reciprocal=r, negative=failures,
                  example=rows(root/"smt/joint.tsv"), table_hashes=output_hashes,
                  zero_signal=True, original_executable=digest(gcta))
    (root/"comparison.json").write_text(json.dumps(report,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print("Matched original tables and completed the study checks")


if __name__ == "__main__":
    main()
