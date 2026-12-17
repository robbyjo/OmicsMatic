"""Compare the iPSYCH workflow with original PLINK 1.9 statistics on one synthetic wave."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(file):
    with file.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def plink_rows(path):
    with path.open() as f:
        header = f.readline().split()
        for line in f:
            yield dict(zip(header, line.split(), strict=True))


def make_wave(folder):
    rng = random.Random(15039)
    with (folder / "wave.fam").open("x") as fam, (folder / "sex.txt").open("x") as sx:
        print("FID IID PEDSEX SNPSEX STATUS F", file=sx)
        for i in range(220):
            sex = i % 2 + 1
            print("F", f"I{i}", 0, 0, sex, sex, file=fam)
            f = {0: .5, 1: .5, 2: .8, 3: .2, 219: .9}.get(i, 1 if sex == 1 else 0)
            inferred = 1 if f > .8 else 2 if f < .2 else 0
            print("F", f"I{i}", sex, inferred, "OK" if sex == inferred else "PROBLEM", f, file=sx)
    with (folder / "wave.bim").open("x") as bim, (folder / "wave.bed").open("xb") as bed:
        bed.write(b"\x6c\x1b\x01")
        for marker in range(1002):
            print(1, f"R{marker}", 0, marker + 1, "A", "G", file=bim)
            g = [rng.choice([0, 2, 2, 3]) for _ in range(220)]
            g[200:210] = [2] * 10
            g[210:218] = [3] * 8
            if marker < 2:
                g[:12] = [1] * 12
            elif marker == 2:
                g[200:211] = [1] * 11
            elif marker == 3:
                g[:4] = [1] * 4
            elif marker == 4:
                g[:6] = [1] * 6
            elif marker == 5:
                g[1:6:2] = [1] * 3
            elif marker == 6:
                g[0:4:2] = [1] * 2
            elif marker in (7, 8):
                g[:200] = [0] * 200
                minor = 4 if marker == 7 else 3
                g[:minor] = [2] * minor
            elif marker in (9, 10):
                g[marker % 2:200:2] = [2] * 100
            elif marker == 11:
                g[:200] = [0] * 200
            if 20 <= marker < 71:
                g[218] = 1
            if 100 <= marker < 150:
                g[14] = 1
            bed.write(bytes(sum(g[j+k] << (2*k) for k in range(4)) for j in range(0,220,4)))


def close(x, y, name):
    # Match the precision of text reports from the pinned binary.
    require(math.isclose(float(x), float(y), rel_tol=.00055, abs_tol=1e-9), (name, x, y))


def main():
    parser = argparse.ArgumentParser()
    for key in ["java", "jar", "source", "work", "receipt"]:
        parser.add_argument("--" + key, required=True, type=Path)
    opt = parser.parse_args()
    folder = opt.work.resolve()
    folder.mkdir()
    make_wave(folder)
    plink = opt.source.resolve() / "plink.exe"
    require(sha(plink) == "efc55270aba7216e4fcebdf781ee04e9fa556c2fe5be1f71c836ba73930a6b6b", "PLINK build")
    # Verify the exact source snapshot used to interpret the sex-check rules.
    hashes = {"rep_qc2_14": "9950bbaef36e01ec977697186fa0a09bfefcb41d0973d682420b9124aff819df",
              "preimp_dir": "7a5d6b1bba66a679e8e755d12116879f149554f3e08874710fffe5b581a5cae1"}
    for name, expected in hashes.items():
        require(sha(opt.source / name) == expected, name)

    def reference(label, *args):
        p = subprocess.run([plink, "--bfile", "wave", "--out", label, "--threads", "1", "--memory", "128",
                            *args], cwd=folder, timeout=120, capture_output=True)
        require(p.returncode == 0, (label, p.stderr[-300:]))

    reference("first", "--missing")
    initial = {r["SNP"]: float(r["F_MISS"]) for r in plink_rows(folder / "first.lmiss")}
    excluded = {k for k, v in initial.items() if v > .05}
    require(excluded == {"R0", "R1"}, excluded)
    (folder / "pre.exclude").write_text("R0\nR1\n")
    reference("persons", "--exclude", "pre.exclude", "--het", "--missing")
    missing = {r["IID"]: float(r["F_MISS"]) for r in plink_rows(folder / "persons.imiss")}
    fhet = {r["IID"]: float(r["F"]) for r in plink_rows(folder / "persons.het")}
    remove = {i for i in missing if missing[i] > .05 or abs(fhet[i]) > .2}
    require(remove == {f"I{i}" for i in range(200, 219)}, remove)
    remove.add("I219")
    (folder / "remove.txt").write_text("".join(f"F {x}\n" for x in sorted(remove)))
    reference("markers", "--exclude", "pre.exclude", "--remove", "remove.txt",
              "--missing", "--freq", "--hardy", "--test-missing")
    post = {r["SNP"]: float(r["F_MISS"]) for r in plink_rows(folder / "markers.lmiss")}
    maf = {r["SNP"]: float(r["MAF"]) for r in plink_rows(folder / "markers.frq")}
    hwe = {(r["SNP"],r["TEST"]): float(r["P"]) for r in plink_rows(folder / "markers.hwe")}
    rates = {r["SNP"]: (float(r["F_MISS_A"]), float(r["F_MISS_U"]))
             for r in plink_rows(folder / "markers.missing")}
    expected = []
    for k, m in post.items():
        ca, co = rates.get(k, (0, 0))
        if (m <= .02 and abs(ca-co) <= .02 and maf[k] >= .01
                and hwe[k, "AFF"] >= 1e-10 and hwe[k, "UNAFF"] >= 1e-6):
            expected.append(k)
    require(set(initial) - set(expected) == {"R0","R1","R4","R5","R8","R9","R10","R11"}, "variant decisions")
    (folder / "keep.snps").write_text("\n".join(expected) + "\n")
    reference("gold", "--remove", "remove.txt", "--extract", "keep.snps", "--keep-allele-order", "--make-bed")
    codes = {}

    def run(label, code, prefix, *args):
        target = folder / label
        p = subprocess.run([opt.java.resolve(), "-jar", opt.jar.resolve(), "ricopili", "ipsych", "--bfile", prefix,
                            *args, "--out", target, "--no-config", "--no-log"], cwd=folder, capture_output=True, timeout=120)
        require(p.returncode == code, (label,p.stderr[-450:]))
        require(json.loads((target / "analysis-status.json").read_bytes())["exit_code"] == code, label)
        if code:
            require(("FAIL2" if code == 2 else "SKIP3") in (target / "WARNINGS.md").read_text(), label)
            require(not list(target.glob("qc.*")) and not list(target.glob("*.tsv")), "partial output")
        codes[label] = code
        return target

    out = run("exclude", 0, "wave", "--sexcheck", "sex.txt", "--sex-action", "exclude")
    samples = table(out / "samples.tsv")
    require(len(samples) == len(missing), "samples")
    for r in samples:
        i = r["iid"]
        close(1-float(r["call_rate"]), missing[i], i)
        close(r["fhet"], fhet[i], i)
        require((r["decision"] == "keep") == (i not in remove), i)
    require([r["sex_check"] for r in samples[:4]] == ["ambiguous","ambiguous","consistent","consistent"], "sex ties")
    markers = table(out / "variants.tsv")
    require(len(markers) == len(initial), "variants")
    require([r["snp"] for r in markers if r["decision"] == "keep"] == expected, "variant list")
    tested = 0
    for r in markers:
        k = r["snp"]
        close(1-float(r["initial_call_rate"]), initial[k], k)
        if k in excluded:
            require(r["decision"] == "pre_missing", k)
            continue
        close(1-float(r["call_rate"]), post[k], k)
        ca, co = rates.get(k, (0,0))
        close(r["missing_cases"], ca, k)
        close(r["missing_controls"], co, k)
        if post[k] <= .02 and abs(ca-co) <= .02:
            close(r["maf"], maf[k], k)
            close(r["hwe_cases"], hwe[k, "AFF"], k)
            close(r["hwe_controls"], hwe[k, "UNAFF"], k)
            tested += 1
    require(sha(out / "qc.bed") == sha(folder / "gold.bed"), "filtered calls")
    for suffix in ("fam", "bim"):
        require((out / ("qc."+suffix)).read_text().split() == (folder / ("gold."+suffix)).read_text().split(), suffix)
    flagged = run("flag", 0, "wave", "--sexcheck", "sex.txt")
    require(table(flagged / "samples.tsv")[-1]["decision"] == "keep", "flag-only default")
    require("flagged only" in (flagged / "WARNINGS.md").read_text(), "review warning")
    absent = run("noSex", 0, "wave")
    require("skipped" in (absent / "WARNINGS.md").read_text(), "missing sexcheck")
    run("absent", 3, "absent")
    (folder / "wave.bed").write_bytes((folder / "wave.bed").read_bytes()[:-1])
    run("short", 2, "wave")
    receipt = dict(jar_sha256=sha(opt.jar), plink_sha256=sha(plink), upstream_scripts=hashes,
                   initial_variants=len(initial), after_pre_qc=len(post), samples=len(samples), retained_samples=200,
                   hwe_comparisons=2*tested, retained_variants=len(expected), filtered_bed_sha256=sha(out/"qc.bed"),
                   exit_checks=codes)
    with opt.receipt.open("x") as f:
        json.dump(receipt, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
