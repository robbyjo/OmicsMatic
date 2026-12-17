# SPDX-License-Identifier: GPL-3.0-or-later
"""Public MFI byte range and independent synthetic BGEN replay against PLINK 2."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
from hashlib import sha256
import json
import math
from pathlib import Path
import random
import struct
import subprocess
import tempfile
import urllib.request
import zlib

URL = "https://biobank.ndph.ox.ac.uk/ukb/ukb/auxdata/ukb_mfi_chr22_v3.txt"
MFI_SHA = "8b1a7419b48def13c39b57025e2e565c38e6b6880cd63b5903ef66818af833ce"
PLINK_SHA = "c49c47098f5543cecb718a497a2f4db2a19f38330ae1344d8d7ab5a4918bb346"
IDS = [f"s{i:03d}" for i in range(103)]


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, data):
    with path.open("w", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(data)


def string16(text):
    return struct.pack("<H", len(text)) + text.encode("ascii")


def synthetic(root):
    rng = random.Random(38)
    manifest = [["chrom", "bgen", "mfi"]]
    metadata = []
    write(root / "panel.sample", [["ID_1", "ID_2", "missing"], [0, 0, 0]] + [["f"+s, s, 0] for s in IDS])
    write(root / "omit.txt", [[IDS[-1]]])
    for chrom in (1, 2):
        records, metrics = bytearray(), []
        for j in range(20):
            k = 20*(chrom-1)+j
            snp, rs, pos = f"v{k}", f"rs{k+1000}", k+50
            info = {1:"0.3", 2:"0.7", 3:"0.30001", 4:"0.2"}.get(k, "0.92")
            maf = {8:"0.0001", 9:"0.01", 10:"0.00011", 11:"0.001"}.get(k, "0.23")
            metrics.append([snp, rs, pos, "A", "G", maf, "G", info])
            metadata.append([chrom, *metrics[-1]])
            records += string16(snp) + string16(rs) + string16(str(chrom))
            records += struct.pack("<IH", pos, 2) + struct.pack("<IcIc", 1, b"A", 1, b"G")
            ploidy, probs = bytearray(), bytearray()
            for i in range(len(IDS)):
                gt = (rng.random() < 0.28) + (rng.random() < 0.28)
                if k == 12:
                    gt = 1
                if k == 13:
                    gt = 0
                if k == 14:
                    gt = int(i == 4)
                absent = ((i == 0 and k in (0, 20)) or (i == 1 and k in (1, 2, 22))
                          or (k == 5 and 2 <= i < 12) or (k == 6 and 12 <= i < 21))
                uncertain = k == 7 and 21 <= i < 32
                ploidy.append(130 if absent else 2)
                pair = [(255, 0), (0, 255), (0, 0)][gt]
                probs.extend((0, 0) if absent else (153, 102) if uncertain else pair)
            block = struct.pack("<IHBB", len(IDS), 2, 2, 2) + ploidy + bytes([0, 8]) + probs
            compressed = zlib.compress(block)
            records += struct.pack("<II", 4+len(compressed), len(block)) + compressed
        header = struct.pack("<IIII4sI", 20, 20, 20, len(IDS), b"bgen", 9)
        bgen, mfi = root / f"p{chrom}.bgen", root / f"p{chrom}.mfi"
        bgen.write_bytes(header + records)
        write(mfi, metrics)
        manifest.append([chrom, bgen.name, mfi.name])
    write(root / "panels.tsv", manifest)
    return metadata


def plink(root, exe, chrom, name, keep=None):
    prefix = root / f"{name}{chrom}"
    cmd = [exe, "--bgen", f"p{chrom}.bgen", "ref-first", "--sample", "panel.sample",
           "--hard-call-threshold", "0.1", "--missing", "--hardy", "--freq", "counts",
           "--threads", "1", "--out", prefix]
    if keep:
        cmd.extend(["--keep", keep])
    p = subprocess.run(cmd, cwd=root, capture_output=True, timeout=90)
    check(p.returncode == 0, (p.stderr[-700:], p.stdout[-400:]))
    return {k: rows(prefix.with_suffix("." + k)) for k in ("smiss", "vmiss", "hardy", "acount")}


def verify(a, root):
    exe = a.source / "plink2.exe"
    check(digest(exe) == PLINK_SHA, "Check PLINK 2 executable digest")

    def cli(name, mode, file, *flags, code=0):
        out = root / name
        p = subprocess.run([a.java, "-jar", a.jar, "imputed-panel", mode, "--input", file, *flags,
                            "--out", out, "--no-config", "--no-log"], cwd=root, capture_output=True, timeout=100)
        check(p.returncode == code, (name, p.returncode, p.stderr[-700:]))
        if code:
            check((b"SKIP3" if code == 3 else b"FAIL2") in p.stderr, name)
            check(not any((out / x).exists() for x in ("samples.tsv","variants.tsv","extract.txt","keep.tsv")), name)
        return out

    with urllib.request.urlopen(urllib.request.Request(URL, headers={"Range":"bytes=0-1048575"}), timeout=90) as r:
        payload = r.read(1048576)
    check(sha256(payload).hexdigest() == MFI_SHA, "Check UKB MFI byte range")
    complete = payload[:payload.rindex(b"\n")+1]
    (root / "public.mfi").write_bytes(complete)
    public = [line.split() for line in complete.decode("ascii").splitlines()]
    screen = cli("ukb", "mfi", "public.mfi", "--chrom", "22")
    records = rows(screen / "variants.tsv")
    check(len(records) == len(public) == 16441, "Public MFI row count")
    expected = []
    for record, (snp, rs, pos, ref, alt, maf, minor, info) in zip(records, public):
        check([record[k] for k in ("chrom","snpid","rsid","position","allele1","allele2")] ==
              ["22",snp,rs,pos,ref,alt], "Public MFI order")
        passed = Decimal(maf) > Decimal("0.01") and Decimal(info) > Decimal("0.7")
        check((record["decision"] == "keep") == passed, "Public decision")
        if passed:
            expected.append(snp)
    check((screen / "extract.txt").read_text().splitlines() == expected and len(expected) == 319, "Public extract")
    duplicates = sum(n > 1 for n in Counter(row[1] for row in public).values())
    check(duplicates > 0, "Repeated rsID control")
    metrics = synthetic(root)
    absent = Counter()
    for chrom in (1, 2):
        shard = plink(root, exe, chrom, "full")
        for row in shard["smiss"]:
            absent[row["IID"]] += int(row["MISSING_CT"])
    check(absent[IDS[0]] == 2 and absent[IDS[1]] == 3, "Cross-shard missing counts")
    results = {}
    maf_errors, hwe_errors = [], []
    for profile, source, identifier in [
            ("r038-topmed", "dosage", "snpid"), ("r038-hrc", "panel", "rsid"),
            ("r040-ukb", "panel", "snpid"), ("r040-ukb", "dosage", "rsid")]:
        uk = profile == "r040-ukb"
        name = profile + "-" + source
        subset = [s for s in IDS[:-1] if uk or absent[s]/40 < 0.05]
        keep = root / (name+".keep")
        write(keep, [["f"+s, s] for s in subset])
        ref = {c: plink(root, exe, c, name, keep) for c in (1,2)}
        flags = [] if uk else ["--hard-gap", "0.1"]
        out = cli(name, "qc", "panels.tsv", "--profile", profile, "--id-field", identifier, "--maf-source", source,
                  "--sample", "panel.sample", "--omit", "omit.txt", *flags)
        check(keep.read_text() == (out/"keep.tsv").read_text(), name+" roster")
        samples = rows(out/"samples.tsv")
        check([r["iid"] for r in samples] == IDS, name+" sample order")
        for s, row in zip(IDS, samples):
            why = "omitted" if s == IDS[-1] else "keep" if s in subset else "missing_ge_0.05"
            check(row["decision"] == why and row["markers"] == "40" and row["fid"] == "f"+s, row)
            check(row["hard_missing"] == ("NA" if uk else str(absent[s])), row)
        details = rows(out/"variants.tsv")
        check(len(details) == 40, name+" marker count")
        passed = []
        for k, (r, metric) in enumerate(zip(details, metrics)):
            chrom, snp, rs, pos, ref1, alt, panel, minor, info = metric
            check((r["snpid"],r["rsid"],r["position"],r["chrom"]) == (snp,rs,str(pos),str(chrom)), r)
            hard, miss, freq = [ref[chrom][t][k%20] for t in ("hardy","vmiss","acount")]
            check(hard["ID"] == miss["ID"] == freq["ID"] == rs, rs)
            check(int(freq["OBS_CT"]) == int(r["observed"])*2, r)
            af = float(freq["ALT_CTS"])/int(freq["OBS_CT"])
            maf = min(af,1-af)
            # PLINK quantizes fractional dosages to 1/16384. The 11 uncertain calls have dosage 0.4.
            delta = abs(float(r["dosage_maf"])-maf)
            check(delta < (2e-6 if k == 7 else 1e-14), ("MAF", r, freq))
            maf_errors.append(delta)
            reasons = set()
            if float(info) <= (0.7 if uk else 0.3):
                reasons.add("info")
            if (maf if source == "dosage" else float(panel)) <= (0.01 if uk else 0.0001):
                reasons.add("maf")
            if uk:
                check(all(r[col] == "NA" for col in ("hom1","het","hom2","hard_missing","hwe")), r)
            else:
                check([r[col] for col in ("hom1","het","hom2","hard_missing")] ==
                      [hard["HOM_A1_CT"],hard["HET_A1_CT"],hard["TWO_AX_CT"],miss["MISSING_CT"]], (r,hard))
                observed, target = float(r["hwe"]), float(hard["P"])
                check(math.isclose(observed, target, rel_tol=6e-6), ("HWE", r, hard))
                hwe_errors.append(abs(observed-target))
                if int(miss["MISSING_CT"])/len(subset) >= 0.1:
                    reasons.add("hard_missing")
                if target <= 1e-8:
                    reasons.add("hwe")
            check(set(r["decision"].split(",")) == (reasons or {"keep"}), (profile, r, reasons))
            if not reasons:
                passed.append(r[identifier])
        check((out/"extract.txt").read_text().splitlines() == passed, name+" extract")
        results[name] = dict(samples=len(subset), markers=len(details), passed=len(passed), identifier=identifier)

    cli("missing", "mfi", "absent.mfi", "--chrom", "22", code=3)
    write(root/"bad.mfi", [metrics[0][1:], metrics[0][1:]])
    cli("invalid", "mfi", "bad.mfi", "--chrom", "1", code=2)
    write(root/"p1.mfi", [x[1:] for x in reversed(metrics[:20])])
    cli("misaligned", "qc", "panels.tsv", "--profile", "r040-ukb", "--id-field", "snpid",
        "--maf-source", "panel", "--sample", "panel.sample", code=2)
    return dict(jar_sha256=digest(a.jar), plink_sha256=PLINK_SHA, url=URL, byte_range="0-1048575",
                range_sha256=MFI_SHA, public_rows=len(public), public_kept=len(expected), repeated_rsids=duplicates,
                synthetic_shards=2, profiles=results, hwe_comparisons=len(hwe_errors), maf_comparisons=len(maf_errors),
                max_abs_hwe_error=max(hwe_errors), max_abs_maf_error=max(maf_errors),
                diagnostics={"missing_input":3, "duplicate_snpid":2, "misaligned_panel":2})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","java","jar","out"):
        parser.add_argument("--"+key, required=True, type=lambda x: Path(x).absolute())
    args = parser.parse_args()
    check(not args.out.exists(), "Use a new output file")
    with tempfile.TemporaryDirectory(dir=args.source, prefix="array-check-") as work:
        result = verify(args, Path(work))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(result["profiles"], result["public_kept"])
