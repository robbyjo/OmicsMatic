#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the P107 dosage clumping adapter to direct PLINK 2 on a synthetic panel."""
import argparse
from decimal import Decimal
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

VCF = "src/test/resources/org/jlinalg/genetics/beagle-reference/5.4-impute.vcf.gz"
VCF_SHA256 = "c19590418ea7da8cc1b73d6fabe072a82dcf7f9fad79a9dcc75189877d363be2"
P_MAX = Decimal("2.5e-8")
INFO_MIN = Decimal("0.8")


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(cmd, folder, expected=0):
    p = subprocess.run(cmd, cwd=folder, capture_output=True, timeout=300)
    if p.returncode != expected:
        raise RuntimeError(f"Expected {expected}, got {p.returncode} from {cmd[0]} in {folder.name}"
                           f"\n{p.stdout[-400:]!r}\n{p.stderr[-900:]!r}")


def associations(vcf):
    with gzip.open(vcf, "rt", encoding="ascii") as f:
        records = [line.rstrip().split("\t") for line in f if not line.startswith("#")]
    require(len(records) == 300, "Unexpected synthetic variant count")
    for i, r in enumerate(records, 1):
        require(r[:5] == ["1", str(1000+5000*(i-1)), f"M{i}", "A", "G"] and "DS" in r[8].split(":"),
                f"Unexpected locus, alleles or dosage format at row {i}")
    # Contrived association P and INFO values test strict cutoffs separately from VCF DR2.
    boundary = {
        1: ("2.5e-8", "0.99"),
        2: ("2.500001e-8", "0.99"),
        3: ("2.499999e-8", "0.99"),
        4: ("1e-14", "0.8"),
        5: ("2e-14", "0.799999"),
        6: ("3e-14", "0.800001"),
        7: ("0.000000025", "0.8000"),
    }
    # Coprime stride gives an input order distinct from VCF order and P order.
    rows = []
    for k in range(len(records)):
        j = (37*k+17) % len(records)
        r = records[j]
        p, info = boundary.get(j+1, (f"{1+(j*53) % len(records)}e-12", "0.94"))
        rows.append((r[2], r[3] if j % 2 else r[4], p, info))
    return rows


def eligible(rows):
    return [(snp, a1, p) for snp, a1, p, info in rows
            if Decimal(p) < P_MAX and Decimal(info) > INFO_MIN]


def table(header, rows):
    return ("\t".join(header)+"\n"+"".join("\t".join(row)+"\n" for row in rows)).encode("ascii")


def invoke(folder, command, mode, rows, expected=0):
    folder.mkdir()
    association = folder/"associations.tsv"
    payload = table(["ID", "A1", "P", "INFO"], rows)
    association.write_bytes(payload)
    out = folder/"result"
    run([*command, "--ld-mode", mode, "--association", association,
         "--out", out, "--no-config", "--no-log"], folder, expected)
    require(association.read_bytes() == payload, "Input association file changed")
    return out


def replay(folder, command, plink, mode, rows, wanted, pfile):
    out = invoke(folder, command, mode, rows)
    direct_input = folder/"wanted.tsv"
    direct_input.write_bytes(table(["ID", "A1", "P"], wanted))
    require((out/"candidates.tsv").read_bytes() == direct_input.read_bytes(),
            f"{mode}: candidate selection, order, allele or P tokens differ")
    flags = ["--clump-unphased"] if mode == "unphased" else []
    run([plink, "--pfile", pfile, "--clump", direct_input, "--clump-p1", "2.5e-8",
         "--clump-r2", "0.01", "--clump-p2", "1", "--clump-kb", "500", *flags,
         "--out", "direct", "--memory", "768", "--threads", "1"], folder)
    raw = folder/"direct.clumps"
    require((out/"result.clumps").read_bytes() == raw.read_bytes(), f"{mode}: clump report differs")
    lines = raw.read_text(encoding="utf8").splitlines()
    require(len(lines) > 1, f"{mode}: empty reference clump report")
    col = lines[0].split().index("ID")
    leads = [line.split()[col] for line in lines[1:]]
    require(len(set(leads)) == len(leads) and set(leads) <= {snp for snp, _, _ in wanted},
            f"{mode}: unexpected index variants")
    return dict(submitted=len(rows), candidates=len(wanted), clumps=len(leads), leads=leads,
                candidates_sha256=sha(direct_input), report_sha256=sha(raw),
                exact_candidates=True, exact_report=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "home", "repo", "report"):
        parser.add_argument("--"+name, required=True, type=Path)
    a = parser.parse_args()
    require(not a.report.exists(), "Choose a new report path")
    java, jar, home, repo = [x.resolve(strict=True) for x in (a.java, a.jar, a.home, a.repo)]
    lock = json.loads((repo/"tools/literature/plink-runtime-lock.json").read_text(encoding="utf8"))
    plink = home/"plink2/plink2.exe"
    phash = lock["archives"]["plink2"]["members"]["plink2.exe"]
    vcf = repo/VCF
    require(sha(plink) == phash and sha(vcf) == VCF_SHA256, "Expected pinned PLINK 2 and Beagle fixture")
    jhash = sha(jar)
    rows = associations(vcf)
    wanted = eligible(rows)
    rejected = [r for r in rows if not eligible([r])]
    require(len(wanted) == 295 and {r[0] for r in rejected} == {"M1", "M2", "M4", "M5", "M7"},
            "Incorrect boundary controls")
    command = [java, "-jar", jar, "plink-tools", "--task", "dosage", "--operation", "clump",
               "--home", home, "--vcf", vcf, "--dosage", "DS", "--profile", "p107"]
    with tempfile.TemporaryDirectory(prefix="P107 clump ") as scratch:
        work = Path(scratch)
        pfile = work/"src"
        run([plink, "--vcf", vcf, "dosage=DS", "--make-pgen", "--autosome",
             "--out", pfile, "--memory", "768", "--threads", "1"], work)
        cases = {mode: replay(work/mode, command, plink, mode, rows, wanted, pfile)
                 for mode in ("unphased", "haplotype")}
        require(cases["unphased"]["report_sha256"] != cases["haplotype"]["report_sha256"],
                "Fixture did not distinguish unphased and haplotype-based clumping")
        empty = invoke(work/"empty", command, "unphased", rejected)
        require((empty/"WARNINGS.md").read_text(encoding="utf8").strip() and not (empty/"result.clumps").exists(),
                "Expected a completed empty selection with warning and no clump report")
        invalid = invoke(work/"mismatch", command, "unphased",
                         [wanted[0]+("0.91",), ("NOT_IN_VCF", "G", "1e-12", "0.95")], expected=2)
        require(not (invalid/"result.clumps").exists(), "Unexpected result after marker mismatch")
    require(sha(jar) == jhash and sha(plink) == phash and sha(vcf) == VCF_SHA256, "Test inputs changed")
    report = dict(status="PASS", fixture="synthetic", jar_sha256=jhash, plink_sha256=phash,
                  plink_version=lock["engines"]["plink2"]["version_stdout"], vcf_sha256=VCF_SHA256,
                  profile="p107", submitted=len(rows), candidates=len(wanted), rejected=len(rejected),
                  cases=cases, distinct_phase_reports=True, empty_exit=0, empty_warning=True, mismatch_exit=2)
    with a.report.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS", report["candidates"], {k: v["clumps"] for k, v in cases.items()})


if __name__ == "__main__":
    main()
