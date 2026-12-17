"""Check R010 mask preparation against public aggregate tables and synthetic REGENIE inputs."""
import argparse
from collections import Counter, defaultdict
from decimal import Decimal
import io
import json
import math
import tempfile
import urllib.request

import openpyxl
import shutil
from pathlib import Path
import subprocess
import os
import hashlib
import csv

FIXTURES = {
    "example_3chr.bed": "04e77d32c4c499b2dd5cf8f7845553cb122df13abc874581fdbc037301a090b9",
    "example_3chr.bim": "c583f94b51855dde94c9b99a1a44673c564f3dbe5f7f51940a5e80c890138fe2",
    "example_3chr.fam": "ecce9445d618baf1469c83fcc828cad6212891ddf897f98d354c625696532a33",
    "phenotype.txt": "11cefda9d6dcaf5e4501a484e9943666b06f8d659853537ba1b55a6bc5e28028",
    "covariates.txt": "0d588a0cb4e335f50ace51734128232d5c24e49416182dee446bfaceea2d9749",
}
HEADER = "id gene chr position consequence plof loftee vep_impact cadd_phred revel maf".split()
OPTIONS = ["--plof-base", "vep-high", "--mask-five", "damaging-missense"]


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(test, error):
    if not test:
        raise ValueError(error)


def build(args, root, name, rows, options=(), code=0):
    table = root / (name+".tsv")
    if rows is not None:
        with table.open("x", encoding="utf8", newline="") as stream:
            w = csv.writer(stream, delimiter="\t")
            w.writerow(HEADER)
            w.writerows(rows)
    dest = root / name
    cmd = [args.java, "-jar", args.jar, "metabolite-masks", "build", "--input", table, "--out", dest,
           "--no-config", "--no-log", *OPTIONS, *options]
    proc = subprocess.run(cmd, cwd=root, capture_output=True, timeout=90)
    check(proc.returncode == code, (name, proc.returncode, proc.stderr[-700:]))
    check((out := dest / "WARNINGS.md").exists(), name)
    marker = {0: "PREPARATION ONLY", 2: "FAIL2", 3: "SKIP3"}[code]
    check(marker in out.read_text(encoding="utf8") and marker.encode() in proc.stderr, name)
    return dest


def original(a, root):
    # Anonymous simulated examples already bundled with this project.
    for name, pin in FIXTURES.items():
        file = a.fixtures / name
        check(sha(file) == pin, "Restore pinned fixture " + name)
        shutil.copyfile(file, root / name)
    patterns = [
        ("stop_gained 1 HC HIGH NA NA", "M1 M2 M3a M3b"),
        ("frameshift_variant 1 LC HIGH NA NA", "M2 M3a M3b"),
        ("missense_variant 0 NA MODERATE 20.01 0.1", "M3a M3b M4a M4b"),
        ("missense_variant 0 NA MODERATE 20 0.5", "M3b M4b"),
        ("missense_variant 0 NA MODERATE NA 0.51", "M3a M3b M4a M4b"),
        ("synonymous_variant 0 NA LOW NA NA", "SYN"),
    ]
    rows, roles, dosages = [], {}, {}
    bed = (root / "example_3chr.bed").read_bytes()
    check(bed[:3] == bytes([108, 27, 1]), "Expected variant-major PLINK BED")
    max_log_error = 0.
    for row in (root / "example_3chr.bim").read_text().splitlines()[:60]:
        chrom, name, _, position, *_ = row.split()
        props, labels = patterns[len(rows) % len(patterns)]
        # All selected genotypes are observed in this anonymous simulated panel.
        start = 3 + len(rows) * 125
        codes = [(v >> shift) & 3 for v in bed[start:start+125] for shift in (0, 2, 4, 6)]
        check(1 not in codes and len(codes) == 500, "Unexpected missing calls in simulation")
        dosages[name] = [{0: 2, 2: 1, 3: 0}[v] for v in codes]
        rows.append([name, "SET"+chrom, chrom, position, *props.split(), "NA"])
        roles[name] = ('SET'+chrom, labels.split())
    build(a, root, "fixture", rows, ["--bins", "0.5"])
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    if os.name == "nt":
        env["PATH"] = str(a.cygwin_bin) + os.pathsep + env["PATH"]

    def execute(cmd):
        proc = subprocess.run([a.regenie, *cmd], env=env, cwd=root, timeout=120, capture_output=True)
        check(proc.returncode == 0, (proc.stdout[-500:], proc.stderr[-500:]))
        return proc.stdout.decode().strip()

    check(execute(["--version"]) == "v4.1.3", "Use REGENIE 4.1.3")
    common = ["--bed", "example_3chr", "--phenoFile", "phenotype.txt", "--covarFile", "covariates.txt",
              "--covarColList", "V1,V2,V3", "--phenoColList", "Y1", "--threads", "1", "--seed", "17",
              "--bsize", "100", "--par-region", "hg19", "--qt"]
    execute(["--step", "1", *common, "--cv", "5", "--lowmem", "--lowmem-prefix", "lowmem",
             "--use-relative-path", "--out", "fit"])
    for prefix, label in [("", "burden"), ("syn-", "control")]:
        execute(["--step", "2", *common, "--pred", "fit_pred.list", "--minMAC", "1",
                 "--set-list", f"fixture/{prefix}sets.txt", "--anno-file", f"fixture/{prefix}annotations.txt",
                 "--mask-def", f"fixture/{prefix}masks.txt", "--aaf-bins", "0.5", "--build-mask", "max",
                 "--write-mask-snplist", "--strict-check-burden", "--out", label])
        observed = {}
        for line in (root / (label + "_masks.snplist")).read_text().splitlines():
            key, chrom, pos, members = line.split()
            gene, mask, _ = key.split(".", 2)
            expected = {v for v, (g, labels) in roles.items() if g == gene and mask in labels}
            check(mask in ({"SYN"} if prefix else {"M1", "M2", "M3a", "M3b", "M4a", "M4b"}), key)
            check(len(members.split(",")) == len(expected) and set(members.split(",")) == expected, key)
            collapsed = [max(calls) for calls in zip(*(dosages[v] for v in expected), strict=True)]
            observed[key] = sum(collapsed)/(2*len(collapsed))
        results = (root / (label + "_Y1.regenie")).read_text().splitlines()[2:]
        check({line.split()[2] for line in results} == observed.keys(), "Association mask ID mismatch")
        check(len(results) == len(observed) == (2 if prefix else 12), "Missing or extra mask")
        for line in results:
            fields = line.split()
            check(fields[6:8] == ["500", "ADD"] and all(math.isfinite(float(v)) for v in fields[8:12]), line)
            check(float(fields[5]) == observed[fields[2]], "Independent max-mask frequency mismatch")
            err = abs(float(fields[11]) + math.log10(math.erfc(math.sqrt(float(fields[10])/2))))
            check(err < 1e-5, "Reported chi-square tail mismatch")
            max_log_error = max(max_log_error, err)
    return {"status": "completed", "version": "4.1.3", "sha256": sha(a.regenie),
            "fixtures": FIXTURES, "genotyped_samples": 500, "synthetic_pairs": 60,
            "burden_association_rows": 12, "synonymous_association_rows": 2,
            "exact_max_mask_frequencies": 14, "max_abs_log10p_roundtrip_error": max_log_error,
            "set_memberships_checked": sum(len(masks) for gene, masks in roles.values())}


URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12513840.1/41588_2025_2355_MOESM4_ESM.xlsx"
PIN = "9d98d479da85d937465cef5018081e7e3e20fe569dd450b9eb2686f589ee50cf"
EXE_PIN = "f5436f32547184fbfbd80e1b2bb484003ab37208442e6a0c9c8ddc848cd92b76"


def public_rows(a, root):
    with urllib.request.urlopen(URL, timeout=120) as response:
        data = response.read(40_000_000)
    check(hashlib.sha256(data).hexdigest() == PIN, "R010 workbook SHA-256 changed")
    book = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True, keep_links=False)
    try:
        strongest = Counter(r[8] for r in book["ST8"].iter_rows(min_row=4, values_only=True))
        all_rows = list(book["ST9"].iter_rows(min_row=4, values_only=True))
    finally:
        book.close()
    check(sum(strongest.values()) == 3709 and len(all_rows) == 4131, "Changed publication tables")
    check({x.split(".", 1)[0] for x in strongest} == {"M1", "M2", "M3a", "M3b", "M4a", "M4b"}
          and {x.split(".", 1)[1] for x in strongest} == {"0.005", "5e-05", "singleton"}, "ST8 labels")
    # Table 9 reports no LOFTEE or VEP HIGH flags. Only the mutually exclusive
    # missense and synonymous controls have the required fields for this replay.
    unique = {}
    for r in all_rows:
        if r[18] not in {"missense_variant", "synonymous_variant"}:
            continue
        cadd = Decimal(r[19])
        revel = None if r[21] == "-" else Decimal(r[21])
        signature = (r[17], r[3], r[4], r[18], cadd, revel, Decimal(str(r[7])))
        check(unique.setdefault(r[0], signature) == signature, "Inconsistent repeated Table 9 variant")
    check(len(unique) == 200, "Unexpected number of distinct candidates")
    rows, expected, freq = [], {}, {}
    for name, (gene, chrom, pos, term, cadd, revel, maf) in unique.items():
        syn = term == "synonymous_variant"
        check(maf <= Decimal("0.5"), "Effect allele is not minor")
        rows.append([name, gene, chrom, pos, term, 0, "NA", "LOW" if syn else "MODERATE",
                     cadd, "NA" if revel is None else revel, maf])
        if syn:
            masks = {"SYN"}
        else:
            masks = {"M3b", "M4b"}
            if cadd > 20 or (revel is not None and revel > Decimal("0.5")):
                masks.update({"M3a", "M4a"})
        expected[name, gene] = masks
        freq[name] = maf
    product = build(a, root, "published", rows, ["--missing-scores", "exclude"])
    observed = defaultdict(set)
    for prefix in ("", "syn-"):
        mapping = {}
        for line in (product / (prefix + "masks.txt")).read_text().splitlines():
            mask, tags = line.split()
            for tag in tags.split(","):
                mapping.setdefault(tag, set()).add(mask)
        assigned = set()
        for line in (product / (prefix + "annotations.txt")).read_text().splitlines():
            name, gene, tag = line.split()
            check((name, gene) not in assigned, "Duplicate assignment")
            assigned.add((name, gene))
            observed[name, gene].update(mapping[tag])
        listed = set()
        for line in (product / (prefix + "sets.txt")).read_text().splitlines():
            gene, chrom, pos, members = line.split()
            names = members.split(",")
            check(all(str(unique[n][1]) == chrom for n in names) and
                  int(pos) == min(unique[n][2] for n in names), "Set position mismatch")
            listed.update((n, gene) for n in names)
        check(assigned == listed, "Set and annotation mismatch")
    check(expected == observed, "Public projection membership mismatch")
    bins = Counter()
    with (product / "membership.tsv").open(encoding="utf8", newline="") as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    check(len(records) == len(unique), "Missing audit rows")
    for r in records:
        limits = [str(x) for x in (Decimal("0.00005"), Decimal("0.005")) if freq[r["id"]] <= x]
        check(r["preview_bins"] == ",".join(limits), "Frequency bin mismatch")
        bins.update(limits)
    return {"source": URL, "sha256": PIN, "strongest_masks": strongest,
            "ST9_records": len(all_rows), "ST9_unique": len({r[0] for r in all_rows}),
            "replayed_distinct": len(rows), "missing_missense_revel": sum(
                v[3] == "missense_variant" and v[5] is None for v in unique.values()),
            "mask_counts": Counter(m for kinds in expected.values() for m in kinds), "preview_bins": bins}


def main():
    p = argparse.ArgumentParser()
    for field in ("source", "java", "jar", "out"):
        p.add_argument("--" + field, type=lambda s: Path(s).absolute(), required=True)
    p.add_argument("--regenie", type=lambda s: Path(s).absolute())
    p.add_argument("--cygwin-bin", type=Path, default=Path("C:/cygwin64/bin"))
    p.add_argument("--fixtures", type=Path, default=Path(__file__).resolve().parents[3] /
                   "src/test/resources/regenie")
    a = p.parse_args()
    check(not a.out.exists(), "Choose a new output JSON")
    if a.regenie is None:
        local = a.source.parent.parent / "literature-review/regenie-runtime/source/regenie-4.1.3/regenie.exe"
        if local.is_file() and sha(local) == EXE_PIN:
            a.regenie = local
    report = {"jar_sha256": sha(a.jar)}
    with tempfile.TemporaryDirectory(dir=a.source) as scratch:
        root = Path(scratch)
        report["published_subset"] = public_rows(a, root)
        build(a, root, "absent", None, code=3)
        build(a, root, "invalid", [], ["--bins", "0.1,0.01"], code=2)
        report["diagnostics"] = {"absent": 3, "invalid": 2}
        if a.regenie and a.regenie.is_file():
            report["upstream"] = original(a, root)
        else:
            print("SKIP3. Supply --regenie with a working REGENIE 4.1.3 executable for the synthetic test.")
            report["upstream"] = {"status": "skipped", "reason": "REGENIE executable unavailable"}
    check(sha(a.jar) == report["jar_sha256"], "JAR changed")
    with a.out.open("x", encoding="utf8") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print("Verified public projection.", report["published_subset"]["mask_counts"])
    print("Synthetic REGENIE comparison", report["upstream"]["status"])
    if report["upstream"]["status"] == "skipped":
        raise SystemExit(3)


if __name__ == "__main__":
    main()
