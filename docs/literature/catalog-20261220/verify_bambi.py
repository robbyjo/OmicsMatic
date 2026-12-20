#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare bambi CRAM output and independent Java barcode assignments on artificial reads."""
import argparse
import csv
import datetime
import hashlib
import json
from pathlib import Path
import runpy
import shutil
import subprocess
import tempfile
from collections import Counter

FIXTURE = Path(__file__).with_name("verify_bambi_i2b.py")
generate = runpy.run_path(str(FIXTURE))["generate"]
VERSIONS = ("0.11.1", "0.11.2", "0.12.0", "0.12.1", "0.12.2", "0.13.1", "0.14.0")


def sha(path):
    with path.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def command(root, args, expected=0):
    p = subprocess.run(args, cwd=root, timeout=120, capture_output=True, text=True)
    assert p.returncode == expected, (args, p.returncode, p.stderr[-1000:])
    return p


def decoded(root, samtools, cram):
    command(root, [samtools, "quickcheck", "-u", cram])
    results = command(root, [samtools, "view", "-h", "--no-PG", cram])
    records, groups = [], {}
    for text in results.stdout.splitlines():
        row = text.split("\t")
        if row[0] == "@RG":
            fields = dict(v.split(":", 1) for v in row[1:])
            name = fields.pop("ID")
            if "DT" in fields:
                fields["DT"] = datetime.datetime.fromisoformat(fields["DT"]).timestamp()
            assert name not in groups
            groups[name] = fields
        if not text.startswith("@"):
            records.append(row[:11] + sorted(row[11:]))
    assert records and groups
    return records, groups


def barcode_file(path, codes):
    with path.open("w", newline="") as f:
        f.write("barcode_sequence\tbarcode_name\tlibrary_name\tsample_name\tdescription\n")
        for i, code in enumerate(codes, 1):
            f.write(f"{code}\tB{i}\tlib{i}\tsample{i}\tbatch{i}\n")


def tagged(root, observed):
    path = root / "tagged.sam"
    with path.open("w") as f:
        f.write("@HD\tVN:1.6\tSO:unsorted\n@RG\tID:pool\tSM:pool\tLB:lib\tPU:flowcell\tDS:pool\n")
        for i, (bc, qt) in enumerate(observed):
            for flag, seq in [(77, "ACGTACGT"), (141, "NNGCGTAA")]:
                tags = "\tRG:Z:pool"
                if flag == 77:
                    tags += f"\tBC:Z:{bc}\tQT:Z:{qt}"
                f.write(f"q{i}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{seq}\tABCDEFGH{tags}\n")
    return path


def verify(root, paths, version):
    exe, samtools = paths["upstream"], paths["samtools"]
    base = [paths["java"], "-jar", paths["jar"], "bambi"]
    sheet = root / "tags.tsv"
    cases = {}
    intensity = generate(root)
    ext = ["--executable", exe]
    run = ["--intensities", intensity, "--lane", "1"]
    bc = ["--barcodes", sheet]

    def java(name, args, code=0):
        target = root/name
        p = command(root, [*base, *args, "--edition", version, "--out", target, "--no-log", "--no-config"], code)
        status = json.loads((target / "analysis-status.json").read_bytes())
        assert status == dict(exit_code=code, status={0:"completed", 2:"failed", 3:"skipped"}[code])
        message = (target/"WARNINGS.md").read_text()
        if code:
            issue = "SKIP3" if code == 3 else "FAIL2"
            assert issue in message and issue in p.stderr
            assert {a.name for a in target.iterdir()} == {"WARNINGS.md", "analysis-status.json", "manifest.yaml"}
            cases[name] = status
        return target

    def check(name, original, target, answers):
        observed = decoded(root, samtools, target/"reads.cram")
        assert original[0] == observed[0], (name, original[0][:2], observed[0][:2])
        assert original[1] == observed[1], (name, original[1], observed[1])
        calls = []
        for row in observed[0]:
            rg, = [v for v in row[11:] if v.startswith("RG:Z:")]
            calls.append(rg.rsplit("#", 1)[-1])
        assert calls == [k for k in answers for _ in range(2)], (name, calls)
        with (target/"assignments.tsv").open() as f:
            table = {x["barcode_name"]:int(x["templates"]) for x in csv.DictReader(f, delimiter="\t")}
        assert table == {k:Counter(answers)[k] for k in ("B1","B2","0")}, table
        if "0" in answers:
            assert "#0" in (target/"WARNINGS.md").read_text()
        signature = json.dumps(observed, sort_keys=True).encode()
        cases[name] = dict(status="completed", records=len(calls), templates=table,
                           decoded_sha256=hashlib.sha256(signature).hexdigest())

    def reference(name, source, flags):
        path = root / (name+".cram")
        r = command(root, [exe, "decode", "-i", source, "-b", sheet, "--output-fmt", "cram", "-o", path, *flags])
        assert not r.stderr.strip(), r.stderr
        return decoded(root, samtools, path)

    barcode_file(sheet, ["ACGT","TGCA"])
    for retain in (False, True):
        name = "all" if retain else "pf"
        original_bam = root / (name+".bam")
        command(root, [exe, "i2b", "-i", intensity, "-l", "1", "-o", original_bam, "-t", "4",
                       *(["--no-filter"] if retain else [])])
        original = reference(name, original_bam, [])
        answers = ["B1","B2","B2","B1"] if retain else ["B1","B2","B1"]
        dest = java(name, ["run", *run, *bc, *ext, "--no-filter", str(retain).lower()])
        assert not (dest/"reads.bam").exists()
        check(name, original, dest, answers)
        name += "_native"
        check(name, original, java(name, ["decode", "--input", original_bam, *bc]), answers)

    trials = [
        ("mismatch", ["ACGT","TGCA"], [("ACGT","IIII"), ("ACGA","IIII"), ("NNNN","IIII"),
                                    ("NGCA","IIII"), ("GATT","IIII")], [], ["B1","B1","0","B2","0"]),
        ("tie", ["ACGT","ACTA"], [("ACGA","IIII"), ("ACGT","IIII"), ("ACTA","IIII")],
         [], ["0","B1","B2"]),
        ("quality", ["ACGT","TGCA"], [("TGCA","IIII"), ("AATT","I00I"), ("ACGT","0000")],
         ["--convert-low-quality"], ["B2","B1","0"]),
        ("dual", ["ACGT-TT","TGCA-CC"], [("ACGT-TT","IIII II"), ("TGCA-AC","IIII II"),
                                         ("TGCA-TT","IIII II"), ("NNNN-NN","IIII II")],
         [], ["B1","B2","0","0"]),
    ]
    for name, codes, observations, flags, answers in trials:
        source = tagged(root, observations)
        barcode_file(sheet, codes)
        expected = reference(name, source, flags)
        options = [*flags, "true"] if flags else []
        for engine in ("upstream","native"):
            key = name + "_" + engine
            target = java(key, ["decode","--engine",engine,"--input",source,*bc,*options,
                                *(ext if engine=="upstream" else [])])
            check(key, expected, target, answers)
    java("missing_exe", ["run", *run, *bc, "--executable", root/"absent"], 3)
    java("missing_run", ["i2b", "--intensities", root/"absent", "--lane", "1", *ext], 3)
    java("broken_exe", ["run", *run, *bc, "--executable", "/bin/false"], 2)
    java("wrong_version", ["run", *run, *bc, "--executable", "/bin/true"], 2)
    return cases


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", choices=VERSIONS, required=True)
    p.add_argument("--java", required=True)
    for key in ("jar","upstream","out"):
        p.add_argument("--"+key, type=Path, required=True)
    a = p.parse_args()
    paths = dict(java=Path(shutil.which(a.java)).resolve(), jar=a.jar.resolve(strict=True),
                 verifier=Path(__file__), fixture=FIXTURE, upstream=a.upstream.resolve(strict=True),
                 samtools=Path(shutil.which("samtools")).resolve())
    hashes = {k+"_sha256":sha(path) for k,path in paths.items()}
    with tempfile.TemporaryDirectory(prefix="bambi-test-") as temp:
        root = Path(temp)
        version = command(root,[paths["upstream"],"--version-only"]).stdout.strip()
        assert version.startswith(a.version+"+htslib-")
        cases = verify(root,paths,a.version)
    assert hashes == {k+"_sha256":sha(path) for k,path in paths.items()}
    with a.out.open("x") as f:
        json.dump(dict(status="verified", edition=a.version, runtime=version, cases=cases, **hashes),
                  f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
