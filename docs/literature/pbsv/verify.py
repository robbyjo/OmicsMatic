"""Check pbsv paper releases with synthetic single-sample BAMs and direct Linux calls."""

import argparse, csv, gzip, hashlib, json, shutil, subprocess, tempfile
from pathlib import Path

PINS = {
    "2.8.0": "d9f97b72c3d923fbcc4c882d79a998929ca70338955651ba6aed396ebb93b052",
    "2.9.0": "3daf41d28f5d0063f68c49ce790ab17b648f1d2459122f5c13704598342db97c",
    "2.11.0": "01d83ec77ce40a5416b2a591f98090c51870b25d66650eccc7d7c493e1da5ae6",
}


def fixture(d, has_sv=True, mode="hifi"):
    import random

    rng = random.Random(7782)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    seq = dna(16000)
    sample = "TEST"
    movie = "m64000_191218_000000"
    rg = "abcddcba"
    ref = d / "test.fa"
    ref.write_text(">chr1\n" + "\n".join(seq[i : i + 70] for i in range(0, len(seq), 70)) + "\n")
    (d / "test.bed").write_text("chr1\t6100\t6160\n")
    ins = dna(82)
    with (d / "test.sam").open("w") as f:
        f.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:16000\n")
        f.write(
            "@RG\tID:"
            + rg
            + "\tSM:"
            + sample
            + "\tPL:PACBIO\tPU:"
            + movie
            + "\tDS:READTYPE:"
            + ("CCS" if mode == "hifi" else "SUBREAD")
            + "\n"
        )
        for i in range(24):
            offset = 200 + i * 7
            alt = has_sv and i % 3 != 0
            read = seq[offset:4000] + (seq[4090:8900] + ins if alt else seq[4000:8900]) + seq[8900:14700]
            cigar = f"{4000 - offset}=90D4810=82I5800=" if alt else f"{14700 - offset}="
            name = movie + "/" + str(i + 1) + ("/ccs" if mode == "hifi" else "/0_" + str(len(read)))
            f.write(
                "\t".join(
                    [
                        name,
                        str(16 if i % 2 else 0),
                        "chr1",
                        str(offset + 1),
                        "60",
                        cigar,
                        "*",
                        "0",
                        "0",
                        read,
                        "I" * len(read),
                        "RG:Z:" + rg,
                        "NM:i:" + ("172" if alt else "0"),
                    ]
                )
                + "\n"
            )
    for cmd in [
        ["samtools", "faidx", "test.fa"],
        ["samtools", "view", "-b", "-o", "test.bam", "test.sam"],
        ["samtools", "index", "test.bam"],
    ]:
        subprocess.run(cmd, cwd=d, check=True)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def run(cmd, cwd, expected=0):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, timeout=120)
    if r.returncode != expected:
        raise RuntimeError((Path(cmd[0]).name, expected, r.returncode, r.stderr[-700:]))
    return r.stderr


def table(path):
    with path.open() as f:
        return list(csv.reader(f, delimiter="\t"))


def canonical(path):
    rows = path.read_bytes().splitlines(keepends=True)
    check(sum(line.startswith(b"##fileDate=") for line in rows) == 1, "Date field count")
    return b"".join(line for line in rows if not line.startswith(b"##fileDate="))


def files(d):
    return {p.name: sha(p) for p in d.iterdir() if p.is_file()}


def direct(path, source, exe, mode, bed):
    for a, b in [
        ("test.fa", "reference.fa"),
        ("test.fa.fai", "reference.fa.fai"),
        ("test.bam", "reads.bam"),
        ("test.bam.bai", "reads.bam.bai"),
        ("test.bed", "repeats.bed"),
    ]:
        shutil.copyfile(source / a, path / b)
    preset = ["--hifi"] if mode == "hifi" else []
    extra = ["--tandem-repeats", "repeats.bed"] if bed else []
    run([exe, "discover", *preset, *extra, "reads.bam", "reads.svsig.gz"], path)
    run([exe, "call", *preset, "-j", "1", "reference.fa", "reads.svsig.gz", "calls.vcf"], path)


def trial(args, run_dir, version, exe, mode, events, bed):
    source = run_dir / "input sample"
    source.mkdir()
    fixture(source, events, mode)
    before = files(source)
    original = run_dir / "original"
    original.mkdir()
    direct(original, source, exe, mode, bed)
    dest = run_dir / "audited result"
    cmd = [
        args.java,
        "-jar",
        args.jar,
        "pbsv",
        "call",
        "--bam",
        source / "test.bam",
        "--reference",
        source / "test.fa",
        "--expected-version",
        version,
        "--executable",
        exe,
        "--reads",
        mode,
        "--no-config",
    ]
    if bed:
        cmd.extend(["--tandem-repeats", source / "test.bed"])
    err = run(cmd + ["--out", dest], run_dir)
    count = 2 if events else 0
    status = "completed" if events else "NO_RESULT"
    check(
        json.loads((dest / "analysis-status.json").read_text()) == dict(status=status, exit_code=0),
        "Run status",
    )
    if not events:
        check(b"NO_RESULT" in err, "No empty-call warning")
    if not bed:
        check(b"WARNING" in err, "No repeat warning")
    calls = canonical(original / "calls.vcf")
    check(calls == canonical(dest / "calls.vcf"), "VCF differs beyond timestamp")
    sig = gzip.decompress((original / "reads.svsig.gz").read_bytes())
    check(sig == gzip.decompress((dest / "reads.svsig.gz").read_bytes()), "Signature bytes differ")
    lines = [s for s in sig.splitlines() if not s.startswith(b"#")]
    summary = table(dest / "summary.tsv")
    check(summary[1:] == [[version, mode, "TEST", str(len(lines)), str(count)]], "Incorrect summary")
    raw = [s.split("\t") for s in calls.decode().splitlines() if not s.startswith("#")]
    rows = table(dest / "variants.tsv")
    check(len(raw) == len(rows) - 1 == count and len(rows[0]) == 16, "Count or layout")
    for i, (r, t) in enumerate(zip(raw, rows[1:])):
        check(r == t[:10], "Original columns changed")
        expected = [["DEL", "4090", "-90"], ["INS", "8900", "82"]][i]
        check(t[10:] == expected + ["0/1", "24", "8,16"], "Unexpected event or genotype " + repr(t[10:]))
        check(
            r[0] == "chr1" and r[1] == ["4000", "8900"][i] and r[6] == "PASS",
            "Unexpected coordinates or filter",
        )
    saved = files(dest)
    run(cmd + ["--out", dest], run_dir, 2)
    check(files(dest) == saved, "Destination changed")
    if events and mode == "hifi":
        bad = run_dir / "incorrect.fai"
        bad.write_text((source / "test.fa.fai").read_text().replace("16000", "15999"))
        other = next(v for v in PINS if v != version)
        for label, code in [("index", 2), ("version", 2), ("missing", 3)]:
            path = run_dir / label
            control = cmd.copy()
            if label == "index":
                control.extend(["--fai", bad])
            elif label == "version":
                control[control.index("--expected-version") + 1] = other
            else:
                control.extend(["--bam-index", run_dir / "absent.bai"])
            err = run(control + ["--out", path], run_dir, code)
            marker = "FAIL2" if code == 2 else "SKIP3"
            check(
                marker.encode() in err and marker in (path / "WARNINGS.md").read_text(),
                "Missing error advice",
            )
            check(
                json.loads((path / "analysis-status.json").read_text())
                == dict(status="failed" if code == 2 else "skipped", exit_code=code),
                "Control status",
            )
            check(
                not any(
                    (path / f).exists()
                    for f in ["reads.svsig.gz", "calls.vcf", "variants.tsv", "summary.tsv", "run"]
                ),
                "Partial output",
            )
    check(files(source) == before, "Source file changed")
    return dict(
        records=count,
        status=status,
        signature_rows=len(lines),
        vcf_without_date_sha256=hashlib.sha256(calls).hexdigest(),
        decompressed_signature_sha256=hashlib.sha256(sig).hexdigest(),
        table_sha256=sha(dest / "variants.tsv"),
        collision_preserved=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["jar", "java", "v28", "v29", "v211", "out"]:
        parser.add_argument("--" + key, type=lambda v: Path(v).resolve(), required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Select a new output JSON")
    report = dict(jar_sha256=sha(args.jar), executables={}, trials={})
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as t:
        for version, exe in [("2.8.0", args.v28), ("2.9.0", args.v29), ("2.11.0", args.v211)]:
            check(sha(exe) == PINS[version], "Unexpected release " + version)
            report["executables"][version] = sha(exe)
            scenarios = [("hifi", True, True), ("hifi", False, False)]
            if version == "2.9.0":
                scenarios.append(("clr", True, False))
            for mode, events, bed in scenarios:
                key = version + "-" + mode + ("-events" if events else "-empty")
                d = Path(t) / key
                d.mkdir()
                report["trials"][key] = trial(args, d, version, exe, mode, events, bed)
            check(sha(exe) == PINS[version], "Release changed")
    check(sha(args.jar) == report["jar_sha256"], "Package changed")
    report["per_release_controls"] = {
        "wrong_fai": "FAIL2",
        "release_mismatch": "FAIL2",
        "missing_index": "SKIP3",
    }
    with args.out.open("x") as f:
        json.dump(report, f, sort_keys=True, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
