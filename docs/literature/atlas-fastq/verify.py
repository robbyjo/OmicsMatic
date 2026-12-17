"""Independent Linux checks for R046 archive imports using synthetic, nonparticipant data."""

import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

# Original Linux x86-64 distributions cited in atlas-fastq.md.
DIGESTS = {
    "bamtofastq": "8813c85c8ca995d18d5a3141ca009d2f09773e5a7f80fbc1c2fc03f1126d3987",
    "fastq-dump": "90119b83f55941adf9d1d603d13043139046ca029f5f33e3adf587ab116cfbd9",
    "fastq-dump-orig.2.11.0": "03c3f88098e24c72f3e806f5f08a527df3563740145eda6025c3e40b84f88d91",
    "latf-load": "5fc92f2eb92ac60990dfbd99a0075e2bd3c5b17dac96094877248d05b8d12d35",
    "kar": "9596ebc0562bfe30d25a4161c838d70cb798f9c7eddae9f9ba4bcde4969523e8",
}


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def run(cmd, expect=0):
    result = subprocess.run([str(x) for x in cmd], capture_output=True, timeout=120)
    if result.returncode != expect:
        raise ValueError(
            (Path(cmd[0]).name, result.returncode, result.stdout[-320:], result.stderr[-500:])
        )
    return result


def fixture(d, tools, samtools):
    d.mkdir()
    # Artificial nonparticipant records with different contents on each side.
    names = ["ATLAS:1:DUMMY:1:1:1:" + str(i) for i in range(1, 5)]
    first = ["ACGT" * 6 + "AA", "CAGT" * 6 + "GT", "TGCA" * 6 + "CC", "GTCA" * 6 + "GC"]
    second = ["AACTT" * 7, "ACTGT" * 6, "GGTAA" * 8, "CAAGG" * 7]
    one, two = d / "first.fq", d / "second.fq"
    for i, (p, seq) in enumerate([(one, first), (two, second)], 1):
        p.write_text(
            "".join(
                "@" + n + " " + str(i) + ":N:0:0\n" + s + "\n+\n" + "I" * len(s) + "\n"
                for n, s in zip(names, seq)
            ),
            encoding="ascii",
        )
    db = d / "paired"
    run(
        [
            tools / "latf-load",
            "-p",
            "ILLUMINA",
            "-q",
            "PHRED_33",
            "--cache-size",
            "32",
            "--max-err-pct",
            "0",
            "-o",
            db,
            one,
            two,
        ]
    )
    run([tools / "kar", "-c", d / "paired.sra", "-d", db])
    bam = d / "example.bam"
    sam = d / "example.sam"
    header = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:Atlas:1\tSM:Atlas\n@CO\t10x_bam_to_fastq:R1(CR:CY,UR:UY)\n@CO\t10x_bam_to_fastq:R2(SEQ:QUAL)\n@CO\t10x_bam_to_fastq:I1(BC:QT)\n"

    def samrow(n, a, b):
        return (
            "\t".join(
                [
                    n,
                    "4",
                    "*",
                    "0",
                    "0",
                    "*",
                    "*",
                    "0",
                    "0",
                    b,
                    "I" * len(b),
                    "RG:Z:Atlas:1",
                    "CR:Z:" + a[:16],
                    "CY:Z:" + "I" * 16,
                    "UR:Z:" + a[16:],
                    "UY:Z:" + "I" * 10,
                    "BC:Z:ACTG",
                    "QT:Z:IIII",
                ]
            )
            + "\n"
        )

    sam.write_text(header + "".join(samrow(*r) for r in zip(names, first, second)), encoding="ascii")
    run([samtools, "view", "-b", "--no-PG", "-o", bam, sam])
    return first, second


def verify(args, d):
    tools = args.toolkit
    originals = {name: args.bamtofastq if name == "bamtofastq" else tools / name for name in DIGESTS}
    check(
        all(sha(p) == DIGESTS[n] for n, p in originals.items()), "Check Linux tool versions and checksums"
    )
    # Subprocesses use this disposable working directory even if a tool writes a default log.
    os.chdir(d)
    first, second = fixture(d / "input", tools, args.samtools)
    jar = sha(args.jar)
    enc = {"jar_sha256": jar, "upstream_sha256": DIGESTS, "modes": {}, "controls": {}}
    for mode in ("bam", "sra"):
        bam = mode == "bam"
        exe = args.bamtofastq if bam else tools / "fastq-dump-orig.2.11.0"
        src = d / "input" / ("example.bam" if bam else "paired.sra")
        initial = sha(src)
        dest, ref = d / ("result " + mode), d / ("original " + mode)
        run(
            [exe, "--nthreads=1", src, ref]
            if bam
            else [exe, "--split-files", "--gzip", "--outdir", ref, src]
        )
        cli = [args.java, "-jar", args.jar, "atlas-fastq", mode, "--input", src, "--no-config"]
        correct = [*cli, "--executable", exe, "--r1-bases", "26", "--out", dest]
        run(correct)
        status = json.loads((dest / "analysis-status.json").read_text())
        check(status == {"status": "completed", "exit_code": 0}, "Incorrect completion status")
        with (dest / "files.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        expected = {"R1": first, "R2": second}
        if bam:
            expected["I1"] = ["ACTG"] * 4
        check(
            {r["read"] for r in rows} == set(expected) and len(rows) == len(expected),
            "Unexpected read layout",
        )
        result = dest / "fastq"
        files = {r["file"] for r in rows}
        for path in (ref, result):
            check(
                {p.relative_to(path).as_posix() for p in path.rglob("*") if p.is_file()} == files,
                "File list differs from direct conversion",
            )
        for r in rows:
            file = result / r["file"]
            data = gzip.decompress(file.read_bytes())
            check(data == gzip.decompress((ref / r["file"]).read_bytes()), "Decompressed bytes differ")
            lines = data.decode("ascii").splitlines()
            values = expected[r["read"]]
            lengths = list(map(len, values))
            check(len(lines) == 16 and lines[1::4] == values, "Synthetic sequences or order differ")
            check(lines[3::4] == ["I" * n for n in lengths], "Quality strings differ")
            check(
                sha(file) == r["sha256"]
                and int(r["records"]) == 4
                and [int(r["min_length"]), int(r["max_length"])] == [min(lengths), max(lengths)],
                "Incorrect file summary",
            )
        before = {p: sha(p) for p in dest.rglob("*") if p.is_file()}
        run(correct, 2)
        check(before == {p: sha(p) for p in dest.rglob("*") if p.is_file()}, "Existing results changed")
        enc["controls"][mode + "_collision"] = 2
        wrong = tools / "fastq-dump-orig.2.11.0" if bam else args.bamtofastq
        for name, runtime, width, rc in (
            ("missing", d / "absent", "26", 3),
            ("wrong", wrong, "26", 2),
            ("width", exe, "27", 2),
        ):
            key = mode + "_" + name
            out = d / key
            proc = run([*cli, "--executable", runtime, "--out", out, "--r1-bases", width], rc)
            marker = "SKIP3" if rc == 3 else "FAIL2"
            check(
                marker in (out / "WARNINGS.md").read_text() and marker.encode() in proc.stderr,
                "Missing diagnostic",
            )
            check(
                json.loads((out / "analysis-status.json").read_text())["exit_code"] == rc, "Exit mismatch"
            )
            check(
                not any((out / p).exists() for p in ("fastq", "files.tsv", "summary.tsv", "pending")),
                "Partial files published",
            )
            enc["controls"][key] = rc
        if bam:
            empty = d / "empty.bam"
            run([args.samtools, "view", "--no-PG", "-H", "-b", "-o", empty, src])
            out = d / "no-results"
            run(
                [
                    args.java,
                    "-jar",
                    args.jar,
                    "atlas-fastq",
                    mode,
                    "--input",
                    empty,
                    "--no-config",
                    "--executable",
                    exe,
                    "--out",
                    out,
                ]
            )
            check(
                json.loads((out / "analysis-status.json").read_text())["status"] == "NO_RESULT"
                and not (out / "fastq").exists(),
                "Empty BAM handling",
            )
            enc["controls"]["empty_bam"] = "NO_RESULT"
        elif args.launcher:
            driver = tools / "fastq-dump"
            launched = d / "driver"
            run([*cli, "--executable", driver, "--out", launched, "--r1-bases", "26"])
            for f in files:
                check(
                    gzip.decompress((ref / f).read_bytes())
                    == gzip.decompress((launched / "fastq" / f).read_bytes()),
                    "Launcher outputs differ",
                )
            enc["controls"]["configured_launcher"] = "identical"
        check(sha(src) == initial, "Original input changed")
        enc["modes"][mode] = {
            "pairs": 4,
            "files": len(files),
            "all_decompressed_bytes_equal": True,
            "all_fields_checked": True,
            "source_preserved": True,
        }
    check(sha(args.jar) == jar, "JAR changed")
    return enc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "java", "toolkit", "bamtofastq", "samtools", "out"):
        parser.add_argument("--" + name, type=lambda x: Path(x).absolute(), required=True)
    parser.add_argument(
        "--launcher", action="store_true", help="Also verify a configured fastq-dump launcher"
    )
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Select a new output JSON")
    cwd = Path.cwd()
    with tempfile.TemporaryDirectory(dir=cwd) as scratch:
        try:
            result = verify(args, Path(scratch))
        finally:
            os.chdir(cwd)
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
