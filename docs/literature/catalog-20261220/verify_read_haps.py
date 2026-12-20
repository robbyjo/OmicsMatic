# SPDX-License-Identifier: GPL-3.0-or-later
"""R047 read_haps paired-read QC comparison on a synthetic human chr20 fragment.

Run on Linux with samtools, bgzip and tabix on PATH. --upstream must contain
the pinned read_haps.cc and an already built read_haps executable. No study
reads or population marker lists are used. The default one-operation CIGAR
mode does not use reference bases in the comparison.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


COMMIT = "763b74eb5b6feabe60819a03841565b473f49a4d"
SOURCE = "50157cf7ecd4d5c1e67fde02ad8fbe26327b151b91d0f05c7682722f4005f5d8"
PAIRS = "chrom first second parity nonparity error included".split()
SUMMARY = ("SNP_PAIRS ERROR_PAIRS DOUBLE_ERROR_PAIR_COUNT DOUBLE_ERROR_FRACTION "
           "REL_ERROR_FRACTION NONSENSE_FRACTION PASS_FAIL REASON").split()
CHROM = "chr20"
BAM, VCF, MARKERS, FASTA = "x.bam", "file.vcf.gz", "positions.txt", "genome.fa"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(root, argv, code=0, stdout=subprocess.PIPE):
    p = subprocess.run(argv, cwd=root, env={**os.environ, "LC_ALL": "C", "HOME": str(root)},
                       stdout=stdout, stderr=subprocess.PIPE, timeout=90)
    assert p.returncode == code, (argv, p.returncode, p.stderr[-1000:], (p.stdout or b"")[-500:])
    return p


def make_inputs(root, tools):
    sam, bgzip, tabix = (tools[k] for k in ("samtools", "bgzip", "tabix"))
    (root / FASTA).write_text(f">{CHROM}\n" + ("A" * 60 + "\n") * 100, encoding="ascii")
    run(root, [sam, "faidx", FASTA])
    assert run(root, [sam, "faidx", FASTA, "chr20:101-140"]).stdout.splitlines()[-1] == b"A" * 40

    # Only A and the unnamed SNP at 240 qualify in the first cluster by default.
    # X and Y independently exercise the two homozygote PL bounds.
    snvs = [
        (101, "A", "C", "0/1:40,0,60"),
        (105, "hom", "C", "0/0:0,60,120"),
        (108, "backward", "C", "1/0:60,0,60"),
        (111, "unlisted", "C", "0/1:60,0,60"),
        (114, "ins", "AC", "0/1:60,0,60"),
        (117, "backwardPhased", "C", "1|0:60,0,60"),
        (120, "X", "C", "0/1:39,0,60"),
        (220, "Y", "C", "0/1:60,0,39"),
        (240, ".", "C", "0|1:60,0,40"),
        (1601, "E", "C", "0/1:60,0,60"),
        (1621, "F", "C", "0/1:60,0,60"),
        (1660, "G", "C", "0/1:60,0,60"),
        (4501, "T", "C", "0/1:60,0,60"),
        (4590, "U", "C", "0/1:60,0,60"),
    ]
    (root / MARKERS).write_text("".join(f"{CHROM}\t{pos}\n" for pos, name, _, _ in snvs
                                        if name != "unlisted"), encoding="ascii")
    header = ('##fileformat=VCFv4.2\n##contig=<ID=chr20,length=6000>\n'
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
              '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled likelihoods">\n'
              '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTH\n')
    records = "".join(f"{CHROM}\t{pos}\t{name}\tA\t{alt}\t60\tPASS\t.\tGT:PL\t{call}\n"
                      for pos, name, alt, call in snvs)
    (root / "file.vcf").write_text(header + records, encoding="ascii")
    with (root / VCF).open("xb") as f:
        run(root, [bgzip, "-c", "file.vcf"], stdout=f)
    run(root, [tabix, "-p", "vcf", VCF])
    assert run(root, [tabix, VCF, CHROM]).stdout == records.encode()

    alignments = []

    def pair(name, bases, start=101, mate=201, flags=(99, 147), mapq=(60, 60),
             qual=40, cigar="40M", overlap=False, mask=False):
        # SAM SEQ and QUAL are written in alignment orientation. Place the two
        # outer calls at the first and last covered bases of the fragment.
        span = mate + 40 - start
        for j in range(2):
            seq = list("A" * 40)
            qs = [chr(33 + qual)] * 40
            seq[-1 if j else 0] = bases[j]
            if overlap:
                idx = 0 if j else 20
                seq[idx] = "A" if j else "C"
                if mask:
                    qs[idx] = chr(33 + 20)
            pos, other = (mate, start) if j else (start, mate)
            row = (name, flags[j], CHROM, pos, mapq[j], "40M" if j else cigar, "=", other,
                   -span if j else span, "".join(seq), "".join(qs))
            alignments.append((pos, "\t".join(map(str, row)) + "\n"))

    pair("ref", "AA")
    pair("alt", "CC", qual=30)
    pair("mixed1", "AC", mapq=(60, 30))
    pair("mixed2", "CA")
    pair("nonsense", "AG")
    pair("lowqual", "CA", qual=29)
    pair("lowmapq", "AA", mapq=(29, 60))
    pair("clipped", "AA", cigar="39M1S")
    pair("improper", "AA", flags=(97, 145))
    pair("same_strand", "AA", flags=(67, 131))
    for name, bit in [("secondary", 256), ("failed", 512), ("duplicate", 1024)]:
        pair(name, "AA", flags=(99 | bit, 147 | bit))
    pair("overlap", "AC", 1601, 1621, overlap=True)
    pair("masked", "AA", 1601, 1621, overlap=True, mask=True)
    pair("tail", "AC", 4501, 4551)
    sam_header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr20\tLN:6000\n"
    body = "".join(line for _, line in sorted(alignments, key=lambda r: r[0]))
    (root / "x.sam").write_text(sam_header + body, encoding="ascii")
    run(root, [sam, "view", "--no-PG", "-b", "-o", BAM, "x.sam"])
    run(root, [sam, "quickcheck", BAM])
    run(root, [sam, "index", BAM])
    assert run(root, [sam, "view", BAM, CHROM]).stdout == body.encode()
    return [FASTA, FASTA + ".fai", VCF, VCF + ".tbi", MARKERS, BAM, BAM + ".bai", "x.sam", "file.vcf"]


def controls():
    # Fixed counts independent of either implementation. Each observation of
    # F contributes to E-F and F-G, but the F-F self-pair never counts.
    b = "chr20:240"
    middle = [("E", "F", 1, 1, 0), ("E", "G", 1, 1, 0), ("F", "G", 1, 1, 0)]
    tail = [("T", "U", 0, 1, 0)]
    base = [("A", b, 2, 2, 1)] + middle
    more = [("A", "X", 3, 2, 0), ("A", "Y", 3, 2, 0), ("A", b, 2, 2, 1),
            ("X", "Y", 5, 0, 0), ("X", b, 2, 2, 1), ("Y", b, 2, 2, 1)] + middle
    yield "default", {}, base, tail
    yield "error_equal", dict(error="0.25", npairs=3), base, tail
    yield "count_equal", dict(error="0.251", npairs=4), base, tail
    yield "pass", dict(error="0.251", npairs=3), base, tail
    yield "pl_below", dict(phred=39), more, tail
    yield "pl_above", dict(phred=41, npairs=2), middle, tail
    yield "base_below", dict(qual=29), [("A", b, 2, 3, 1)] + middle, tail
    yield "base_above", dict(qual=31), [("A", b, 1, 2, 1)] + middle, tail
    yield "map_below", dict(mapq=29), [("A", b, 3, 2, 1)] + middle, tail
    yield "map_above", dict(mapq=31), [("A", b, 2, 1, 1)] + middle, tail
    yield "window_equal", dict(window=100), base, tail
    yield "window_below", dict(window=99), middle, tail
    # A pair expires only when strictly more than window bases behind the
    # current read. The last read starts at 4551 and marker A is at 101.
    yield "one_counted", dict(window=4449), base[:1], middle + tail
    yield "all_tail", dict(window=4450), [], base + tail
    yield "no_calls", dict(qual=41), [], []


def expected_summary(included, options):
    n = len(included)
    single = sum(a > 0 and b > 0 for _, _, a, b, _ in included)
    double = sum(a > 1 and b > 1 for _, _, a, b, _ in included)
    if n:
        fractions = [double / n, sum(e / (a + b + e) for _, _, a, b, e in included) / n,
                     sum(e > 0 for _, _, _, _, e in included) / n]
    else:
        fractions = [math.nan] * 3
    # The upstream diagnostic is preserved even when n=0. No interpretable
    # fraction or QC verdict exists in that case, which is a Java no_result.
    verdict = ["FAIL", "CONTAMINATION"]
    if fractions[0] < float(options.get("error", "0.002")):
        verdict = ["PASS", "-"] if n > options.get("npairs", 10000) else ["FAIL", "READ_PAIR_COUNT"]
    return [str(n), str(single), str(double), *(format(x, ".6g") for x in fractions), *verdict]


def normalized(row):
    assert len(row) == 8, row
    values = [float(x) for x in row[3:6]]
    assert all(math.isfinite(x) or math.isnan(x) for x in values), row
    return row[:3] + [format(x, ".6g") for x in values] + row[6:]


def check_java(root, tools, name, flags, code, status, markers=MARKERS):
    target = root / name
    p = run(root, [tools["java"], "-jar", tools["jar"], "read-haps", "--input", BAM,
                   "--markers", markers, "--vcf", VCF, "--out", target, "--no-log",
                   "--no-config", *flags], code=code)
    report = json.loads((target / "analysis-status.json").read_bytes())
    assert report["status"] == status and report["exit_code"] == code, (name, report)
    warnings = (target / "WARNINGS.md").read_text(encoding="utf8")
    assert warnings.strip() and (target / "manifest.yaml").stat().st_size
    message = {2: "FAIL2", 3: "SKIP3"}.get(code)
    if message:
        assert not (target / "pairs.tsv").exists() and not (target / "summary.tsv").exists()
    elif status == "no_result":
        message = "NO_RESULT"
    if message:
        assert message in warnings and message.encode() in p.stderr, (name, warnings, p.stderr[-500:])
    return target, warnings, p.stderr


def compare(root, tools, name, options, included, tail):
    flags = [v for key, val in options.items() for v in ("--" + key, str(val))]
    upstream = run(root, [tools["read_haps"], "-p", "--fa", FASTA, *flags, BAM, MARKERS, VCF])
    assert not upstream.stderr.strip(), (name, upstream.stderr[-1000:])
    lines = [line.split() for line in upstream.stdout.decode("ascii").splitlines()]
    assert len(lines) == len(included) + len(tail) + 2 and lines[-2] == SUMMARY, (name, lines)
    counts = [list(map(str, row)) for row in included + tail]
    assert lines[:-2] == counts, (name, counts, lines[:-2])
    want = expected_summary(included, options)
    assert normalized(lines[-1]) == want, (name, want, lines[-1])

    status = "completed" if included else "no_result"
    target, warnings, stderr = check_java(root, tools, name, flags, 0, status)
    pairs = [line.split("\t") for line in (target / "pairs.tsv").read_text(encoding="utf8").splitlines()]
    expected = [[CHROM, *row, "true" if i < len(included) else "false"] for i, row in enumerate(lines[:-2])]
    assert pairs == [PAIRS, *expected], (name, expected, pairs)
    summary = [line.split("\t") for line in (target / "summary.tsv").read_text(encoding="utf8").splitlines()]
    assert len(summary) == 2 and summary[0] == SUMMARY, (name, summary)
    assert normalized(summary[1]) == normalized(lines[-1]), (name, summary[1], lines[-1])
    if not included:
        assert summary[1][3:6] == ["NaN"] * 3, (name, summary)
    for marker, required in [("TAIL", tail), ("QC FAIL", included and want[6] == "FAIL")]:
        if required:
            assert marker in warnings and marker.encode() in stderr, (name, warnings, stderr[-500:])
    return dict(options=options, status=status, exit_code=0, included=len(included), excluded_tail=len(tail),
                summary=dict(zip(SUMMARY, summary[1])), upstream_stdout_sha256=hashlib.sha256(upstream.stdout).hexdigest(),
                pairs_sha256=sha(target / "pairs.tsv"), summary_sha256=sha(target / "summary.tsv"))


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    for key in ("jar", "upstream", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose an unused report path.")
    tools = dict(verifier=Path(__file__), jar=args.jar.resolve(strict=True),
                 source=(args.upstream / "read_haps.cc").resolve(strict=True),
                 read_haps=(args.upstream / "read_haps").resolve(strict=True))
    for key in ("java", "samtools", "bgzip", "tabix"):
        exe = shutil.which(args.java if key == "java" else key)
        if not exe:
            raise SystemExit("Missing executable " + key)
        tools[key] = Path(exe).resolve()
    hashes = {k + "_sha256": sha(path) for k, path in tools.items()}
    assert hashes["source_sha256"] == SOURCE, "Expected read_haps.cc at " + COMMIT
    cases = {}
    with tempfile.TemporaryDirectory(prefix="read-haps-") as tmp:
        root = Path(tmp)
        fixtures = make_inputs(root, tools)
        data = {name: sha(root / name) for name in fixtures}
        for case in controls():
            cases[case[0]] = compare(root, tools, *case)
        (root / "invalid.txt").write_text("chr20\t101\nchr20\tbad\n", encoding="ascii")
        for name, markers, code, status in [("malformed", "invalid.txt", 2, "failed"),
                                            ("absent", "absent.txt", 3, "skipped")]:
            check_java(root, tools, name, [], code, status, markers)
            cases[name] = dict(status=status, exit_code=code)
        assert data == {name: sha(root / name) for name in fixtures}, "A QC input changed"
    assert hashes == {k + "_sha256": sha(path) for k, path in tools.items()}, "A tool changed"
    report = dict(status="verified", commit=COMMIT, inputs_sha256=data, cases=cases, **hashes)
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
