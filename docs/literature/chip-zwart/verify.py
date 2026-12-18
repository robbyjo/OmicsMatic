# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent P020 paired-end check. Run with Python 3.11+ on Linux x86-64."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

DATA = (("T000001", "GSM8118205", "SRR28152562"), ("I000001", "GSM8118225", "SRR28152542"))
REPORT = "all_samples_FRiP_report.tsv"
CALL = "T000001.filtered.BAMPE_peaks"
SUFFIX = "_mapq20_mdup_sorted"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path, alg="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, alg).hexdigest()


def save(path, data):
    with path.open("x") as out:
        print(json.dumps(data, indent=2, sort_keys=True), file=out)


def public_file(root, name):
    manifest = json.loads(Path(__file__).with_name("sources.json").read_text())
    entry, = [r for r in manifest["references"] if r["name"] == name]
    path = root / name
    check(path.stat().st_size == entry["bytes"], f"Wrong file size for {name}")
    for algorithm in ("md5", "sha256"):
        if algorithm in entry:
            check(digest(path, algorithm) == entry[algorithm], f"Wrong {algorithm} for {name}")
    return path


def read_mate(stream, spot, mate):
    record = [stream.readline() for _ in range(4)]
    label, instrument = record[0].split()
    check(label == spot and instrument.endswith(mate), "Unexpected SRA spot or mate")
    check(re.fullmatch(rb"[^ \t]+:[ACGTN]{9}", instrument[:-2]), "Check assumed UMI suffix")
    check(record[2] == b"+\n" and len(record[1]) == len(record[3]) == 55 and
          all(line.endswith(b"\n") for line in record), "Unexpected sequence or quality")
    raw = b"".join(record)
    return instrument[:-2], raw, b"@" + instrument + b"\n" + b"".join(record[1:])


def prepare(args):
    dest = args.out
    check(0 < args.pairs <= 15435299, "Check prefix length")
    dest.mkdir()
    (dest / "ena").mkdir()
    (dest / "reads").mkdir()
    summary = {"prefix_pairs_per_sample": args.pairs, "assumed_umi_bases": 9, "length": 54}
    fields = ["GSM8118205", "GSM8118225", "narrow"]
    mask = public_file(args.inputs, "hg38-blacklist.v2.bed.gz")
    with gzip.open(mask, "rt") as src, (dest / "mask.bed").open("x") as output:
        for line in src:
            check(re.match(r"^chr([1-9]|1[0-9]|2[0-2]|X|Y)\t", line), "Unexpected mask contig")
            output.write(line[3:])
    for alias, gsm, run in DATA:
        files = [public_file(args.inputs, f"{run}_{n}.fastq.gz") for n in (1, 2)]
        fields.extend("ena/" + p.name for p in files)
        names = [dest / "ena" / p.name for p in files] + [
            dest / "reads" / f"{alias}_R{n}.fastq.gz" for n in (1, 2)]
        hashes = [hashlib.sha256() for _ in names]
        with (gzip.open(files[0], "rb") as left, gzip.open(files[1], "rb") as right,
              gzip.GzipFile(names[0], "xb", compresslevel=1, mtime=0) as a,
              gzip.GzipFile(names[1], "xb", compresslevel=1, mtime=0) as b,
              gzip.GzipFile(names[2], "xb", compresslevel=1, mtime=0) as c,
              gzip.GzipFile(names[3], "xb", compresslevel=1, mtime=0) as d):
            for i in range(1, args.pairs + 1):
                spot = f"@{run}.{i}".encode()
                f, r1, n1 = read_mate(left, spot, b"/1")
                r, r2, n2 = read_mate(right, spot, b"/2")
                check(f == r, "Mismatched original Illumina names")
                for sink, h, block in zip((a, b, c, d), hashes, (r1, r2, n1, n2)):
                    h.update(block)
                    sink.write(block)
        summary[gsm] = {"run": run, "alias": alias,
                        "uncompressed_sha256": {p.name: h.hexdigest() for p, h in zip(names, hashes)}}
        print(gsm, args.pairs, flush=True)
    (dest / "samples.tsv").write_text(
        "target_id\tinput_id\tmode\ttarget_r1\ttarget_r2\tinput_r1\tinput_r2\n" + "\t".join(fields) + "\n")
    (dest / "pairs.tsv").write_text("target_id\tinput_id\tbroad\nT000001\tI000001\tFALSE\n")
    save(dest / "preparation.json", summary)


def direct(args):
    root = args.out.resolve()
    paths = root, args.runtime.resolve(), args.genome.resolve(), args.prepared.resolve()
    for path in paths:
        check(re.fullmatch(r"/[A-Za-z0-9_./-]+", str(path)) and "gz" not in str(path), "Use simple paths")
    _, prefix, fasta, prep = paths
    root.mkdir()
    for d in ["tmp", "home"]:
        (root / d).mkdir()
    env = dict(PATH=f"{prefix}/bin:/usr/bin:/bin", CONDA_PREFIX=str(prefix), JAVA_HOME=str(prefix),
               HOME=str(root / "home"), TMPDIR=str(root / "tmp"), MPLCONFIGDIR=str(root / "tmp/mpl"),
               JAVA_TOOL_OPTIONS=f"-XX:ActiveProcessorCount=1 -Djava.io.tmpdir={root}/tmp",
               PYTHONHASHSEED="0", PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1",
               LC_ALL="C.UTF-8", OMP_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1")
    source = prefix / "chip-zwart"
    meta = json.loads(Path(__file__).with_name("sources.json").read_text())
    for ref, expected in meta["workflow"]["files"].items():
        check(digest(source / ref) == expected, f"Wrong release file {ref}")
    refdir = "/shared/data/Zwartlab/snakepipes_indices/hg38/"
    for step, config, options in [
        ("DNAmapping", "DNAmapping", [f"fastq_directory={prep}/reads"]),
        ("peakcalling", "peakCalling", [f"runs_directory={root}/DNAmapping/02_BAM",
                                         f"sample_config_table={prep}/pairs.tsv",
                                         f"bam_suffix={SUFFIX}.bam", "skip_bam_filtering=True"])]:
        rules = root / (step + ".snakefile")
        contents = (source / "workflow" / rules.name).read_text()
        contents = contents.replace(refdir + "BWAIndex/genome.fa", str(fasta))
        contents = contents.replace(refdir + "annotation/blacklist.bed", str(prep / "mask.bed"))
        check(refdir not in contents and str(fasta) in contents, "Review reference rebinding")
        rules.write_text(contents)
        cmd = [prefix / "bin/snakemake", "--cores", "1", "--printshellcmds", "--latency-wait", "30",
               "--snakefile", rules, "--configfile", source / "config" / f"configfile_{config}.yaml",
               "--config", "genome=hg38", "paired_end=True", "umi_present=True",
               f"output_directory={root}/{step}", *options]
        print(step, flush=True)
        with (root / (step + ".log")).open("xb") as log:
            subprocess.run(cmd, cwd=root, env=env, check=True, stdin=subprocess.DEVNULL,
                           stdout=log, stderr=subprocess.STDOUT)


def bam_check(runtime, bam, fq):
    tools = runtime / "bin/samtools"
    subprocess.run([tools, "quickcheck", bam], check=True)
    h = hashlib.sha256()
    seen = {}
    n = 0
    with subprocess.Popen([tools, "view", bam], stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            h.update(line)
            n += 1
            if n <= 1000:
                fields = line.rstrip().split(b"\t")
                tag, = [v[5:] for v in fields[11:] if v.startswith(b"RX:Z:")]
                check(re.fullmatch(rb"[ACGTN]{9}", tag), "Missing or malformed RX")
                seen[fields[0] + b":" + tag] = False
        check(proc.wait() == 0 and n > 0, "Cannot read mapped records")
    with gzip.open(fq, "rb") as src:
        for i, line in enumerate(src):
            if i % 4 == 0 and line[1:-3] in seen:
                seen[line[1:-3]] = True
    check(all(seen.values()), "BAM names and RX tags disagree with source FASTQ")
    return {"sam_records_sha256": h.hexdigest(), "records": n, "checked_rx_names": len(seen)}


def compare(args):
    a, b = args.direct, args.result
    status = json.loads((b / "analysis-status.json").read_text())
    check(status == {"status": "completed", "exit_code": 0}, "Workflow incomplete")
    summary = json.loads((args.prepared / "preparation.json").read_text())
    check((args.prepared / "pairs.tsv").read_bytes() == (b / "pairs.tsv").read_bytes(), "Pair mapping")
    with (b / "id-map.tsv").open() as source:
        table = list(csv.DictReader(source, delimiter="\t"))
    check(len(table) == 2, "Expected two sample mappings")
    matching = {}
    for alias, gsm, run in DATA:
        row, = [r for r in table if r["original_id"] == gsm]
        check(row["alias"] == alias and int(row["read_pairs"]) == summary["prefix_pairs_per_sample"],
              "Alias or count mismatch")
        for mate in (1, 2):
            r = args.prepared / "ena" / f"{run}_{mate}.fastq.gz"
            check(row[f"r{mate}_sha256"] == digest(r), "Input hash mismatch")
        bam = Path("DNAmapping/02_BAM") / f"{alias}{SUFFIX}.bam"
        first = args.prepared / "reads" / f"{alias}_R1.fastq.gz"
        detail = bam_check(args.runtime, a / bam, first)
        check(detail == bam_check(args.runtime, b / bam, first), f"Alignment difference for {gsm}")
        matching[str(bam)] = detail
    peak = Path("peakcalling")
    tracks = sorted((a / peak / "03_bigWig_bamCoverage").glob("*/*.bw"))
    check(len(tracks) == 4, "Expected raw and normalized signals for two libraries")
    called = peak / "04_Called_peaks"
    report = peak / "05_Quality_controls_and_statistics/peaks_stats" / REPORT
    for path in [report, called / f"{CALL}.narrowPeak", called / f"{CALL}_chr.narrowPeak",
                 *(t.relative_to(a) for t in tracks)]:
        check((a / path).stat().st_size and digest(a / path) == digest(b / path), f"Different {path}")
        matching[str(path)] = digest(a / path)
    check(digest(b / REPORT) == digest(a / report), "Raw QC report")
    for name in (REPORT, "peaks_chr.narrowPeak"):
        original = a / report if name == REPORT else a / called / f"{CALL}_chr.narrowPeak"
        check(digest(original) == digest(b / "native-qc/T000001" / name), f"Native QC differs for {name}")
    with (a / report).open() as f:
        metrics, = list(csv.DictReader(f, delimiter="\t"))
    with (b / "summary.tsv").open() as f:
        totals = {r["metric"]: int(r["value"]) for r in csv.DictReader(f, delimiter="\t")}
    save(args.out, dict(preparation=summary, equal_outputs=matching, raw_qc=metrics, totals=totals))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    jobs = parser.add_subparsers(required=True)
    for method, flags in [(prepare, ["inputs"]), (direct, ["runtime", "prepared", "genome"]),
                          (compare, ["runtime", "prepared", "direct", "result"])]:
        sub = jobs.add_parser(method.__name__)
        for flag in flags + ["out"]:
            sub.add_argument("--" + flag, required=True, type=Path)
        if method == prepare:
            sub.add_argument("--pairs", type=int, default=1000000)
        sub.set_defaults(method=method)
    args = parser.parse_args()
    args.method(args)
