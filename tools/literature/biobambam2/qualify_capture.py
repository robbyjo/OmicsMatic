"""Compare the packaged capture workflow with upstream commands and deposited primary records."""
import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def digest(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def direct(args, directory):
    directory.mkdir()
    commands = []

    def invoke(program, words, source=None, target=None):
        executable = args.bwa if program == "bwa" else program if program == "samtools" else args.bin_dir / program
        cmd = [str(executable)] + [str(w) for w in words]
        with ExitStack() as files:
            inp = files.enter_context(Path(source).open("rb")) if source else subprocess.DEVNULL
            out = files.enter_context((directory / target).open("xb")) if target else subprocess.DEVNULL
            log = files.enter_context((directory / f"{len(commands):02}-{program}.log").open("xb"))
            subprocess.run(cmd, stdin=inp, stdout=out, stderr=log, check=True, cwd=directory)
        commands.append(cmd)
        return directory / target if target else None

    tagged = args.bam
    if args.stage == "raw":
        tagged = invoke("bamadapterfind", ["threads=" + str(args.threads), "level=0", "verbose=0"], args.bam, "tagged.bam")
    reset = invoke("bamreset", ["resetaux=0", "level=0"], tagged, "reset.bam")
    clip = invoke("bamadapterclip", ["level=0"], reset, "clipped.bam")
    fastq = invoke("bamtofastq", ["collate=2"], clip, "paired.fq")
    sam = invoke("bwa", ["mem", "-t", args.threads, "-p", "-Y", "-K", "100000000", args.reference, fastq], target="bwa.sam")
    bam = invoke("samtools", ["view", "-b", "--no-PG", sam], target="ranked.bam")
    split = invoke("bam12split", ["level=0"], bam, "split.bam")
    restored = invoke("bam12auxmerge", ["rankstrip=1", "ranksplit=0", "zztoname=0", "clipreinsert=1", "sanity=1", "level=0", clip], split, "restored.bam")
    sorted_bam = invoke("bamsormadup", ["threads=" + str(args.threads), "SO=coordinate", "fixmate=1", "adddupmarksupport=1", "level=0", "M=sort-metrics.txt"], restored, "sorted.bam")
    marked = invoke("bamstreamingmarkduplicates", ["M=metrics.txt", "level=0"], sorted_bam, "reads.bam")
    invoke("samtools", ["index", "-c", marked])
    (directory / "commands.json").write_text(json.dumps(commands, indent=2) + "\n")


def records(path, region=None):
    cmd = ["samtools", "view", str(path)]
    if region:
        cmd.append(region)
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as proc:
        for raw in proc.stdout:
            yield raw
        if proc.wait():
            raise RuntimeError("samtools view failed for " + str(path))


def summary(path, region=None):
    body = hashlib.sha256()
    count = 0
    for row in records(path, region):
        body.update(row)
        count += 1
    return {"rows": count, "sha256": body.hexdigest()}


def metrics(path):
    lines = Path(path).read_text().splitlines()
    i = next(i for i, line in enumerate(lines) if line.startswith("LIBRARY\t"))
    end = next((j for j in range(i+1, len(lines)) if not lines[j] or lines[j].startswith("#")), len(lines))
    values = list(csv.DictReader(lines[i:end], delimiter="\t"))
    if not values:
        raise ValueError("Missing duplicate metrics in " + str(path))
    normalized = "\n".join(lines[i:]) + "\n"
    return {"libraries": values, "table_and_histogram_sha256": hashlib.sha256(normalized.encode()).hexdigest()}


COMPLEMENT = bytes.maketrans(b"ACMGRSVTWYHKDBN=", b"TGKCYSBAWRDMHVN=")


def primary(raw):
    fields = raw.rstrip(b"\n").split(b"\t")
    flag = int(fields[1])
    if flag & 0x900:
        return None
    end = flag & 192
    if end not in (64, 128):
        raise ValueError("Unpaired primary record")
    seq, qual = fields[9:11]
    if flag & 16:
        seq, qual = seq.translate(COMPLEMENT)[::-1], qual[::-1]
    tags = {t[:2]: t[3:] for t in fields[11:]}
    return (fields[0], end), {
        "original_sequence": seq, "original_quality": qual, "mapped": not bool(flag & 4),
        "locus_strand_cigar": (fields[2], fields[3], bool(flag & 16), fields[5]),
        "mapq": fields[4], "NM": tags.get(b"NM"),
        "adapter_as": tags.get(b"as"), "adapter_a3": tags.get(b"a3"), "duplicate": bool(flag & 1024)
    }


def deposited_comparison(deposit, rebuilt):
    expected = {}
    for row in records(deposit):
        value = primary(row)
        if value is not None:
            key, fields = value
            if key in expected:
                raise ValueError("Duplicate deposited primary mate")
            expected[key] = fields
    n = len(expected)
    same, direction = Counter(), Counter()
    common = extra = 0
    for row in records(rebuilt):
        value = primary(row)
        if value is None:
            continue
        key, fields = value
        other = expected.pop(key, None)
        if other is None:
            extra += 1
            continue
        common += 1
        for field, v in fields.items():
            same[field] += int(v == other[field])
        direction[f"deposited_{int(other['duplicate'])}_rebuilt_{int(fields['duplicate'])}"] += 1
    return {"deposited_primary": n, "matched_mates": common, "only_in_deposit": len(expected),
            "only_in_rebuild": extra, "agreements_among_matched": dict(same), "duplicate_cross_tabulation": dict(direction)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=["direct", "package", "compare"])
    for option in ("bam", "reference", "bin-dir", "bwa", "jar", "root"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--stage", choices=["raw", "tagged"], default="raw")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--region")
    parser.add_argument("--deposited", type=Path)
    args = parser.parse_args()
    for key in ("bam", "reference", "bin_dir", "bwa", "jar", "root"):
        setattr(args, key, getattr(args, key).resolve())
    native, upstream = args.root / "packaged", args.root / "direct"
    if args.operation == "direct":
        args.root.mkdir(exist_ok=True)
        direct(args, upstream)
    elif args.operation == "package":
        args.root.mkdir(exist_ok=True)
        subprocess.run(["java", "-Xmx4g", "-jar", args.jar, "biobambam2", "capture-pairs", "--bam", args.bam,
                        "--reference", args.reference, "--bin-dir", args.bin_dir, "--bwa", args.bwa,
                        "--input-stage", args.stage, "--threads", str(args.threads), "--out", native, "--no-config", "--no-log"], check=True)
    else:
        if not args.region:
            parser.error("--region is required for index verification")
        result = {"stage": args.stage, "threads": args.threads, "jar_sha256": digest(args.jar),
                  "source_sha256": digest(args.bam), "interval": args.region}
        for name, region in (("record_body", None), ("indexed_interval", args.region)):
            a, b = [summary(d / "reads.bam", region) for d in (upstream, native)]
            if a != b or not a["rows"]:
                raise ValueError(f"Direct/packaged {name} mismatch or empty: {a}, {b}")
            result[name] = a
        for file in ["metrics.txt", "sort-metrics.txt"]:
            a, b = [metrics(d / file) for d in (upstream, native)]
            if a != b or not a:
                raise ValueError(f"Direct/packaged {file} discrepancy")
            result[file] = a
        with (native / "records.tsv").open() as table:
            result["stages"] = list(csv.DictReader(table, delimiter="\t"))
        if args.deposited:
            result["deposited_sha256"] = digest(args.deposited)
            comparison = deposited_comparison(args.deposited, native / "reads.bam")
            if not comparison["matched_mates"] or comparison["only_in_deposit"] or comparison["only_in_rebuild"]:
                raise ValueError("Primary mate identities differ from prepared deposited panel: " + str(comparison))
            result["deposited_primary_comparison"] = comparison
        result["status"] = "PASS"
        (args.root / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")
        print(result["record_body"])


if __name__ == "__main__":
    main()
