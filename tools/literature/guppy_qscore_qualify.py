"""Compare packaged read selection with released Guppy outputs in an empty work directory."""
import csv
import gzip
import hashlib
import io
import json
import subprocess
import sys
from decimal import Decimal
from pathlib import Path
import h5py


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def run(jar, summary, dest, comparison, cutoff, *options, expected=0):
    args = ["java", "-jar", str(jar), "nanopore-qscore", "--summary", str(summary),
            "--min-q", str(cutoff), "--comparison", comparison, "--out", str(dest), *map(str, options)]
    result = subprocess.run(args, capture_output=True, text=True)
    check(result.returncode == expected, result.stdout + result.stderr)
    if expected:
        check(not dest.exists() and "ERROR" in result.stderr, "Incomplete join admitted")
    return result


def main(jar, references, work):
    manifest = json.loads(references.read_bytes())
    inputs = {kind: references.parent / record["uri"].split("/")[-1] for kind, record in manifest.items()}
    for kind, path in inputs.items():
        check(digest(path) == manifest[kind]["sha256"], f"Reference differs: {path}")
    work.mkdir()
    record = {"jar_sha256": digest(jar), "caller_executed": False, "comparisons": {}}
    for kind, rule in (("DNA", "ge"), ("RNA", "gt")):
        source = inputs[kind]
        target = work / kind
        run(jar, source, target, rule, 7)
        with gzip.open(source, "rt") as stream:
            header, *rows = stream.read().splitlines()
        cols = header.split("\t")
        flags, score, size = map(cols.index, ("passes_filtering", "mean_qscore_template", "sequence_length_template"))
        expected = {True: [], False: []}
        bases = {True: 0, False: 0}
        equal = 0
        for line in rows:
            row = line.split("\t")
            check(row[flags] in {"True", "False"}, "Unrecognized vendor flag")
            passed = row[flags] == "True"
            q = Decimal(row[score])
            equal += q == 7
            check(passed == (q >= 7 if rule == "ge" else q > 7), "Released vendor flag and study cutoff differ")
            expected[passed].append(line)
            bases[passed] += int(row[size])
        for flag, name in ((True, "selected"), (False, "rejected")):
            check((target / (name + ".tsv")).read_text().splitlines() == [header, *expected[flag]], "Row content or ordering differs")
        with (target / "counts.tsv").open() as stream:
            counts = next(csv.DictReader(stream, delimiter="\t"))
        check(list(counts.values()) == list(map(str, (len(rows), len(expected[True]), len(expected[False]), bases[True],
                                                       bases[False], equal, "NA", "NA"))), "Count or base yield differs")
        record["comparisons"][kind] = dict(counts, rule=rule, threshold="7", all_original_rows_and_flags_matched=True)
    with h5py.File(inputs["FAST5"], "r") as f:
        analysis = next(iter(f.values()))["Analyses"]["Basecall_1D_000"]
        caller = analysis.attrs["version"].decode()
        check(caller == "3.3.2+739c7e5", "Unexpected caller")
        original = bytes(analysis["BaseCalled_template"]["Fastq"][()]).rstrip(b"\n") + b"\n"
        fields = analysis["Summary"]["basecall_1d_template"].attrs
        # Converting the stored float32 to Python float is exact. Use its full decimal expansion.
        threshold = Decimal.from_float(float(fields["mean_qscore"]))
        length = int(fields["sequence_length"])
    lines = original.decode().splitlines()
    seqid = lines[0].split()[0][1:]
    check(len(lines) == 4 and len(lines[1]) == len(lines[3]) == length, "FAST5 basecall length differs")
    summary = work / "original.tsv"
    summary.write_text(f"read_id\tmean_qscore_template\tsequence_length_template\n{seqid}\t{threshold}\t{length}\n")
    fastq = work / "original.fq"
    fastq.write_bytes(original)
    for rule, keep in (("ge", True), ("gt", False)):
        dest = work / ("exact-" + rule)
        run(jar, summary, dest, rule, threshold, "--fastq", fastq)
        check(gzip.decompress((dest / "selected.fastq.gz").read_bytes()) == (original if keep else b""), "FASTQ differs at exact threshold")
    empty = work / "empty.fq"
    empty.touch()
    run(jar, summary, work / "invalid", "ge", threshold, "--fastq", empty, expected=2)
    record["fastq"] = dict(original_caller=caller, read=seqid, bases=length, exact_stored_q=str(threshold),
                           inclusive_exact_fastq=True, strict_empty=True, incomplete_join_exit=2)
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))
