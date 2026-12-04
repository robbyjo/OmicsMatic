"""Compare the same two fixed 50-base genomic flanks under the two published breakpoint conventions."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

from compare_edgren import CANONICAL, sha


def bases(fasta, chrom, start, end, strand):
    name = chrom.removeprefix("chr")
    interval = f"{name}:{min(start, end)}-{max(start, end)}"
    result = subprocess.check_output(["samtools", "faidx", fasta, interval], text=True)
    seq = "".join(result.splitlines()[1:]).upper()
    if len(seq) != abs(end - start) + 1 or set(seq) - set("ACGT"):
        raise ValueError(f"Missing or ambiguous genomic sequence at {interval}")
    return seq if strand == "f" else seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def arms(fasta, ends, positions):
    built = []
    for side, (end, bp) in enumerate(zip(ends, positions)):
        direction = 1 if end["strand"] == "f" else -1
        distal = end["one_based"] + (49 if side == 1 else -49) * direction
        start, stop = (distal, bp) if side == 0 else (bp, distal)
        if (stop - start) * direction < 0:
            raise ValueError("Breakpoint outside the published 50-base arm")
        built.append(bases(fasta, end["chromosome"], start, stop, end["strand"]))
    return built


def compare(benchmark, fasta, calls):
    source = json.loads(benchmark.read_bytes())
    answers = {}
    for release, path in calls:
        path = Path(path)
        expected_sha = source["direct"][release]["fusions.tsv"]["tsv_sha256"]
        if sha(path) != expected_sha:
            raise ValueError("Original passing call table checksum differs")
        with path.open(newline="") as stream:
            output = []
            for row in csv.DictReader(stream, delimiter="\t"):
                pair = [row["#gene1"], row["gene2"]]
                observed = [row[f"breakpoint{i}"].split(":") for i in (1, 2)]
                strands = [row[f"strand{i}(gene/fusion)"].split("/")[-1] for i in (1, 2)]
                candidates = []
                for ref in source["hg19_benchmark"]:
                    if [CANONICAL.get(g, g) for g in ref["pair"]] != pair:
                        continue
                    ends = ref["ends"]
                    if any(chrom != end["chromosome"].removeprefix("chr") or abs(int(pos) - end["one_based"]) >= 50
                           for (chrom, pos), end in zip(observed, ends)):
                        continue
                    candidates.append(ends)
                if not candidates:
                    continue
                if len(candidates) != 1:
                    raise ValueError("Ambiguous benchmark placement within both distal anchors")
                ends, = candidates
                if strands != ["+" if e["strand"] == "f" else "-" for e in ends]:
                    raise ValueError("The caller and source junction have different orientations")
                original = arms(fasta, ends, [e["one_based"] for e in ends])
                if [hashlib.sha256(arm.encode()).hexdigest() for arm in original] != [e["flank_sha256"] for e in ends]:
                    raise ValueError("Source-arm sequence differs from the independent benchmark")
                alternative = arms(fasta, ends, [int(pos) for _, pos in observed])
                deltas = [int(pos) - e["one_based"] for (_, pos), e in zip(observed, ends)]
                output.append(dict(pair=pair, reported_breakpoints=[":".join(v) for v in observed],
                                   coordinate_difference= deltas, exact_coordinates=not any(deltas),
                                   benchmark_arm_lengths=list(map(len, original)), caller_arm_lengths=list(map(len, alternative)),
                                   same_sequence_between_fixed_flanks="".join(original) == "".join(alternative),
                                   benchmark_sequence_sha256=hashlib.sha256("".join(original).encode()).hexdigest(),
                                   caller_sequence_sha256=hashlib.sha256("".join(alternative).encode()).hexdigest()))
            if len(output) != 4:
                raise ValueError("Expected four passing candidates from three published gene pairs")
            answers[release] = output
    return dict(dataset=source["dataset"], benchmark_sha256=sha(benchmark), comparisons=answers,
                interpretation="Both published 50-base genomic arms set the same distal endpoints. Each caller breakpoint determines how the intervening bases are divided between the two arms. Coordinate equality and joined-sequence equality are reported separately.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("benchmark", "fasta", "out"):
        cli.add_argument("--" + name, type=Path, required=True)
    cli.add_argument("--calls", nargs=2, metavar=("RELEASE","PASSING_TSV"), action="append", required=True)
    args = cli.parse_args()
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(compare(args.benchmark, args.fasta, args.calls), stream, indent=2)
        stream.write("\n")
