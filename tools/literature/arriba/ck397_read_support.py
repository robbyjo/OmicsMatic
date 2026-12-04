"""Count CK397 read pairs that span the published junction with exact flanks on both sides."""
import argparse
import hashlib
import json
from pathlib import Path
from itertools import zip_longest

TIERS = (12, 20, 30)
RC = bytes.maketrans(b"ACGT", b"TGCA")


def reads(path):
    with path.open("rb", buffering=2**20) as handle:
        while header := handle.readline():
            sequence = handle.readline().rstrip(b"\r\n")
            separator = handle.readline()
            quality = handle.readline().rstrip(b"\r\n")
            if not header.startswith(b"@") or not separator.startswith(b"+") or len(sequence) != len(quality) or not sequence:
                raise ValueError("Incomplete or malformed FASTQ record in " + str(path))
            yield header[1:].split(maxsplit=1)[0], sequence


def inspect(figure, raw, destination):
    arms = json.loads(figure.read_bytes())["P082"]["junction_5to3"]
    sequences = [a["plotted_arm"].encode("ascii") for a in arms]
    for seq, source in zip(sequences, arms):
        if hashlib.sha256(seq).hexdigest() != source["oriented_arm_sha256"]:
            raise ValueError("Figure arm sequence or identifier changed")
    targets = {}
    for length in TIERS:
        kmer = sequences[0][-length:] + sequences[1][:length]
        targets[length] = (kmer, kmer.translate(RC)[::-1])
    # The shortest pattern is contained in all longer patterns. Only test longer
    # matches when the shortest succeeds, while counting every template once.
    candidates = [dict(minimum_bases_each_side=t, mate_1_reads=0, mate_2_reads=0,
                       forward_reads=0, reverse_complement_reads=0, distinct_input_templates=0) for t in TIERS]
    paths = [raw / f"ERR13632337_{m}.fastq" for m in (1, 2)]
    count = bases = 0
    for a, b in zip_longest(reads(paths[0]), reads(paths[1])):
        if a is None or b is None or a[0].removesuffix(b"/1") != b[0].removesuffix(b"/2"):
            raise ValueError("The full mate files have inconsistent template names or lengths")
        mates = (a[1], b[1])
        count += 1
        bases += len(mates[0]) + len(mates[1])
        for rec in candidates:
            fw, rv = targets[rec["minimum_bases_each_side"]]
            hits = False
            for j, mate in enumerate(mates, 1):
                forward, reverse = fw in mate, rv in mate
                if forward or reverse:
                    hits = True
                    rec[f"mate_{j}_reads"] += 1
                    rec["forward_reads"] += int(forward)
                    rec["reverse_complement_reads"] += int(reverse)
            if not hits:
                break
            rec["distinct_input_templates"] += 1
    if count != 54739358 or bases != 8320382416:
        raise ValueError(f"Input coverage differs from the verified public archive: {count} pairs / {bases} bases")
    evidence = dict(paper="P082", sample="CK397", accession="ERR13632337",
        source="Supplementary Fig. 3c", figure_receipt_sha256=hashlib.sha256(figure.read_bytes()).hexdigest(),
        positions_grch38=["3:128618384", "3:169477794"], source_arm_sha256=[a["oriented_arm_sha256"] for a in arms],
        method="Count each synchronized input pair once per flank length if either read contains the exact junction-spanning sequence in either orientation; no aligner or filtering. Counts measure exact raw-read support.",
        read_pairs=count, reads=2*count, bases=bases, counts=candidates)
    with destination.open("x", encoding="utf-8") as f:
        json.dump(evidence, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("figure", "reads", "out"):
        cli.add_argument("--" + name, required=True, type=Path)
    args = cli.parse_args()
    inspect(args.figure, args.reads, args.out)
