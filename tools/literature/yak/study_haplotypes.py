"""Read complete released FASTAs for assembly N50, then extract the aligned mucin locus.

Supply minimap2 -t4 -cx asm10 assembly.fna.gz GRCh38-region.fa outputs. Output
contains sample-level sequences and must remain in the authorized study directory.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path
import subprocess

CASES = [("P235-source", "HG00514", (21.59, 20.17)),
         ("P235-HG03125", "HG03125", (17.35, 20.41)),
         ("P235-NA12878", "NA12878", (39.91, 39.67))]


def parse(assembly, alignment, out, expected_n50):
    rows = [r.split("\t") for r in alignment.read_text().splitlines()]
    primary = [r for r in rows if "tp:A:P" in r[12:]]
    if not primary:
        raise ValueError("No primary alignment: " + assembly.name)
    row = max(primary, key=lambda r: int(r[3]) - int(r[2]))
    chromosome, start, end = row[5], int(row[7]), int(row[8])
    lengths, sequence, current, length = [], [], None, 0
    # gzip's compiled reader and buffered pipe avoid storing a second whole genome on disk.
    with subprocess.Popen(["gzip", "-dc", str(assembly)], stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            if line.startswith(b">"):
                if current is not None:
                    lengths.append(length)
                current, length = line[1:].split(None, 1)[0].decode(), 0
            else:
                line = line.rstrip(b"\r\n")
                if current == chromosome and length < end and length + len(line) > start:
                    sequence.append(line[max(0, start - length):max(0, end - length)])
                length += len(line)
        lengths.append(length)
        if proc.wait():
            raise ValueError("Incomplete source FASTA")
    seq = b"".join(sequence)
    assert len(seq) == end - start
    if row[4] == "-":
        seq = seq.translate(bytes.maketrans(b"ACGTacgt", b"TGCAtgca"))[::-1]
    with out.open("xb") as stream:
        stream.write(b">mucin_region\n")
        for i in range(0, len(seq), 80):
            stream.write(seq[i:i + 80] + b"\n")
    target, cumulative = (sum(lengths) + 1) // 2, 0
    for n50 in sorted(lengths, reverse=True):
        cumulative += n50
        if cumulative >= target:
            break
    return dict(assembly=assembly.name, source_sequences=len(lengths), bases=sum(lengths),
                n50_bp=n50, published_n50_mb=expected_n50, n50_rounded_agrees=round(n50 / 1e6, 2) == expected_n50,
                query_bp=int(row[1]), query_bp_aligned=int(row[3]) - int(row[2]), source_fragment_bp=len(seq),
                mapping_quality=int(row[11]), primary_segments=len(primary))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=False, parents=True)
    futures = []
    with ThreadPoolExecutor(max_workers=4) as executor:
        for prefix, sample, expected in CASES:
            for i, n50 in enumerate(expected, 1):
                name = prefix + "-hap" + str(i)
                futures.append(executor.submit(parse, args.study / "P235-authors" / (name + ".fna.gz"),
                                               args.study / "P235-input" / (name + ".paf"),
                                               args.out / (sample + "-hap" + str(i) + ".fa"), n50))
        result = [f.result() for f in futures]
    (args.out / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")
