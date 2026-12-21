"""Independent check of regions.tsv from a raw UCSC refGene dump and study intervals.

Use one-based inclusive coordinates throughout the comparison. Scan every retained
transcript on the queried chromosome, including ties at both intergenic flanks.
Only aggregate results leave the verifier.
"""
from collections import Counter, defaultdict
import gzip
from pathlib import Path

CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}
INPUT = "id build chrom start end".split()
OUTPUT = INPUT + "function genes left_genes left_distance right_genes right_distance coding_or_splice".split()
PRIORITY = (("exonic", "splicing"), ("ncRNA_exonic",), ("ncRNA_splicing",),
            ("ncRNA_intronic",), ("UTR5", "UTR3"), ("intronic",), ("upstream", "downstream"))


def _chrom(value):
    name = value.removeprefix("chr")
    return "MT" if name == "M" else name


def _reference(path):
    coding = set()
    transcripts = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for n, line in enumerate(stream, 1):
            cells = line.rstrip("\r\n").split("\t")
            if len(cells) != 16:
                raise ValueError(f"Expected 16 refGene fields on line {n}")
            chrom = _chrom(cells[2])
            if chrom not in CHROMS:
                continue
            gene, strand = cells[12], cells[3]
            start, end, cds_start, cds_end = map(int, cells[4:8])
            if not gene or strand not in ("+", "-") or not start <= cds_start <= cds_end <= end:
                raise ValueError(f"Invalid refGene transcript on line {n}")
            if cds_start < cds_end:
                coding.add(gene)
            # Keep exon lists compressed until a study interval actually intersects this body.
            transcripts[chrom].append((gene, strand, start + 1, end, cds_start + 1, cds_end,
                                       int(cells[8]), cells[9], cells[10]))
    return {chrom: [t for t in items if t[4] <= t[5] or t[0] not in coding]
            for chrom, items in transcripts.items()}


def _body(hits, lo, hi, transcript):
    gene, strand, start, end, coding_lo, coding_hi, size, raw_starts, raw_ends = transcript
    starts = [int(raw) + 1 for raw in raw_starts.rstrip(",").split(",")]
    ends = [int(raw) for raw in raw_ends.rstrip(",").split(",")]
    if len(starts) != size or len(ends) != size or starts[0] != start or ends[-1] != end:
        raise ValueError(f"Inconsistent exon boundaries for {gene}")
    coding = coding_lo <= coding_hi
    prefix = "" if coding else "ncRNA_"
    # Each intron contributes up to two bases at each edge, never inside an exon.
    for prev_end, next_start in zip(ends, starts[1:]):
        a, b = prev_end + 1, next_start - 1
        if max(lo, a) <= min(hi, b):
            hits[prefix + "intronic"].add(gene)
            if lo <= a + 1 or hi >= b - 1:
                hits[prefix + "splicing"].add(gene)
    for left, right in zip(starts, ends):
        a, b = max(lo, left), min(hi, right)
        if a > b:
            continue
        if not coding:
            hits["ncRNA_exonic"].add(gene)
            continue
        if a <= coding_hi and b >= coding_lo:
            hits["exonic"].add(gene)
        if a < coding_lo:
            hits["UTR5" if strand == "+" else "UTR3"].add(gene)
        if b > coding_hi:
            hits["UTR3" if strand == "+" else "UTR5"].add(gene)


def _joined(genes):
    return ";".join(sorted(genes)) or "."


def _classify(lo, hi, transcripts):
    hits = defaultdict(set)
    flanks = [set(), set()]
    distances = [None, None]
    for transcript in transcripts:
        gene, strand, start, end = transcript[:4]
        if lo <= end and hi >= start:
            _body(hits, lo, hi, transcript)
            continue
        # Left and right refer to the relative genomic position of the gene.
        side = 0 if end < lo else 1
        gap = lo - end if side == 0 else start - hi
        if distances[side] is None or gap < distances[side]:
            distances[side] = gap
            flanks[side].clear()
        if gap == distances[side]:
            flanks[side].add(gene)
        if gap <= 1000:
            upstream = (side == 1) == (strand == "+")
            hits["upstream" if upstream else "downstream"].add(gene)
    for tier in PRIORITY:
        calls = [key for key in tier if hits[key]]
        if calls:
            winners = set().union(*(hits[key] for key in calls))
            return [";".join(calls), _joined(winners), ".", ".", ".", ".",
                    "1" if tier == PRIORITY[0] else "0"]
    return ["intergenic", ".", _joined(flanks[0]), str(distances[0] or "."),
            _joined(flanks[1]), str(distances[1] or "."), "0"]


def _table(path, columns):
    with path.open(encoding="utf-8-sig") as stream:
        if stream.readline().rstrip("\r\n").split("\t") != columns:
            raise ValueError(f"Check header of {path.name}")
        for n, line in enumerate(stream, 2):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != len(columns):
                raise ValueError(f"Expected {len(columns)} fields on {path.name} line {n}")
            yield fields


def verify(refgene: Path, variants: Path, results: Path) -> dict:
    """Check every input and region output field, preserving repeated intervals."""
    references = _reference(refgene)
    seen = set()
    functions = Counter()
    kept = 0
    for n, (source, actual) in enumerate(zip(_table(variants, INPUT), _table(results, OUTPUT),
                                            strict=True), 2):
        row_id, build, chromosome, start, end = source
        chrom = _chrom(chromosome)
        lo, hi = int(start), int(end)
        if not row_id or row_id in seen or chrom not in CHROMS or not 1 <= lo <= hi:
            raise ValueError(f"Invalid or duplicate region input on line {n}")
        seen.add(row_id)
        call = _classify(lo, hi, references.get(chrom, ()))
        expected = [row_id, build, chrom, start, end, *call]
        differences = [k for k, a, b in zip(OUTPUT, actual, expected, strict=True) if a != b]
        if differences:
            raise ValueError(f"Region mismatch on line {n} in {', '.join(differences)}")
        functions[call[0]] += 1
        kept += int(call[-1])
    if not seen:
        raise ValueError("Expected at least one region to verify")
    return dict(rows=len(seen), functions=dict(sorted(functions.items())), coding_or_splice=kept,
                transcripts=sum(map(len, references.values())))
