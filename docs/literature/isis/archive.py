# SPDX-License-Identifier: GPL-3.0-or-later
"""Check single-end alignments against the six pinned human Pisces fixtures.

The archived mappings inform both the target boundaries and the probe
consensus. This is a conditional replay with reused reads, not an independent
accuracy estimate. Only mapped records are tested. No study manifest, raw AML
patient data or original hg38 Isis output is available in these controls.
"""
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
import io
from pathlib import Path
import re
import struct
from tempfile import TemporaryDirectory

import fetch


@dataclass
class Read:
    name: bytes
    target: str
    chrom: str
    pos: int
    flag: int
    cigar: str
    nm: int
    seq: str                # BAM orientation
    qual: bytes

    @property
    def mate(self):
        return 1 if self.flag & 64 else 2

    @property
    def reverse(self):
        return bool(self.flag & 16)

    @property
    def original(self):
        return rc(self.seq) if self.reverse else self.seq


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def checked(ref, name):
    data = (ref / name).read_bytes()
    fetch.check(data, name)
    return data


def tags(data):
    # Types used by these pinned BAMs.
    result = {}
    while data:
        key, kind, data = data[:2], data[2:3], data[3:]
        if kind == b"Z":
            end = data.index(0)
            result[key], data = data[:end].decode("ascii"), data[end + 1:]
        elif kind == b"i":
            result[key], data = struct.unpack_from("<i", data)[0], data[4:]
        elif kind == b"C":
            result[key], data = data[0], data[1:]
        else:
            raise ValueError("Unexpected BAM tag type")
    return result


def archive(ref, name):
    data = gzip.GzipFile(fileobj=io.BytesIO(checked(ref, name)))

    def integer():
        return struct.unpack("<i", data.read(4))[0]

    reads, skipped = [], 0
    with data:
        if data.read(4) != b"BAM\1":
            raise ValueError("Invalid BAM magic")
        header = data.read(integer()).decode("ascii")
        version, = re.findall(r"^@PG\tID:Isis\tPN:Isis\tVN:([\d.]+)", header, re.M)
        refs = [(data.read(integer())[:-1].decode("ascii"), integer()) for _ in range(integer())]
        while size := data.read(4):
            record = data.read(struct.unpack("<i", size)[0])
            rid, pos, n, k, flag, length = struct.unpack_from("<iiB3xHHi", record)
            if flag & 4:
                skipped += 1
                continue
            if flag & (256 | 2048) or (flag & 192) not in (64, 128) or rid < 0:
                raise ValueError("Expected mapped primary paired reads")
            ops = struct.unpack_from(f"<{k}I", record, 32 + n)
            cigar = "".join(str(x >> 4) + "MIDNSHP=X"[x & 15] for x in ops)
            start = 32 + n + k * 4
            end = start + (length + 1) // 2
            seq = "".join("=ACMGRSVTWYHKDBN"[v] for b in record[start:end]
                          for v in (b >> 4, b & 15))[:length]
            qual = record[end:end + length]
            if max(qual) > 93 or set(seq) - set("ACGTN"):
                raise ValueError("Cannot recover FASTQ from this fixture")
            aux = tags(record[end + length:])
            reads.append(Read(record[32:31 + n], aux[b"XN"], refs[rid][0],
                              pos + 1 + fetch.OFFSETS[name], flag, cigar, aux[b"NM"], seq, qual))
    return reads, {"isis_version": version, "unmapped_skipped": skipped, "mapped": len(reads),
                   "fixture_offset": fetch.OFFSETS[name], "distinct_names": len({r.name for r in reads}),
                   "distinct_sequences": len({r.original for r in reads}),
                   "mate_flagged_unmapped": sum(bool(r.flag & 8) for r in reads)}


def replay(seq, pos, cigar, nm, reference):
    """Validate edit distance and query/reference consumption. Return inclusive end."""
    origin, dna = reference
    if pos <= origin or not re.fullmatch(r"(?:[1-9]\d*S)?(?:[1-9]\d*[MID])+(?:[1-9]\d*S)?", cigar):
        raise ValueError("Unexpected start or CIGAR")
    i, j, edits = 0, pos - 1 - origin, 0
    for length, op in re.findall(r"(\d+)([MIDS])", cigar):
        n = int(length)
        if op == "M":
            edits += sum(a != b for a, b in zip(seq[i:i+n], dna[j:j+n], strict=True))
        elif op in "ID":
            edits += n
        if op != "D":
            i += n
        if op in "MD":
            j += n
    if i != len(seq) or j > len(dna) or edits != nm:
        raise ValueError("CIGAR consumption or NM disagrees with reference")
    return origin + j


def prefix(reads):
    clipped = []
    for r in reads:
        match = re.search(r"(\d+)S$" if r.reverse else r"^(\d+)S", r.cigar)
        if match:
            clipped.append(r.original[:int(match[1])])
    width = Counter(map(len, clipped)).most_common(1)[0][0]
    modal = [p for p in clipped if len(p) == width]
    consensus = "".join(Counter(column).most_common(1)[0][0] for column in zip(*modal))
    if consensus != Counter(modal).most_common(1)[0][0] or "N" in consensus:
        raise ValueError("Ambiguous clipped prefix")
    return consensus


@dataclass
class Target:
    chrom: str
    start: int
    insert: str             # reference orientation
    reverse: bool           # R1
    first: str              # original R1 prefix
    second: str             # original R2 prefix


def targets(reads, reference, donors, summary):
    grouped = defaultdict(list)
    for r in reads:
        grouped[r.target].append(r)
    result = {}
    pairs = 0
    for xn, group in grouped.items():
        chrom, = {r.chrom for r in group}
        reverse, = {r.reverse == (r.mate == 1) for r in group}
        spans = defaultdict(dict)
        for r in group:
            end = replay(r.seq, r.pos, r.cigar, r.nm, reference[chrom])
            if r.mate in spans[r.name]:
                raise ValueError("Reused name within one target and mate")
            spans[r.name][r.mate] = (r.pos, end)
        complete = [pair for pair in spans.values() if len(pair) == 2]
        pairs += len(complete)
        boundaries = [(min(p[0] for p in pair.values()), max(p[1] for p in pair.values()))
                      for pair in (complete or spans.values())]
        (lo, hi), _ = Counter(boundaries).most_common(1)[0]
        origin, dna = reference[chrom]
        insert = dna[lo - 1 - origin:hi - origin]
        first = prefix([r for r in group if r.mate == 1])
        right = [r for r in group if r.mate == 2]
        if right:
            second = prefix(right)
        else:
            # small_S1 has only R1. The same interval in example_S1 has opposite R1 strand.
            donor, = [t for t in donors if t.chrom == chrom and t.start == lo and t.insert == insert
                      and t.reverse != reverse and t.second == first]
            second = donor.first
            offset = len(first) + len(insert)
            support = sum(r.original[offset:offset+len(second)] == rc(second) for r in group)
            if support * 2 <= len(group):
                raise ValueError("Missing mate prefix not supported by the R1 tails")
            summary.update(r2_prefix_source="example_S1 opposite strand R1", r1_tail_support=support)
        result[xn] = Target(chrom, lo, insert, reverse, first, second)
    summary.update(targets=len(result), complete_mapped_pairs=pairs,
                   mapped_without_mapped_partner=len(reads) - 2 * pairs)
    return result


def manifest(path, build, panel, reference):
    shifts = {}
    with path.open("x", encoding="ascii", newline="") as out:
        row = csv.writer(out, delimiter="\t", lineterminator="\n").writerow
        row(["[Probes]"])
        row(["Target ID", "ULSO Sequence", "DLSO Sequence"])
        for xn, t in panel.items():
            row([xn, t.second, rc(t.first)])
        row(["[Targets]"])
        row(["TargetA", "TargetB", "Target Number", "Chromosome", "Start Position", "End Position",
             "Probe Strand", "Sequence", "Species", "Build ID"])
        for xn, t in panel.items():
            origin, dna = reference[t.chrom]
            index = dna.find(t.insert)
            if index < 0 or dna.find(t.insert, index + 1) >= 0:
                raise ValueError("Target must have one exact match in the control interval")
            start = origin + 1 + index
            shifts[xn] = start - t.start
            left, right = (t.second, t.first) if t.reverse else (t.first, t.second)
            row([xn, xn, 1, t.chrom, start - len(left), start + len(t.insert) + len(right) - 1,
                 "-" if t.reverse else "+", rc(t.insert) if t.reverse else t.insert,
                 "Homo sapiens", build])
    return shifts


def compare(table, expected, shifts, reference):
    counts = Counter(mapped_input=len(expected), aligned=0, rejected=0, exact=0)
    differences, rejected = Counter(), Counter()
    pending = expected.copy()
    with table.open(encoding="utf-8", newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        fields = ("target_a", "chromosome", "strand", "position", "cigar", "nm")
        if not {"read_id", "mate", "status", *fields}.issubset(rows.fieldnames or []):
            raise ValueError("Missing reads.tsv columns")
        for row in rows:
            r = pending.pop(row["read_id"])
            if row["mate"] != str(r.mate) or not row["status"]:
                raise ValueError("Wrong mate or missing status")
            if row["status"] != "aligned":
                counts["rejected"] += 1
                rejected[row["status"]] += 1
                continue
            counts["aligned"] += 1
            if row["strand"] not in ("+", "-"):
                raise ValueError("Missing strand")
            seq = rc(r.original) if row["strand"] == "-" else r.original
            replay(seq, int(row["position"]), row["cigar"], int(row["nm"]), reference[row["chromosome"]])
            values = (r.target, r.chrom, "-" if r.reverse else "+",
                      str(r.pos + shifts[r.target]), r.cigar, str(r.nm))
            errors = [key for key, value in zip(fields, values) if row[key] != value]
            if errors:
                differences[",".join(errors)] += 1
                counts.update(key + "_different" for key in errors)
            else:
                counts["exact"] += 1
    if pending or not counts["exact"]:
        raise ValueError("Missing output rows or no exact BAM matches in this mate group")
    return {**counts, "differences": dict(differences), "rejection_statuses": dict(rejected)}


def verify(ref: Path, temp: Path, run, profile="truseq") -> dict:
    """Run each mapped mate separately. hg38 comparisons require identical target sequence."""
    references = {"hg19": {chrom: (start, checked(ref, chrom + ".txt").decode("ascii"))
                           for chrom, (start, _) in fetch.INTERVALS.items()}}
    if hasattr(fetch, "HG38_INTERVALS"):
        references["hg38"] = {chrom: (start, checked(ref, f"hg38-{chrom}.txt").decode("ascii"))
                              for chrom, (start, _) in fetch.HG38_INTERVALS.items()}
    fixtures = {name: archive(ref, name) for name in fetch.OFFSETS}
    all_reads = [r for reads, _ in fixtures.values() for r in reads]
    if len(all_reads) != 6220:
        raise ValueError("Expected all 6,220 mapped Pisces controls")
    summary = {"mapped": len(all_reads), "distinct_names": len({r.name for r in all_reads}),
               "distinct_sequences": len({r.original for r in all_reads}),
               "unmapped_skipped": sum(info["unmapped_skipped"] for _, info in fixtures.values()),
               "scope": "Same reads inform surrogate probes and target boundaries. No original manifest. "
                        "hg38 uses exact interval sequence matches to hg19, not archived hg38 alignments.",
               "fixtures": {}, "totals": {}}
    panels = {}
    for name in sorted(fixtures, key=lambda n: n == "small_S1.bam"):
        reads, info = fixtures[name]
        donors = panels["example_S1.bam"].values() if name == "small_S1.bam" else ()
        panels[name] = targets(reads, references["hg19"], donors, info)
        summary["fixtures"][Path(name).stem] = info
    with TemporaryDirectory(dir=temp) as scratch:
        work = Path(scratch)
        for build, reference in references.items():
            total = Counter()
            for name, (reads, info) in fixtures.items():
                label = Path(name).stem + "-" + build
                path = work / (label + ".txt")
                shifts = manifest(path, build, panels[name], reference)
                info[build] = {}
                for mate in (1, 2):
                    expected = {f"r{i}": r for i, r in enumerate(reads) if r.mate == mate}
                    if not expected:
                        continue
                    group = label + f"-R{mate}"
                    fastq = work / (group + ".fastq")
                    with fastq.open("xb") as out:
                        for rid, r in expected.items():
                            qual = r.qual[::-1] if r.reverse else r.qual
                            out.write(f"@{rid}\n{r.original}\n+\n".encode("ascii"))
                            out.write(bytes(q + 33 for q in qual) + b"\n")
                    output = run(group, "--input", str(fastq), "--read", str(mate), "--manifest",
                                 str(path), "--layout", "read1", "--build", build, "--profile", profile)
                    result = compare(output / "reads.tsv", expected, shifts, reference)
                    info[build][f"R{mate}"] = result
                    total.update({key: value for key, value in result.items() if isinstance(value, int)})
            expected = {
                "truseq": dict(mapped_input=6220, aligned=6194, rejected=26, exact=6187,
                               cigar_different=7, nm_different=6, position_different=3),
                "msr22": dict(mapped_input=6220, aligned=6214, rejected=6, exact=6205,
                              cigar_different=9, nm_different=6, position_different=4)
            }
            if dict(total) != expected[profile]:
                raise ValueError(f"Changed historical {profile} differences on {build}: {dict(total)}")
            summary["totals"][build] = dict(total)
    return {"status": "PASS", **summary}
