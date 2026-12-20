# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent tests with a public human cancer panel and synthetic pairs.

The supplied panel is separate from the historical BAM fixtures and R006.
Each pair spans its insert exactly. A second run includes the opposite
probe to expose read-through competition from overlapping target rows.
"""
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
from decimal import Decimal
import io
from pathlib import Path
import re
import struct
from typing import NamedTuple
import zipfile
import zlib

import fetch


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class Target(NamedTuple):
    row: int
    a: str
    b: str
    number: str
    chrom: str
    start: int             # leftmost insert base, 1-based
    strand: str            # R1 on the genome
    leader: tuple          # R1 and R2 in sequencing orientation
    sequence: str          # insert in R1 orientation

    def reverse(self, mate):
        return (mate == 1) == (self.strand == "-")

    def read(self, mate, through):
        insert = self.sequence if mate == 1 else rc(self.sequence)
        return self.leader[mate-1] + insert + (rc(self.leader[2-mate]) if through else "")

    def labels(self):
        return dict(target_row=self.row, target_a=self.a, target_b=self.b,
                    target_number=self.number, chromosome=self.chrom)


def checked(ref, name):
    contents = (ref / name).read_bytes()
    fetch.check(contents, name)
    return contents


def panel(ref):
    with zipfile.ZipFile(io.BytesIO(checked(ref, "manifest.zip"))) as archive:
        contents = archive.read(fetch.ARCHIVE_MEMBER)
    lines = contents.decode("utf-8-sig").splitlines()
    i = next(i for i, s in enumerate(lines) if s.startswith("[Probes]"))
    j = next(i for i, s in enumerate(lines) if s.startswith("[Targets]"))
    probes = {p["Target ID"]: p for p in csv.DictReader(lines[i+1:j], delimiter="\t")}
    targets = []
    for index, row in enumerate(csv.DictReader(lines[j+1:], delimiter="\t"), 1):
        a, b = row["TargetA"], row["TargetB"]
        leaders = rc(probes[b]["DLSO Sequence"]), probes[a]["ULSO Sequence"]
        start, end = int(row["Start Position"]), int(row["End Position"])
        strand, seq = row["Probe Strand"], row["Sequence"]
        require(row["Build ID"] == "hg19" and strand in ("+", "-")
                and end - start + 1 == len(seq) + sum(map(len, leaders)), f"Invalid target {index}")
        left = len(leaders[0 if strand == "+" else 1])
        targets.append(Target(index, a, b, row["Target Number"], row["Chromosome"],
                              start + left, strand, leaders, seq))
    require((len(probes), len(targets)) == (212, 225), "Unexpected public panel size")
    return contents, targets


def overlaps(ref, targets):
    # Use all overlapping bases, including terminal probes, once per target.
    checks = []
    for chrom, (lo, hi) in fetch.HG19_INTERVALS.items():
        genome = checked(ref, chrom + ".txt").decode("ascii")
        for target in targets:
            if target.chrom != chrom:
                continue
            mate = 1 if target.strand == "+" else 2
            dna = target.read(mate, True)
            origin = target.start - 1 - len(target.leader[mate-1])
            a, b = max(lo, origin), min(hi, origin + len(dna))
            if a < b:
                mismatches = sum(x != y for x, y in zip(dna[a-origin:b-origin], genome[a-lo:b-lo], strict=True))
                checks.append(dict(row=target.row, chromosome=chrom, strand=target.strand,
                                   start_1based=a+1, end_inclusive=b, bases=b-a,
                                   complete=b-a == len(dna), mismatches=mismatches))
    complete = {(c["chromosome"], c["strand"]) for c in checks if c["complete"]}
    require({("chr1", "+"), ("chr12", "+"), ("chr3", "-")} <= complete, "Missing hg19 controls")
    require(not any(c["mismatches"] for c in checks), f"hg19 disagreement: {checks}")
    return checks


def competing_score(query, template):
    """Local affine score in 1/10000 units, evaluated only on competing rows.

    Enumerate gap lengths directly. This uses no traceback or affine-state
    recurrence from the implementation being tested. A gap stays in band
    when both of its endpoints do. The truseq comparison band is +/-25.
    """
    scores = {}
    for i, base in enumerate(query, 1):
        for j in range(max(1, i-25), min(len(template), i+25) + 1):
            value = scores.get((i-1, j-1), 0) + (100000 if base == template[j-1] else -90000)
            for k in range(1, min(i-1, i-j+25) + 1):
                value = max(value, scores[i-k, j] - 150000 - (k-1)*66667)
            for k in range(1, min(j-1, j-i+25) + 1):
                value = max(value, scores[i, j-k] - 150000 - (k-1)*66667)
            scores[i, j] = max(0, value)
    return max(scores.values())


def best(targets, source, query, mate):
    # The source insert is an exact match. No shorter target can tie it.
    scores = {source.row: len(source.sequence)*100000}
    candidates = 0
    for other in targets:
        probe = other.leader[mate-1]
        if len(query) <= len(probe) or sum(x != y for x, y in zip(query, probe)) > 1:
            continue
        candidates += 1
        if other == source or len(other.sequence) < len(source.sequence):
            continue
        template = other.sequence if mate == 1 else rc(other.sequence)
        scores[other.row] = competing_score(query[len(probe):], template)
    top = max(scores.values())
    return candidates, top, sorted(k for k, v in scores.items() if v == top)


def compare(actual, expected, context):
    for key, wanted in expected.items():
        require(actual[key] == str(wanted), f"{context} {key}: {actual[key]} instead of {wanted}")


def replay(row, target, mate, query, score, exact, through):
    """Check clipping and every aligned base, permitting equal-score gap placements."""
    reverse = target.reverse(mate)
    seq = rc(query) if reverse else query
    template = target.sequence if target.strand == "+" else rc(target.sequence)
    cigar = row["cigar"]
    require(re.fullmatch(r"(?:[1-9]\d*S)?(?:[1-9]\d*[MID])+(?:[1-9]\d*S)?", cigar),
            f"Invalid panel CIGAR {cigar}")
    if exact:
        clips = [len(target.leader[mate-1]), len(target.leader[2-mate]) if through else 0]
        left, right = clips[::-1] if reverse else clips
        expected = (f"{left}S" if left else "") + f"{len(template)}M" + (f"{right}S" if right else "")
        compare(row, dict(cigar=expected, position=target.start, nm=0), row["read_id"])
    ops = re.findall(r"(\d+)([MIDS])", cigar)
    prefix, op = ops[-1 if reverse else 0]
    require(op == "S" and int(prefix) >= len(target.leader[mate-1]), "Probe bases were aligned")
    i = substitutions = gaps = edits = value = longest = 0
    j = int(row["position"]) - target.start
    require(j >= 0, "Alignment before target")
    for n, op in ops:
        n = int(n)
        if op == "M":
            diff = sum(a != b for a, b in zip(seq[i:i+n], template[j:j+n], strict=True))
            substitutions += diff
            value += (n-diff)*100000 - diff*90000
        elif op in "ID":
            gaps += 1
            edits += n
            longest = max(longest, n)
            value -= 150000 + (n-1)*66667
        i += n if op != "D" else 0
        j += n if op in "MD" else 0
    require(i == len(seq) and j <= len(template) and score == value, "Invalid panel CIGAR replay")
    compare(row, dict(nm=substitutions+edits, substitutions=substitutions, indels=gaps,
                      max_indel=longest, strand="-" if reverse else "+", **target.labels()), row["read_id"])
    return seq


def tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def index(path, references):
    """Read the BAI chunks and linear offsets used for overlap queries."""
    stream = io.BytesIO(path.read_bytes())

    def uint():
        return struct.unpack("<I", stream.read(4))[0]

    require(stream.read(4) == b"BAI\1" and uint() == references, "BAI header mismatch")
    chunks, offsets = {}, {}
    for rid in range(references):
        for _ in range(uint()):
            key = rid, uint()
            chunks[key] = [struct.unpack("<QQ", stream.read(16)) for _ in range(uint())]
        offsets[rid] = [struct.unpack("<Q", stream.read(8))[0] for _ in range(uint())]
    require(len(stream.read()) in (0, 8), "Invalid BAI footer")
    return chunks, offsets


def unpack_bam(path):
    # Retain the block locations for checking BAI virtual offsets.
    raw, data = path.read_bytes(), io.BytesIO()
    bases, blocks = [], []
    pos = 0
    while pos < len(raw):
        require(raw[pos+10:pos+16] == b"\x06\x00BC\x02\x00", "Expected BGZF block")
        size = struct.unpack_from("<H", raw, pos+16)[0] + 1
        bases.append(data.tell())
        blocks.append(pos)
        data.write(zlib.decompress(raw[pos:pos+size], wbits=31))
        pos += size
    require(pos == len(raw) and bases[-1] == data.tell(), "Expected final empty BGZF block")
    data.seek(0)

    def virtual(offset):
        k = bisect_right(bases, offset) - 1
        return (blocks[k] << 16) + offset - bases[k]

    return data, virtual


def verify_bam(out, decisions):
    stream, virtual = unpack_bam(out / "reads.bam")

    def integer():
        return struct.unpack("<i", stream.read(4))[0]

    require(stream.read(4) == b"BAM\1" and b"SO:coordinate" in stream.read(integer()), "BAM header")
    refs = [(stream.read(integer())[:-1].decode("ascii"), integer()) for _ in range(integer())]
    chunks, offsets = index(out / "reads.bai", len(refs))
    prev, remaining, indexed = (-1, -1), set(decisions), 0
    while size := stream.read(4):
        offset = virtual(stream.tell()-4)
        rec = stream.read(struct.unpack("<i", size)[0])
        rid, pos, info, flags, length, mid, mpos, _ = struct.unpack_from("<iiIIiiii", rec)
        n, k, flag = info & 255, flags & 65535, flags >> 16
        name = rec[32:31+n].decode("ascii")
        mate = 1 if flag & 64 else 2
        key = name, mate
        require(key in remaining and flag & 192 in (64, 128) and flag & 1, "Unexpected BAM read")
        remaining.remove(key)
        row, seq = decisions[key]
        other = decisions[name, 3-mate][0]
        coordinate = (rid if rid >= 0 else len(refs), pos)
        require(prev <= coordinate, "BAM out of coordinate order")
        prev = coordinate
        require(bool(flag & 2) == (row["proper_pair"] == "true")
                and bool(flag & 4) == (row["status"] != "aligned")
                and bool(flag & 8) == (other["status"] != "aligned"), f"BAM flags {key}")
        ops = struct.unpack_from(f"<{k}I", rec, 32+n)
        cigar = "".join(str(op >> 4) + "MIDNSHP=X"[op & 15] for op in ops)
        start = 32+n+k*4
        end = start + (length+1)//2
        read = "".join("=ACMGRSVTWYHKDBN"[v] for b in rec[start:end] for v in (b >> 4, b & 15))[:length]
        require(read == seq and rec[end:end+length] == bytes([40])*len(seq), f"BAM sequence or quality {key}")
        if not flag & 8:
            require(mid >= 0 and refs[mid][0] == other["chromosome"] and mpos+1 == int(other["position"])
                    and bool(flag & 32) == (other["strand"] == "-"), f"BAM mate {key}")
        if flag & 4:
            require(not ops, "Unmapped BAM read with CIGAR")
            continue
        require(rid >= 0 and refs[rid][0] == row["chromosome"] and pos+1 == int(row["position"])
                and bool(flag & 16) == (row["strand"] == "-") and cigar == row["cigar"], f"BAM mapping {key}")
        require(offsets[rid][pos >> 14] <= offset and
                any(a <= offset < b for a, b in chunks[rid, info >> 16]), f"BAI missed {key}")
        indexed += 1
    require(not remaining, "Incomplete BAM")
    return {"records": len(decisions), "mapped_records_verified_in_bai": indexed}


def verify_run(temp, manifest, targets, run, through):
    label = "panel-through" if through else "panel-insert"
    paths = [temp / f"{label}.{mate}.fastq" for mate in (1, 2)]
    expected = {}
    for mate, path in enumerate(paths, 1):
        with path.open("x", encoding="ascii", newline="\n") as stream:
            for source in targets:
                name = f"panel{source.row:03}"
                query = source.read(mate, through)
                stream.write(f"@{name}\n{query}\n+\n{'I'*len(query)}\n")
                expected[name, mate] = (source, query, *best(targets, source, query, mate))
    out = run(label, "--input", str(paths[0]), "--mates", str(paths[1]), "--manifest", str(manifest),
              "--layout", "read1", "--build", "hg19", "--profile", "truseq")
    counts, status, choices = Counter(), Counter(), Counter()
    discrepancies, decisions = [], {}
    for row in tsv(out / "reads.tsv"):
        name, mate = row["read_id"], int(row["mate"])
        key = name, mate
        require(key in expected and key not in decisions, f"Unexpected panel read {key}")
        source, query, candidates, score, winners = expected[key]
        other = expected[name, 3-mate][-1]
        aligned = len(winners) == 1
        proper = aligned and winners == other
        call = "aligned" if aligned else "ambiguous"
        compare(row, dict(status=call, candidates=candidates, ties=len(winners),
                          proper_pair=str(proper).lower()), key)
        require(Decimal(row["score"])*10000 == score, f"Panel best score mismatch {key}")
        status[call] += 1
        choices[candidates] += 1
        exact = winners == [source.row]
        if not exact:
            discrepancies.append(dict(source=source.row, mate=mate, best_rows=winners,
                                      intended_score=len(source.sequence)*10, best_score=row["score"]))
        if aligned:
            target = targets[winners[0]-1]
            seq = replay(row, target, mate, query, score, exact, through)
            counts[target.row, mate] += 1
            counts[target.row, 0] += int(mate == 1 and proper)
        else:
            require(not any(row[k] for k in ("target_row", "target_a", "target_b", "target_number",
                                             "position", "chromosome", "strand", "cigar", "nm")),
                    f"Tied panel read was placed {key}")
            seq = query
        decisions[key] = row, seq
    require(decisions.keys() == expected.keys(), "Incomplete panel TSV")
    coverage = tsv(out / "coverage.tsv")
    proper = sum(counts[t.row, 0] for t in targets)
    require(len(coverage) == len(targets), "Incomplete target coverage")
    for target, row in zip(targets, coverage, strict=True):
        compare(row, dict(**target.labels(), insert_start=target.start,
                          insert_end=target.start+len(target.sequence)-1, r1=counts[target.row, 1],
                          r2=counts[target.row, 2], proper_pairs=counts[target.row, 0]), target.row)
    metrics = {r["metric"]: r["value"] for r in tsv(out / "summary.tsv")}
    compare(metrics, dict(targets=len(targets), reads=len(expected), mapped=status["aligned"],
                          proper_pairs=proper, unresolved_pairs=len(targets)-proper), label)
    return dict(reads=len(expected), intended_target=len(expected)-len(discrepancies),
                different_target=len(discrepancies)-status["ambiguous"], ambiguous=status["ambiguous"],
                proper_pairs=proper, unresolved_pairs=len(targets)-proper,
                reads_by_candidate_count={str(k): v for k, v in sorted(choices.items())},
                source_exceptions=discrepancies, bam=verify_bam(out, decisions))


def verify(ref: Path, temp: Path, run):
    contents, targets = panel(ref)
    comparisons = overlaps(ref, targets)
    manifest = temp / "panel.txt"
    with manifest.open("xb") as stream:
        stream.write(contents)
    return dict(status="PASS", scope="Synthetic pairs on a separate public hg19 human cancer panel",
                targets=len(targets), mixed_probe_rows=sum(t.a != t.b for t in targets),
                strands=dict(Counter(t.strand for t in targets)), hg19_overlaps=comparisons,
                hg19_bases_per_target_summed=sum(c["bases"] for c in comparisons),
                insert_only=verify_run(temp, manifest, targets, run, False),
                with_opposite_probe=verify_run(temp, manifest, targets, run, True),
                warning="PASS checks the scoring and files. Inspect alternate and tied rows before "
                        "using mappings. These synthetic controls cannot establish historical Isis parity.")
