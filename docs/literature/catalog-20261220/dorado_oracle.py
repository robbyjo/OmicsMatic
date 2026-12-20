# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent BAM oracle for small, single-modification Dorado 6mA comparisons.

All alignment blocks contribute to the multiset hash. Only primary records
contribute to sequence and modification totals. No names or sequences are
returned. Memory use includes one 32-byte digest per alignment.
"""
import gzip
from hashlib import sha256
import struct
import zlib


_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
_INTS = dict(zip(b"cCsSiI", "bBhHiI"))
_WIDTH = {code: struct.calcsize("<" + fmt) for code, fmt in _INTS.items()}
_WIDTH.update({ord("f"): 4, ord("d"): 8})


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _read(stream, length):
    _require(length >= 0, "Negative BAM field length")
    data = stream.read(length)
    _require(len(data) == length, "Truncated BAM")
    return data


def _int(data):
    return struct.unpack("<i", data)[0]


def _header(stream):
    _require(_read(stream, 4) == b"BAM\1", "Expected BAM magic")
    text = _read(stream, _int(_read(stream, 4)))
    lines = sorted(line for line in text.splitlines() if line.startswith(b"@RG\t"))
    groups = set()
    for line in lines:
        ids = [f[3:] for f in line.split(b"\t") if f.startswith(b"ID:")]
        _require(len(ids) == 1 and ids[0] and ids[0] not in groups, "Invalid BAM read group")
        groups.add(ids[0])
    _require(groups, "Missing BAM read groups")
    count = _read(stream, 4)
    _require(_int(count) > 0, "Missing BAM reference dictionary")
    reference = sha256(count)
    for _ in range(_int(count)):
        size = _read(stream, 4)
        name = _read(stream, _int(size))
        length = _read(stream, 4)
        _require(len(name) > 1 and name.endswith(b"\0") and _int(length) > 0, "Invalid reference entry")
        reference.update(size + name + length)
    group_hash = sha256(b"".join(line + b"\n" for line in lines)).hexdigest()
    return groups, group_hash, reference.hexdigest()


def _tags(block, start):
    """Walk all auxiliary fields without interpreting unrelated data as tags."""
    tags = {}
    seen = set()
    i = start
    while i < len(block):
        _require(i + 3 <= len(block), "Truncated BAM tag")
        key, kind = block[i:i + 2], block[i + 2]
        i += 3
        _require(key not in seen, "Duplicate BAM tag")
        seen.add(key)
        if kind in _WIDTH or kind == ord("A"):
            end = i + _WIDTH.get(kind, 1)
        elif kind in b"ZH":
            end = block.find(b"\0", i) + 1
            _require(end, "Unterminated BAM string")
        elif kind == ord("B"):
            _require(i + 5 <= len(block) and block[i] in _WIDTH, "Invalid BAM array")
            count = struct.unpack_from("<I", block, i + 1)[0]
            end = i + 5 + count * _WIDTH[block[i]]
        else:
            raise ValueError("Unknown BAM auxiliary field type")
        _require(end <= len(block), "Truncated BAM tag payload")
        if key in (b"MM", b"ML", b"MN", b"RG"):
            if key == b"ML":
                _require(kind == ord("B") and block[i] == ord("C"), "Expected unsigned ML:B:C")
                tags[key] = block[i + 5:end]
            elif key == b"MN":
                _require(kind in _INTS, "Expected integer MN")
                tags[key] = struct.unpack_from("<" + _INTS[kind], block, i)[0]
            else:
                _require(kind == ord("Z"), "Expected MM and RG to be strings")
                tags[key] = block[i:end - 1]
        i = end
    return tags


def _primary(block, flags, length, seq, tags, groups):
    _require(length > 0, "Missing primary sequence")
    _require(tags.get(b"RG") in groups, "Primary read group missing or unknown")
    _require(tags.get(b"MN", length) == length, "MN does not match sequence length")
    _require(b"MM" in tags and b"ML" in tags, "Missing primary MM or ML tag")
    # BAM packs two bases per byte, high nibble first. On a reverse alignment,
    # the original strand's A is encoded as T. Ignore the unused last nibble.
    code = 8 if flags & 16 else 1
    pairs = block[seq:seq + length // 2]
    adenines = sum((b >> 4 == code) + (b & 15 == code) for b in pairs)
    if length % 2:
        adenines += block[seq + length // 2] >> 4 == code

    mm, ml = tags[b"MM"], tags[b"ML"]
    _require(mm.endswith(b";"), "Unterminated MM group")
    group, *skips = mm[:-1].split(b",")
    _require(group in (b"A+a?", b"A+a.", b"A+a"), "Expected a single A+a MM group")
    _require(len(skips) == len(ml), "MM and ML event counts differ")
    consumed = 0
    for delta in skips:
        _require(delta.isdigit() and len(delta) <= 10, "Invalid MM delta")
        consumed += int(delta) + 1
        _require(consumed <= adenines, "MM delta exceeds original adenine count")
    return adenines, len(ml), sum(ml)


def _inspect(stream):
    groups, rg_hash, ref_hash = _header(stream)
    primary = mapped = bases = adenines = calls = ml_sum = 0
    hashes = []
    while size := stream.read(4):
        _require(len(size) == 4 and _int(size) >= 32, "Invalid BAM block size")
        block = _read(stream, _int(size))
        h = sha256(size)
        h.update(block)
        hashes.append(h.digest())
        cigar_count, flags, length = struct.unpack_from("<HHi", block, 12)
        name_end = 32 + block[8]
        seq = name_end + 4 * cigar_count
        aux = seq + (length + 1) // 2 + length
        _require(length >= 0 and block[8] > 1 and aux <= len(block)
                 and block[name_end - 1] == 0, "Invalid BAM record layout")
        tags = _tags(block, aux)
        if flags & (0x100 | 0x800):
            continue
        a, n, total = _primary(block, flags, length, seq, tags, groups)
        primary += 1
        mapped += int((flags & 4) == 0)
        bases += length
        adenines += a
        calls += n
        ml_sum += total

    # A sorted sequence of fixed-width digests preserves duplicates and ignores
    # thread-dependent output order, but retains changes to any field or tag.
    alignments = sha256()
    for digest in sorted(hashes):
        alignments.update(digest)
    return dict(records=len(hashes), primary=primary, mapped_primary=mapped, primary_bases=bases,
                adenines=adenines, calls=calls, ml_sum=ml_sum, read_groups_sha256=rg_hash,
                alignments_sha256=alignments.hexdigest(), reference_sha256=ref_hash)


def inspect(path):
    """Verify a complete aligned Dorado BAM and return aggregate metrics and hashes."""
    with open(path, "rb") as raw:
        _require(raw.read(4) == b"\x1f\x8b\x08\x04", "Expected BGZF-compressed BAM")
        _require(raw.seek(0, 2) >= len(_EOF), "Truncated BGZF stream")
        raw.seek(-len(_EOF), 2)
        _require(raw.read() == _EOF, "Missing BGZF EOF block")
        raw.seek(0)
        try:
            with gzip.GzipFile(fileobj=raw, mode="rb") as stream:
                return _inspect(stream)
        except (EOFError, gzip.BadGzipFile, zlib.error) as error:
            raise ValueError("Corrupt or incomplete compressed BAM") from error
