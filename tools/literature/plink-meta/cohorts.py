#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare two independent public Parkinson GWAS comparators for the P072 PLINK checks.

Run python cohorts.py DIR OUT with DIR/BBJ.prefix and DIR/EUR.prefix containing
the first 16 MiB of each pinned hum0197 ZIP. No network access or decompression
of an incomplete member is needed. OUT must be new. These are comparison data,
not the original P072 analysis cohorts.
"""

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import struct
import zlib


# Selected release metadata from P072-PUBLIC-PD-REFERENCES.json, kept here so
# the extractor also runs without a checkout of the older PESCA validation.
LOCK_SHA256 = "80f00ea26d0b3b0861ef87dc77d3b55e3f65e72879a4d837da3ba9844c1621d7"
RELEASES = {
    "BBJ": dict(
        source="https://humandbs.dbcls.jp/files/hum0197/hum0197.v3.BBJ.PD.v1.zip",
        etag='"f00888582e212b351069e788b3fa68f3-24"',
        archive_bytes=1560167979,
        archive_sha256="eea111f9ca8ad63887b7b0040ecd3925d9eabec19384897725855daab587d7b2",
        member="hum0197.v3.BBJ.PD.v1/GWASsummary_Parkinsons_Disease_Japanese_SakaueKanai2020.auto.txt.gz",
        member_bytes=1526718699, member_crc32="a62d7c9d",
        prefix_sha256="7b6e91a0ab87d9311472a815a177dc53512216febb710154446152e9547ef47a",
        dictionary="https://humandbs.dbcls.jp/files/hum0197/Dictfile_BBJ.html"),
    "EUR": dict(
        source="https://humandbs.dbcls.jp/files/hum0197/hum0197.v3.EUR.PD.v1.zip",
        etag='"12290464d0050fbb256b740b1135bfd1-8"',
        archive_bytes=523537738,
        archive_sha256="f4d329acbfab262c204439daa4e1fcf00ae110efdfb7ced6354ce93572ad920f",
        member="hum0197.v3.EUR.PD.v1/GWASsummary_Parkinsons_Disease_EUR_SakaueKanai2020.auto.txt.gz",
        member_bytes=508281070, member_crc32="ff137763",
        prefix_sha256="534ccecd3506933e92f8c602e2cbf926c62b30dae51241b24e56da4b95c8502d",
        dictionary="https://humandbs.dbcls.jp/files/hum0197/Dictfile_EUR.html"),
}
PREFIX_BYTES = 16 * 1024 * 1024
END = 10_000_000
BASES = {"A", "C", "G", "T"}
HEADER = b"CHROMOSOME\tPOSITION\tMARKERNAME\tEA\tNEA\tBETA\tSE\n"
ZIP_LOCAL = struct.Struct("<4s5H3I2H")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_prefix(directory, population, release):
    path = directory / (population + ".prefix")
    require(path.is_file() and path.stat().st_size == PREFIX_BYTES,
            f"Supply exactly {PREFIX_BYTES} initial ZIP bytes for {population}")
    raw = path.read_bytes()
    require(len(raw) == PREFIX_BYTES and hashlib.sha256(raw).hexdigest() == release["prefix_sha256"],
            f"{population} prefix checksum mismatch. Restore the pinned byte range")
    magic, _, flags, method, _, _, crc, size, original, n, extra = ZIP_LOCAL.unpack_from(raw)
    require(magic == b"PK\x03\x04" and flags == method == 0,
            "Expected an unencrypted stored ZIP member with local CRC and sizes")
    name = raw[ZIP_LOCAL.size:ZIP_LOCAL.size + n].decode("ascii")
    require(name == release["member"] and size == original == release["member_bytes"]
            and f"{crc:08x}" == release["member_crc32"], "First ZIP member differs from the release lock")
    offset = ZIP_LOCAL.size + n + extra
    require(offset < len(raw) < offset + size, "Expected a partial autosomal member")
    return raw, offset


def complete_lines(raw, offset, info):
    """Verify each complete BGZF block. A text record can span consecutive blocks."""
    carry = b""
    blocks = 0
    while len(raw) - offset >= 18:
        require(raw[offset:offset + 4] == b"\x1f\x8b\x08\x04"
                and raw[offset + 10:offset + 16] == b"\x06\x00BC\x02\x00",
                "Unexpected BGZF block header")
        size = struct.unpack_from("<H", raw, offset + 16)[0] + 1
        require(26 <= size <= 65536, "Invalid BGZF block size")
        if offset + size > len(raw):
            break
        block = raw[offset:offset + size]
        crc, length = struct.unpack_from("<II", block, size - 8)
        inflater = zlib.decompressobj(wbits=31)
        payload = inflater.decompress(block, 65537)
        require(inflater.eof and not inflater.unused_data and not inflater.unconsumed_tail
                and 0 < length == len(payload) <= 65536 and zlib.crc32(payload) == crc,
                "Invalid or truncated complete BGZF block")
        blocks += 1
        offset += size
        lines = (carry + payload).split(b"\n")
        carry = lines.pop()
        for line in lines:
            yield line.removesuffix(b"\r").decode("ascii").split("\t")
    info.update(complete_bgzf_blocks=blocks, truncated_block_bytes=len(raw) - offset,
                partial_row_bytes=len(carry))


def valid_stats(beta, se, p):
    try:
        return math.isfinite(float(beta)) and 0 < float(se) < math.inf and 0 < float(p) <= 1
    except ValueError:
        return False


def cohort(directory, population):
    release = RELEASES[population]
    raw, offset = read_prefix(directory, population, release)
    info = dict(release, prefix_bytes=len(raw), zip_payload_offset=offset)
    rows = complete_lines(raw, offset, info)
    header = next(rows, [])
    required = ("v", "CHR", "POS", "Allele1", "Allele2", "BETA", "SE", "p.value")
    require(len(header) == len(set(header)) and set(required) <= set(header),
            f"Unexpected {population} summary header")
    iv, ic, ip, ia, ib, ibeta, ise, ipval = (header.index(field) for field in required)
    excluded = Counter(outside_interval=0, non_snp_or_equal_alleles=0,
                       invalid_or_missing_statistics=0, repeated_marker=0)
    pending = {}
    counts = Counter()
    last = (0, 0)
    n = 0
    for n, fields in enumerate(rows, 1):
        require(len(fields) == len(header), f"{population} record {n} has inconsistent width")
        chrom, pos = int(fields[ic]), int(fields[ip])
        require(1 <= chrom <= 22 and pos > 0 and (chrom, pos) >= last,
                f"{population} record {n} is invalid or out of order. Cannot infer interval coverage")
        last = chrom, pos
        if n == 1:
            info["first_coordinate"] = last
        # Continue checking the rest of the prefix after leaving the interval.
        if chrom != 1 or pos > END:
            excluded["outside_interval"] += 1
            continue
        nea, ea = fields[ia], fields[ib]
        if nea not in BASES or ea not in BASES or nea == ea:
            excluded["non_snp_or_equal_alleles"] += 1
            continue
        require(fields[iv].lstrip("0") == f"{chrom}:{pos}:{nea}:{ea}",
                f"{population} record {n} has an inconsistent variant identifier")
        beta, se = fields[ibeta], fields[ise]
        if not valid_stats(beta, se, fields[ipval]):
            excluded["invalid_or_missing_statistics"] += 1
            continue
        key = (pos, min(nea, ea), max(nea, ea))
        counts[key] += 1
        pending[key] = ea, nea, beta, se
    require(info.get("first_coordinate", (2, 0)) <= (1, END) < last,
            f"{population} sorted prefix does not span the requested interval")
    retained = {key: row for key, row in pending.items() if counts[key] == 1}
    excluded["repeated_marker"] = sum(count for count in counts.values() if count > 1)
    require(retained and len(retained) + sum(excluded.values()) == n, "Row accounting failed")
    positions = Counter(key[0] for key in retained)
    info.update(complete_rows=n, last_coordinate=last, in_interval=n - excluded["outside_interval"],
                excluded=dict(excluded), retained=len(retained), unique_positions=len(positions),
                positions_with_multiple_markers=sum(count > 1 for count in positions.values()),
                prefix_coordinate_order_verified=True)
    return retained, info


def table(rows):
    result = bytearray(HEADER)
    for key in sorted(rows):
        pos, first, second = key
        ea, nea, beta, se = rows[key]
        result.extend(f"1\t{pos}\t1:{pos}:{first}:{second}\t{ea}\t{nea}\t{beta}\t{se}\n".encode("ascii"))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, metavar="DIR")
    parser.add_argument("out", type=Path, metavar="OUT")
    args = parser.parse_args()
    data, summaries = {}, {}
    for population in RELEASES:
        data[population], summaries[population] = cohort(args.directory, population)
    bbj, eur = data["BBJ"], data["EUR"]
    shared = bbj.keys() & eur.keys()
    require(shared, "No shared clean markers in the comparator interval")
    flips = sum(bbj[k][0] != eur[k][0] for k in shared)
    report = dict(
        source_accession="hum0197", source_publication="10.1038/s41588-021-00931-x",
        scope="Independent public Parkinson GWAS comparison, not the authors' P072 cohorts.",
        source_lock_sha256=LOCK_SHA256, range=f"bytes=0-{PREFIX_BYTES - 1}",
        integrity="ZIP member identity, sizes and CRC are checked against the local header. "
                  "Prefix SHA-256 and each complete BGZF CRC and length are verified. "
                  "Full-member CRC, archive hashes and ETags are release metadata, not recomputed.",
        interval="hg19 chr1:1-10000000 inclusive",
        coverage="Complete records from all complete prefix blocks, verified sorted through positions "
                 "past the endpoint in each prefix. No claim about the unread archive suffix.",
        selection="Keep distinct A/C/G/T allele pairs with finite BETA, positive finite SE and 0 < p.value <= 1. "
                  "Exclude every copy of a repeated eligible unordered marker within a cohort.",
        orientation="EA=Allele2 (ALT), NEA=Allele1 (REF). BETA and SE retain input text. No sign or strand changes.",
        marker="1:POS:lexically_first_allele:lexically_second_allele. Sorted by numeric POS then allele pair.",
        intersection=len(shared), flips=flips, same_orientation=len(shared) - flips,
        flip_definition="Shared markers where source effect alleles differ before any alignment.",
        bbj_only=len(bbj) - len(shared), eur_only=len(eur) - len(shared),
        cohorts=summaries)
    args.out.mkdir(parents=True, exist_ok=False)
    for population, rows in data.items():
        content = table(rows)
        name = population + ".tsv"
        with (args.out / name).open("xb") as out:
            out.write(content)
        summaries[population].update(table=name, table_bytes=len(content),
                                     table_sha256=hashlib.sha256(content).hexdigest())
    with (args.out / "cohorts.json").open("x", encoding="utf8", newline="\n") as out:
        json.dump(report, out, indent=2, sort_keys=True, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
