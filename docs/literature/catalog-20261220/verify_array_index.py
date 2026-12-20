# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare ukb-array-index and upstream BGZF/TBI queries with a direct VCF scan."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def program(name):
    executable = shutil.which(name)
    if not executable:
        raise SystemExit(f"Supply an executable at {name}.")
    return Path(executable).resolve(strict=True)


def control(sites_only):
    # Synthetic control coordinates. Overlap of a literal
    # deletion uses its full REF span, while an insertion occupies one base.
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=1,length=2000000>"]
    fields = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    if not sites_only:
        lines.extend(["##contig=<ID=2,length=2000000>", "##contig=<ID=X,length=2000000>",
                      '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'])
        fields += "\tFORMAT\tDEMO"
    lines.append(fields)

    def add(chrom, pos, name, ref, alt, gt="0/1"):
        row = f"{chrom}\t{pos}\t{name}\t{ref}\t{alt}\t.\tPASS\t."
        lines.append(row if sites_only else row + "\tGT\t" + gt)

    add("1", 1, "start", "A", "T")
    add("1", 16382, "deletion", "ACGT", "A")
    add("1", 16384, "first", "G", "A")
    add("1", 16384, "second", "G", "C,T", "1/2")
    add("1", 32768, "insertion", "G", "GCCC")
    add("1", 131071, "boundary", "GCTA", "G")
    add("1", 1048575, "longer", "TTCGT", "T")
    add("1", 1048600, "end", "A", "C")
    if not sites_only:
        for i in range(6000):
            add("2", 1 + 73 * i, f"dense{i}", "C", "G")
        add("X", 10, "last", "T", "G")
    return ("\n".join(lines) + "\n").encode("ascii")


def records(data):
    by_chrom = {}
    for line in data.splitlines():
        if line.startswith(b"#"):
            continue
        fields = line.split(b"\t")
        assert len(fields) >= 8, "Expected at least eight VCF columns"
        chrom, pos, ref, alt, info = fields[0].decode(), int(fields[1]), fields[3], fields[4], fields[7]
        assert chrom and not chrom.startswith("-") and ":" not in chrom and not any(c.isspace() for c in chrom)
        assert all(a and not a.strip(b"ACGTNacgtn") for a in [ref, *alt.split(b",")]), "Use literal alleles"
        end = pos + len(ref) - 1
        for item in info.split(b";"):
            if item.startswith(b"END="):
                assert int(item[4:]) >= end
                end = int(item[4:])
        assert 1 <= pos <= end <= 2**29
        if chrom in by_chrom:
            assert chrom == next(reversed(by_chrom)) and by_chrom[chrom][-1][0] <= pos, "Use coordinate order"
        by_chrom.setdefault(chrom, []).append((pos, end, line))
    assert by_chrom, "No VCF records"
    return by_chrom


def queries(groups, synthetic):
    for chrom, rows in groups.items():
        first, mid, last = rows[0][0], rows[len(rows) // 2][0], rows[-1][0]
        windows = {(first, first), (max(1, mid - 250), min(2**29, mid + 250)), (last, last)}
        span = next(((p, end) for p, end, _ in rows if end > p), None)
        if span:
            windows.add((span[1], span[1]))
        if not synthetic:
            windows.add((first, last))  # Check every supplied site in index order.
        if synthetic and chrom == "1":
            windows.update([(2, 100), (16383, 16383), (16384, 16384), (16385, 16385),
                            (16386, 16386), (32769, 32769), (131072, 131073), (1048576, 1048576)])
        if synthetic and chrom == "2":
            windows.add((first, last))  # Many compressed blocks in a single indexed query.
        for left, right in sorted(windows):
            hits = [line for start, end, line in rows if start <= right and end >= left]
            yield f"{chrom}:{left}-{right}", hits


def verify_blocks(path, data):
    """Check each BGZF BC length and gzip payload, including the VCF header."""
    raw = path.read_bytes()
    offset = consumed = blocks = 0
    while offset < len(raw):
        assert raw[offset:offset + 4] == b"\x1f\x8b\x08\x04", (path.name, offset)
        extra_length, = struct.unpack_from("<H", raw, offset + 10)
        cursor = offset + 12
        limit = cursor + extra_length
        length = None
        while cursor < limit:
            tag, n = struct.unpack_from("<2sH", raw, cursor)
            if tag == b"BC":
                assert n == 2 and length is None
                length = 1 + struct.unpack_from("<H", raw, cursor + 4)[0]
            cursor += 4 + n
        assert cursor == limit and length and limit + 8 <= offset + length <= len(raw)
        chunk = gzip.decompress(raw[offset:offset + length])
        assert len(chunk) <= 65536 and data[consumed:consumed + len(chunk)] == chunk, (path.name, offset)
        blocks += bool(chunk)
        consumed += len(chunk)
        offset += length
    assert consumed == len(data)
    return blocks


def invoke(argv, cwd, stdout=subprocess.PIPE):
    result = subprocess.run(argv, cwd=cwd, stdout=stdout, stderr=subprocess.PIPE, timeout=180)
    if result.returncode:
        raise RuntimeError(f"{Path(argv[0]).name} exited {result.returncode}. "
                           + result.stderr.decode(errors="replace")[-800:])
    return result.stdout


def verify_case(root, data, kind, tools, jar):
    root.mkdir()
    source = root / "input.vcf"
    source.write_bytes(data)
    digest = hashlib.sha256(data).hexdigest()
    groups = records(data)
    upstream = root / "upstream.vcf.gz"
    with upstream.open("xb") as target:
        invoke([tools["bgzip"], "-c", source], root, stdout=target)
    invoke([tools["tabix"], "-p", "vcf", upstream], root)
    assert sha(source) == digest

    destination = root / "java"
    invoke([tools["java"], "-jar", jar, "ukb-array-index", "--input", source, "--out", destination,
            "--no-log", "--no-config"], root)
    assert sha(source) == digest
    status = json.loads((destination / "analysis-status.json").read_bytes())
    assert status["status"] == "completed" and status["exit_code"] == 0, status
    for diagnostic in ("WARNINGS.md", "manifest.yaml"):
        assert (destination / diagnostic).read_text(encoding="utf8").strip(), diagnostic
    files = {"upstream": upstream, "java": destination / "array.vcf.gz"}
    products = {}
    for name, vcf in files.items():
        index = vcf.with_suffix(".gz.tbi")
        assert index.is_file() and index.stat().st_size > 0
        blocks = verify_blocks(vcf, data)
        if kind == "genotypes":
            assert blocks > 1
        products[name] = dict(data_blocks=blocks, bgzf_sha256=sha(vcf), tbi_sha256=sha(index),
                              bgzf_bytes=vcf.stat().st_size, tbi_bytes=index.stat().st_size)

    checks = []
    for region, expected in queries(groups, kind != "external"):
        for name, vcf in files.items():
            found = invoke([tools["tabix"], vcf, region], root).splitlines()
            assert found == expected, (kind, name, region, len(expected), len(found))
        checks.append(dict(region=region, rows=len(expected),
                           rows_sha256=hashlib.sha256(b"".join(line + b"\n" for line in expected)).hexdigest()))
    for name, vcf in files.items():
        assert sha(vcf) == products[name]["bgzf_sha256"]
        assert sha(vcf.with_suffix(".gz.tbi")) == products[name]["tbi_sha256"]
    return dict(vcf_sha256=digest, vcf_bytes=len(data), contigs=len(groups), rows=sum(map(len, groups.values())),
                products=products, query_count=len(checks), queries=checks)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions. Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    for tool in ("java", "bgzip", "tabix"):
        parser.add_argument("--" + tool, required=True)
    for tool in ("bgzip", "tabix"):
        parser.add_argument("--" + tool + "-sha256", help="Expected executable digest, checked before execution")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--vcf", type=Path, help="Optional small, sorted public VCF, plain or gzip, with literal alleles")
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Supply a new output file.")
    tools = {k: program(getattr(args, k)) for k in ("java", "bgzip", "tabix")}
    jar = args.jar.resolve(strict=True)
    paths = dict(tools, jar=jar, verifier=Path(__file__))
    if args.vcf:
        paths["source"] = args.vcf.resolve(strict=True)
    hashes = {k + "_sha256": sha(v) for k, v in paths.items()}
    for tool in ("bgzip", "tabix"):
        supplied = getattr(args, tool + "_sha256")
        if supplied is not None and hashes[tool + "_sha256"] != supplied.lower():
            raise SystemExit(f"Unexpected SHA-256 for {tool}. Restore the expected executable.")

    cases = {}
    with tempfile.TemporaryDirectory(prefix="array-index-") as tmp:
        for name in ("sites", "genotypes", "external"):
            if name == "external":
                if not args.vcf:
                    continue
                data = paths["source"].read_bytes()
                if data.startswith(b"\x1f\x8b"):
                    data = gzip.decompress(data)
            else:
                data = control(name == "sites")
            cases[name] = verify_case(Path(tmp) / name, data, name, tools, jar)
    assert hashes == {k + "_sha256": sha(v) for k, v in paths.items()}, "A verification input changed"
    report = dict(status="verified", cases=cases, **hashes)
    with args.out.open("x", encoding="utf8") as output:
        json.dump(report, output, indent=2, sort_keys=True)
        output.write("\n")


if __name__ == "__main__":
    main()
