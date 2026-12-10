# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the original Python bgen extension. Java owns the result transaction."""
import argparse
import csv
import itertools
import json
import math
import platform
import struct
import sys
import warnings
import zlib
from contextlib import contextmanager
from importlib.metadata import version
from pathlib import Path

SUPPORTED = {"1.6.1", "1.6.3", "1.11.0"}
STUDY_METADATA = "Pseudovariants containing DeepRVAT gene impairment scores. One pseudovariant per gene."
SITE = ["variant_id", "rsid", "chromosome", "position", "allele1", "allele2"]
GP = ["variant_id", "sample_id", "p11", "p12", "p22"]
MISSING = {"NA", "NaN", "nan", ".", ""}


class Unavailable(Exception):
    pass


def require(test, message):
    if not test:
        raise ValueError(message)


@contextmanager
def rows(path, columns=None):
    with open(path, encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader, [])
        require(header and len(header) == len(set(header)) and all(header), f"Invalid TSV header in {path}")
        if columns:
            require(header == columns, f"Expected TSV header {columns} in {path}")
        def checked():
            for line, row in enumerate(reader, 2):
                require(len(row) == len(header), f"Wrong number of fields in {path} at row {line}")
                yield row
        yield header, checked()


@contextmanager
def output(path, header):
    with open(path, "w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        yield writer


def identifier(value):
    require(value and value.strip() == value and not any(ord(c) < 32 for c in value),
            "Expected a nonempty identifier with no control characters")
    return value


def unique_id(value, seen, what):
    identifier(value)
    require(value not in seen, f"Duplicate {what}: {value}")
    seen.add(value)


def triplet(fields):
    if any(v in MISSING for v in fields):
        require(all(v in MISSING for v in fields), "Partial missing genotype probability triple")
        return [math.nan] * 3
    p = list(map(float, fields))
    require(all(math.isfinite(v) and 0 <= v <= 1 for v in p) and abs(sum(p)-1) <= 1e-7,
            f"Genotype probabilities must be finite, lie in [0,1] and sum to 1: {fields}")
    return p


def write_general(args):
    with rows(args.samples, ["sample_id"]) as (_, sample_rows):
        samples = [identifier(row[0]) for row in sample_rows]
    require(samples and len(set(samples)) == len(samples), "Missing or duplicate sample ID")
    with rows(args.variants, SITE) as (_, sites), rows(args.probabilities, GP) as (_, probabilities):
        seen = set()
        with BgenWriter("data.bgen", len(samples), samples=samples, metadata=args.metadata,
                        compression=None if args.compression == "none" else args.compression) as original:
            for varid, rsid, chrom, pos, a1, a2 in sites:
                unique_id(varid, seen, "variant")
                for value in (rsid, chrom, a1, a2):
                    identifier(value)
                require(a1 != a2, "Distinct allele strings required")
                position = int(pos)
                require(0 <= position <= 4294967295, "Position outside unsigned 32-bit range")
                gp = np.empty((len(samples), 3), dtype="float64")
                for i, sample in enumerate(samples):
                    row = next(probabilities, [])
                    require(row[:2] == [varid, sample], f"Expected probability row for {varid}, {sample} in declared order")
                    gp[i] = triplet(row[2:])
                original.add_variant(varid, rsid, chrom, position, [a1, a2], gp, ploidy=2, bit_depth=args.bits)
            require(seen and next(probabilities, None) is None, "Expected at least one site and exactly one GP row per site/sample")


def write_impairment(args):
    with rows(args.genes, ["gene_id", "ensembl_id", "chromosome", "start", "end"]) as (_, source):
        genes = list(source)
    gene_ids, identifiers = set(), set()
    for gene, ensembl, chrom, start, end in genes:
        unique_id(gene, gene_ids, "gene"); unique_id(ensembl, identifiers, "Ensembl ID")
        identifier(chrom)
        require(0 <= int(start) < int(end) and int(end)-int(start) <= 4294967295, "Invalid zero-based gene interval")
    require(genes, "Empty gene table")
    samples = []
    seen = set()
    # Rows arrive sample-major. Spool the numeric matrix once so each output variant fits in memory.
    backing = Path("score-matrix.tmp")
    with rows(args.scores, ["sample_id"] + [gene[0] for gene in genes]) as (_, source), backing.open("wb") as temp:
        for sample, *fields in source:
            unique_id(sample, seen, "sample")
            require(not any(c.isspace() for c in sample), "Oxford sample IDs cannot contain whitespace")
            samples.append(sample)
            require(not any(v in MISSING for v in fields), "A missing study score gives (NA,0,NA), a partially missing genotype; provide a finite score")
            scores = np.asarray(fields, dtype="float64")
            require(np.all(np.isfinite(scores) & (scores >= 0) & (scores <= 1)), "Study scores must be finite and in [0,1]")
            scores.tofile(temp)
    require(samples, "Empty score table")
    matrix = np.memmap(backing, dtype="float64", mode="r", shape=(len(samples), len(genes)))
    try:
        with BgenWriter("data.bgen", len(samples), samples=samples, metadata=STUDY_METADATA) as original:
            for i, (_, ensembl, chrom, start, end) in enumerate(genes):
                identifier_ = "pseudovariant_gene_" + ensembl
                s = matrix[:, i]
                gp = np.stack((s, np.zeros(s.shape), 1-s), axis=1)
                original.add_variant(identifier_, identifier_, chrom, int(end)-int(start),
                                     ["A", "C"], gp, ploidy=2, bit_depth=16)
                del s
    finally:
        del matrix
    backing.unlink()
    with open("data.sample", "w", encoding="utf-8", newline="\n") as stream:
        stream.write("ID_1 ID_2\n0 0\n")
        stream.writelines(f"{sample} {sample}\n" for sample in samples)


def exact(stream, length):
    data = stream.read(length)
    require(len(data) == length, "Incomplete BGEN block")
    return data


def number(stream, size):
    return int.from_bytes(exact(stream, size), "little")


def file_header(stream):
    initial = exact(stream, 20)
    offset, length, nvariants, nsamples, magic = struct.unpack("<IIII4s", initial)
    require(magic in (b"bgen", bytes(4)) and 20 <= length <= offset, "Unrecognized BGEN header")
    stream.seek(length)
    flags = number(stream, 4)
    return offset, length, nvariants, nsamples, flags


def check_stored_simplex():
    """Check actual encoded integers for the diploid biallelic blocks just generated."""
    with open("data.bgen", "rb") as stream:
        offset, _, nv, ns, flags = file_header(stream)
        stream.seek(4 + offset)
        for index in range(nv):
            for _ in range(3):
                stream.seek(number(stream, 2), 1)
            stream.seek(4, 1)
            require(number(stream, 2) == 2, "Unexpected allele count in generated BGEN")
            for _ in range(2):
                stream.seek(number(stream, 4), 1)
            block = exact(stream, number(stream, 4))
            codec = flags & 3
            if codec:
                raw_size = int.from_bytes(block[:4], "little")
                block = zlib.decompress(block[4:]) if codec == 1 else zstandard.ZstdDecompressor().decompress(block[4:], max_output_size=raw_size)
                require(len(block) == raw_size, "Inconsistent generated BGEN block length")
            require(struct.unpack_from("<IHBB", block) == (ns, 2, 2, 2) and block[8+ns] == 0, "Unexpected generated genotype layout")
            bits = block[9+ns]
            payload = block[10+ns:]
            require(1 <= bits <= 32 and len(payload) == (ns*2*bits+7)//8, "Incomplete encoded genotype probabilities")
            missing = (np.frombuffer(block, np.uint8, count=ns, offset=8) & 128) != 0
            encoded = np.frombuffer(payload + bytes(4), dtype=np.uint8)
            scale = (1 << bits)-1
            # Read up to five bytes per little-endian field. Bounded batches avoid extra cohort-sized arrays.
            for first in range(0, ns, 65536):
                stop = min(ns, first+65536)
                starts = np.arange(first*2, stop*2, dtype=np.int64)*bits
                byte = starts // 8
                values = np.zeros(len(byte), dtype=np.uint64)
                for j in range((bits+14)//8):
                    values |= encoded[byte+j].astype(np.uint64) << (8*j)
                values = (values >> (starts % 8).astype(np.uint64)) & scale
                invalid = (values.reshape(-1, 2).sum(axis=1) > scale) & ~missing[first:stop]
                require(not invalid.any(), f"Original writer encoded a negative implicit probability at variant {index}, sample {first+int(np.argmax(invalid))}. Choose bgen 1.11.0 and rerun; the input genotype was not altered")


def finite(value):
    return float(value) if math.isfinite(value) else "NA"


def read_original(args, release):
    with open(args.bgen, "rb") as stream:
        _, length, _, sample_count, flags = file_header(stream)
    if length > 20 and release in {"1.6.1", "1.6.3"}:
        raise Unavailable("The historical BgenReader misreads flags when free-data metadata are present. Use --python with bgen 1.11.0 for this file")
    external = args.oxford_sample if not flags & (1 << 31) else None
    ordered_ids = None
    kw = {}
    if external:
        historical_windows = sys.platform == "win32" and release in {"1.6.1","1.6.3"}
        if historical_windows:
            ordered_ids = []
        with open(external, encoding="utf-8-sig") as sample_file:
            header = sample_file.readline().split()
            types = sample_file.readline().split()
            require(header and len(types)==len(header), "Invalid Oxford SAMPLE header or type row")
            count = 0
            for line in sample_file:
                fields = line.split()
                require(len(fields)==len(header), "Oxford SAMPLE data width differs from its header")
                if ordered_ids is not None:
                    ordered_ids.append(fields[0])
                count += 1
            require(count==sample_count, f"Oxford SAMPLE has {count} participant rows, expected {sample_count}")
        if historical_windows:
            warnings.warn("Historical Windows bgen decoded original genotypes. OmicsMatic assigned validated IDs from the first Oxford SAMPLE column in file order.")
        else:
            kw["sample_path"] = external
    with BgenReader(args.bgen, delay_parsing=True, **kw) as original:
        h = original.header
        require(args.start_variant < h.nvariants or (args.start_variant == 0 and h.nvariants == 0),
                "Requested start variant lies outside the file")
        samples = list(original.samples) if ordered_ids is None else ordered_ids
        require(len(samples) == h.nsamples, "Upstream sample count mismatch")
        with output("samples.tsv", ["sample_id"]) as table:
            table.writerows([s] for s in samples)
        details = {k: getattr(h,k) for k in ("offset","nvariants","nsamples","compression","layout","has_sample_ids","metadata")}
        details["sample_id_source"] = ("validated Oxford first column; historical Windows fallback" if ordered_ids is not None
                                       else "embedded" if h.has_sample_ids else "upstream Oxford SAMPLE" if external else "upstream numerical IDs")
        processed = 0
        end = None if args.max_variants is None else args.start_variant + args.max_variants
        with output("variants.tsv", SITE + ["variant_index","alleles_json","phased"]) as sites, \
             output("probabilities.tsv", GP + ["variant_index","ploidy","phased","allele1_dosage","allele2_dosage","probabilities_json"]) as probs:
            for index, v in enumerate(itertools.islice(original,args.start_variant,end),args.start_variant):
                alleles = v.alleles
                phased = bool(v.is_phased)
                sites.writerow([v.varid,v.rsid,v.chrom,v.pos,*alleles[:2],index,json.dumps(alleles),int(phased)])
                values = np.asarray(v.probabilities)
                ploidies = np.asarray(v.ploidy)
                require(len(values) == len(samples) == len(ploidies), "Original reader returned inconsistent row counts")
                for sample, ploidy, row in zip(samples, ploidies, values):
                    conventional = not phased and len(alleles) == 2 and ploidy == 2
                    gp = list(map(finite,row[:3])) if conventional else ["NA"]*3
                    d1 = d2 = "NA"
                    if conventional and np.isfinite(row[:3]).all():
                        d1 = 2*float(row[0])+float(row[1])
                        d2 = 2*float(row[2])+float(row[1])
                    exact_row = [float(x) if math.isfinite(x) else None for x in row]
                    probs.writerow([v.varid,sample,*gp,index,int(ploidy),int(phased),d1,d2,json.dumps(exact_row,separators=(",",":"))])
                processed += 1
        details.update(start_variant=args.start_variant, variants_exported=processed)
        Path("header.json").write_text(json.dumps(details, indent=2)+"\n", encoding="utf-8")


def run():
    parser = argparse.ArgumentParser()
    parser.add_argument("op", choices=["write-original","impairment-original","read-original"])
    for key in ("samples","variants","probabilities","scores","genes","bgen","oxford-sample","metadata","compression","require-version"):
        parser.add_argument("--"+key)
    parser.add_argument("--bits", type=int, default=8)
    parser.add_argument("--start-variant", type=int, default=0)
    parser.add_argument("--max-variants", type=int)
    args = parser.parse_args()
    global np, BgenReader, BgenWriter, zstandard
    try:
        import numpy as np
        import zstandard
        from bgen import BgenReader, BgenWriter
        release = version("bgen")
    except (ImportError, OSError) as ex:
        raise Unavailable(f"Cannot load bgen, NumPy and zstandard: {ex}") from ex
    if release not in SUPPORTED or (args.require_version and args.require_version != release):
        raise Unavailable(f"Installed bgen {release} does not match the requested/qualified release {args.require_version or sorted(SUPPORTED)}")
    with output("runtime.tsv", ["component","version"]) as runtime:
        runtime.writerows([("bgen",release),("Python",platform.python_version()),("numpy",np.__version__),("zstandard",zstandard.__version__)])
    if args.op == "read-original":
        read_original(args,release)
    else:
        if args.op == "write-original":
            write_general(args)
        else:
            write_impairment(args)
        check_stored_simplex()


if __name__ == "__main__":
    try:
        with warnings.catch_warnings(record=True) as diagnostics:
            warnings.simplefilter("always")
            run()
            if diagnostics:
                Path("upstream-warnings.txt").write_text("\n".join(dict.fromkeys(str(w.message) for w in diagnostics))+"\n",encoding="utf-8")
    except Unavailable as exc:
        print(f"Original runtime unavailable: {exc}", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"Original BGEN operation failed: {exc}", file=sys.stderr)
        sys.exit(2)
