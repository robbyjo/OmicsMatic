"""Compare complete authorized P169 BED files to local nf-core outputs using an explicit release mapping."""
import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys

COLUMNS = ("ega_accession", "cell_line", "target", "original_assembly", "reconstructed_assembly",
           "original_bed", "reconstructed_bed")
DATASETS = {"EGAD50000000295": "ChIP", "EGAD50000000296": "ATAC"}


def read_bed(path, expected_sha=None):
    rows = Counter()
    coordinates = Counter()
    digest = hashlib.sha256()
    ordered_records = hashlib.sha256()
    with ExitStack() as opened:
        source = opened.enter_context(path.open("rb"))
        initial = os.fstat(source.fileno())
        if expected_sha is not None:
            archive = hashlib.sha256()
            for block in iter(lambda: source.read(1024*1024), b""):
                archive.update(block)
            if archive.hexdigest() != expected_sha:
                raise ValueError(f"{path.name} differs from EGA's unencrypted SHA-256. Supply the original decrypted file.")
            source.seek(0)
        compressed = source.read(2) == b"\x1f\x8b"
        source.seek(0)
        stream = opened.enter_context(gzip.GzipFile(fileobj=source)) if compressed else source
        for number, raw in enumerate(stream, start=1):
            digest.update(raw)
            line = raw.rstrip(b"\r\n")
            if not line or line.startswith((b"#", b"track ", b"browser ")):
                continue
            fields = line.split(b"\t")
            if len(fields) < 3 or not fields[0] or not fields[1].isdigit() or not fields[2].isdigit():
                raise ValueError(f"{path.name}:{number} requires tab-separated chromosome, start and end")
            start, end = int(fields[1]), int(fields[2])
            if end <= start:
                raise ValueError(f"{path.name}:{number} requires a positive-length BED peak")
            ordered_records.update(line + b"\n")
            rows[line] += 1
            coordinates[(fields[0], start, end)] += 1
        final = os.fstat(source.fileno())
        if (initial.st_size, initial.st_mtime_ns) != (final.st_size, final.st_mtime_ns):
            raise ValueError(f"{path.name} changed during comparison")
    return rows, coordinates, digest.hexdigest(), initial.st_size, ordered_records.digest()


def covered_segments(coordinates):
    current = None
    for chrom, start, end in sorted(coordinates):
        if current is not None and chrom == current[0] and start <= current[2]:
            current = (chrom, current[1], max(current[2], end))
        else:
            if current is not None:
                yield current
            current = (chrom, start, end)
    if current is not None:
        yield current


def common_bases(left, right):
    first = next(left, None)
    second = next(right, None)
    overlap = 0
    while first is not None and second is not None:
        if first[0] == second[0]:
            overlap += max(0, min(first[2], second[2]) - max(first[1], second[1]))
        if (first[0], first[2]) <= (second[0], second[2]):
            first = next(left, None)
        else:
            second = next(right, None)
    return overlap


def compare_beds(original, reconstructed, original_sha256=None):
    original_rows, original_coords, original_sha, original_size, original_order = read_bed(original, original_sha256)
    new_rows, new_coords, new_sha, new_size, new_order = read_bed(reconstructed)
    match = original_rows == new_rows
    return dict(original_file_bytes=original_size, reconstructed_file_bytes=new_size,
                original_peaks=sum(original_rows.values()), reconstructed_peaks=sum(new_rows.values()),
                exact_coordinate_matches=sum((original_coords & new_coords).values()),
                missing_coordinates=sum((original_coords - new_coords).values()),
                extra_coordinates=sum((new_coords - original_coords).values()),
                exact_complete_rows=sum((original_rows & new_rows).values()),
                all_complete_rows_match=match, ordered_complete_rows_match=(original_order == new_order),
                all_coordinates_match=original_coords == new_coords,
                original_covered_bases=sum(end-start for _, start, end in covered_segments(original_coords)),
                reconstructed_covered_bases=sum(end-start for _, start, end in covered_segments(new_coords)),
                shared_covered_bases=common_bases(covered_segments(original_coords), covered_segments(new_coords)),
                original_decompressed_sha256=original_sha, reconstructed_decompressed_sha256=new_sha,
                decompressed_files_byte_identical=original_sha == new_sha)


def compare_manifest(pairs, catalog, require_all):
    released = {}
    for dataset, assay in DATASETS.items():
        record = catalog["datasets"][dataset]
        targets = {"ATAC"} if assay == "ATAC" else {
            value["design"].removesuffix(" ChIP-seq") for value in record["experiments"].values()
            if value["design"].endswith(" ChIP-seq") and value["design"] != "Input ChIP-seq"
        }
        for relation in record["bed_file_relationships"]:
            for accession in relation["bed_accessions"]:
                if accession in released:
                    raise ValueError("A BED accession occurs twice in the public EGA release metadata")
                released[accession] = (dataset, set(relation["cell_lines"]), targets, record["bed_files"][accession])
    output = []
    seen = set()
    with pairs.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if tuple(reader.fieldnames or ()) != COLUMNS:
            raise ValueError("Expected TSV header: " + "\t".join(COLUMNS))
        for row in reader:
            if None in row or any(not row[name] for name in COLUMNS):
                raise ValueError("Incomplete or extra manifest fields")
            accession, cell, target = (row[k] for k in ("ega_accession", "cell_line", "target"))
            if accession not in released or accession in seen:
                raise ValueError("Unknown or repeated released BED accession: " + accession)
            dataset, cells, targets, identity = released[accession]
            if cell not in cells or target not in targets:
                raise ValueError(f"{accession} has an undeclared cell line or assay target")
            if row["original_assembly"] != row["reconstructed_assembly"]:
                raise ValueError(f"{accession} uses different reference assemblies. Supply matched BEDs.")
            left, right = (pairs.parent / row[key] for key in ("original_bed", "reconstructed_bed"))
            if left.samefile(right):
                raise ValueError(f"{accession} binds both roles to the same physical file")
            result = compare_beds(left, right, identity["unencrypted_sha256"])
            output.append(dict(ega_original_verified=True, ega_reported_bytes=identity["bytes"],
                               ega_accession=accession, dataset=dataset, cell_line=cell, target=target,
                               assembly=row["original_assembly"], **result))
            seen.add(accession)
    if not seen or (require_all and seen != set(released)):
        raise ValueError(f"Supplied {len(seen)} of {len(released)} original BED accessions")
    return dict(status="PASS" if all(r["all_complete_rows_match"] for r in output) else "DISCREPANCY",
                compared_files=len(output), released_files=len(released), all_released_files_compared=seen == set(released),
                pairing="Explicit mapping supplied by the authorized analyst", comparisons=output)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--pairs", type=Path, required=True, help="Authorized analyst's TSV mapping, with paths relative to this file")
    default = Path(__file__).resolve().parents[3] / "docs/literature/nfcore-p169/EGA-DATASETS.json"
    cli.add_argument("--require-all", action="store_true", help="Require complete coverage of both EGA peak releases")
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Use a new output path")
        report = compare_manifest(args.pairs, json.loads(default.read_bytes()), args.require_all)
        with args.out.open("x", encoding="utf-8", newline="\n") as output:
            json.dump(report, output, indent=2, allow_nan=False)
            output.write("\n")
    except (FileNotFoundError, PermissionError) as exc:
        print(f"SKIP3. Supply authorized local files and a writable output directory. {exc}", file=sys.stderr)
        return 3
    except (OSError, ValueError, KeyError, EOFError) as exc:
        print(f"FAIL2. Check the BED inputs and release mapping. {exc}", file=sys.stderr)
        return 2
    if report["status"] != "PASS":
        print("FAIL2. Complete peak records differ. Inspect the coordinate, annotation and covered-base counts in", args.out, file=sys.stderr)
        return 2
    print(f"PASS. Compared {report['compared_files']} of {report['released_files']} complete released BED files.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
