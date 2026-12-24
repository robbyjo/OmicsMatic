# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare only the released Danica count tables, taxonomies and metadata joins."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import tarfile
import tempfile
from xml.etree import ElementTree as ET
import zipfile


ARCHIVE_SHA256 = "e9a60f7206e3aee32fd0063318c25d3e56138e574b2a61c591bd1a5439cc3421"
COUNTS = {
    name: name + "_combined_count_table_e10.txt"
    for name in ("bac_amoA", "arch_amoA", "pNXR", "cNXR")
}
TAXONOMY = {
    "bac_amoA": "amoA_derep_23_08_17/amoA_derep_23_08_17.refpkg/derep_combined_1_taxonomy.csv",
    "arch_amoA": ("arch_amoA_24_01_05/arch_amoA_24_01_05.refpkg/"
                  "SR_Nitrososphaeraceae_amoA_pack_derep_taxonomy.csv"),
    "pNXR": "pNXR_24_03_13/nxr_periplasmic_24_03_13.refpkg/peri_nxrA_nar_taxonomy.csv",
    "cNXR": "cNXR_NAR_24_03_14/cNXR_NAR_24_03_14.refpkg/cNXR_NAR_taxonomy.csv",
}
METADATA = {
    "habitat": "2025-02-19_mfd_db.xlsx",
    "sequencing": "2023-10-11_samples_minimal_metadata_collapsed.csv",
    "split_libraries": "2023-10-11_multi_files.csv",
}
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_selected(archive):
    # Never extract a directory or derive a destination from an archive-supplied path.
    wanted = {"./Nitrifiers/data/" + name: name for name in COUNTS.values()}
    wanted.update({"./Nitrifiers/graftM_packages/" + path: path.split("/")[-1]
                   for path in TAXONOMY.values()})
    wanted.update({"./Nitrifiers/metadata/" + name: key for key, name in METADATA.items()})
    selected = {}
    with archive.open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
        require(digest.hexdigest() == ARCHIVE_SHA256, "Restore the original Zenodo 17162544 Nitrifiers archive")
        stream.seek(0)
        with tarfile.open(fileobj=stream, mode="r|gz") as tar:
            for member in tar:
                if member.name not in wanted:
                    continue
                name = wanted[member.name]
                require(name not in selected and member.isfile() and 0 < member.size < 4_000_000,
                        "Unexpected archive entry for " + name)
                with tar.extractfile(member) as payload:
                    selected[name] = payload.read()
                require(len(selected[name]) == member.size, "Incomplete table for " + name)
    require(len(selected) == len(wanted), "Missing required study table")
    return selected


def habitat_barcodes(payload):
    # In this pinned worksheet B1 is the join key. Read only that column.
    barcodes = set()
    with zipfile.ZipFile(io.BytesIO(payload)) as book:
        strings = ET.fromstring(book.read("xl/sharedStrings.xml"))
        texts = ["".join(e.itertext()) for e in strings.findall(NS + "si")]
        with book.open("xl/worksheets/sheet1.xml") as sheet:
            for _, row in ET.iterparse(sheet):
                if row.tag != NS + "row":
                    continue
                number = row.attrib["r"]
                cell = row.find(f"{NS}c[@r='B{number}']")
                require(cell is not None and cell.get("t") == "s", "Missing habitat join key")
                value = texts[int(cell.findtext(NS + "v"))]
                if number == "1":
                    require(value == "fieldsample_barcode", "Unexpected habitat column")
                else:
                    require(value and value not in barcodes, "Missing or duplicate habitat barcode")
                    barcodes.add(value)
                row.clear()
    return barcodes


def rows(payload):
    return io.StringIO(payload.decode("utf-8-sig"), newline="")


def joined_depths(payload, habitat, report):
    sequencing = set()
    depths = {}
    renamed = 0
    for row in csv.DictReader(rows(payload), strict=True):
        barcode = row["fieldsample_barcode"]
        require(barcode and barcode not in sequencing, "Missing or duplicate sequencing barcode")
        sequencing.add(barcode)
        if barcode not in habitat:
            continue
        raw = row["flat_name"]
        name = raw.removesuffix(".fastq.gz")
        renamed += name != raw
        require(name and name not in depths and re.fullmatch(r"[\w.-]+", name), "Invalid or duplicate sample")
        count = row["after_total_reads"]
        require(re.fullmatch(r"[0-9]+", count), "Expected nonnegative integer depth")
        depths[name] = int(count)
    require(depths, "No shared field-sample barcodes")
    report.update(habitat_rows=len(habitat), sequencing_rows=len(sequencing), joined_samples=len(depths),
                  habitat_only=len(habitat - sequencing), sequencing_only=len(sequencing - habitat),
                  suffixes_removed=renamed, zero_depth=sum(v == 0 for v in depths.values()),
                  below_500000=sum(v < 500000 for v in depths.values()))
    return depths


def library_pairs(payload, count_table, depths, report):
    header = next(csv.reader(rows(count_table), delimiter="\t", strict=True))
    require(header[0] == "ConsensusLineage" and len(header) == len(set(header)), "Invalid bacterial headers")
    names = set(header[1:])
    pairs = []
    for row in csv.reader(rows(payload), strict=True):
        require(len(row) >= 2, "Incomplete split-library record")
        first, second = row[:2]
        sample = first + "_v_" + second
        require(first != second and first in names and second in names and sample not in names,
                "Unresolved or conflicting bacterial library pair")
        names.remove(first)
        names.remove(second)
        names.add(sample)
        pairs.append((first, second, sample))
    require(len(pairs) == 1214, "Expected 1,214 pairs in the headerless linking table")
    report.update(pair_scope="bac_amoA", pairs=len(pairs), paired_samples_matched=sum(p[2] in depths for p in pairs),
                  bacterial_libraries=len(header) - 1, bacterial_after_pairing=len(names),
                  bacterial_without_depth=len(names - depths.keys()), depth_without_bacterial=len(depths.keys() - names))
    return pairs


def tsv(path, header, records):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def prepare(archive, output):
    require(not output.exists() and not output.is_symlink() and output.parent.is_dir(),
            "Choose a new output directory under an existing parent")
    selected = read_selected(archive)
    report = dict(doi="10.5281/zenodo.17162544", archive_sha256=ARCHIVE_SHA256,
                  inputs={name: dict(bytes=len(data), sha256=hashlib.sha256(data).hexdigest())
                          for name, data in sorted(selected.items())})
    barcodes = habitat_barcodes(selected.pop("habitat"))
    depths = joined_depths(selected.pop("sequencing"), barcodes, report)
    pairs = library_pairs(selected.pop("split_libraries"), selected[COUNTS["bac_amoA"]], depths, report)
    with tempfile.TemporaryDirectory(dir=output.parent) as scratch:
        stage = Path(scratch) / "tables"
        stage.mkdir()
        for name, data in selected.items():
            (stage / name).write_bytes(data)
        tsv(stage / "depth.tsv", ["sample", "after_total_reads"], sorted(depths.items()))
        tsv(stage / "pairs.tsv", ["first", "second", "sample"], pairs)
        report["derived_sha256"] = {name: hashlib.sha256((stage / name).read_bytes()).hexdigest()
                                    for name in ("depth.tsv", "pairs.tsv")}
        (stage / "metadata.json").write_bytes((json.dumps(report, indent=2, sort_keys=True) + "\n").encode())
        require(not output.exists() and not output.is_symlink(), "Output appeared during preparation")
        stage.rename(output)
    if report["zero_depth"]:
        print(f"WARNING. Retained {report['zero_depth']} zero depths. Review metadata.json before scaling.",
              file=sys.stderr)
    print(f"Prepared {len(depths)} joined samples and {len(pairs)} bacterial library pairs.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if not args.archive.is_file():
        print("SKIP3. Supply Nitrifiers.tar.gz from Zenodo 17162544.", file=sys.stderr)
        return 3
    try:
        prepare(args.archive, args.output)
    except (ValueError, OSError, tarfile.TarError, csv.Error, ET.ParseError, zipfile.BadZipFile) as exc:
        print(f"FAIL2. {exc}. Check inputs and retry in a new directory.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
