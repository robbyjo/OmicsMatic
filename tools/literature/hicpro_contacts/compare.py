"""Compare the complete native and independent counts to Table S3 and retain chromosome rows privately."""
import argparse
import csv
from io import StringIO
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from archive import DOI, SOURCES, digest

SAMPLE = "hOrg_CTRL_4"
CHROMS = [f"chr{i}" for i in range(1, 23)]
NATIVE_HEADER = ["chrom", "cis_count", "trans_count", "trans_first", "trans_second"]
INDEPENDENT_FIELDS = ["cis", "trans_first", "trans_second"]
PUBLISHED_FIELDS = ["cis", "trans"]
SHEET = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"


def fingerprint(path):
    with path.open("rb") as stream:
        size, sha = digest(stream)
    return dict(bytes=size, sha256=sha)


def table_s3(path):
    with ZipFile(path) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(f".//{{{SHEET}}}sheet")
        selected = [s.attrib[f"{{{REL}}}id"] for s in sheets if s.get("name") == "Table S3"]
        if len(selected) != 1:
            raise ValueError("Missing or ambiguous Table S3")
        relationships = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
        target, = [r.get("Target") for r in relationships if r.get("Id") == selected[0]]
        if not target.startswith("worksheets/") or ".." in target:
            raise ValueError("Unexpected worksheet location")
        shared = ["".join(t.text or "" for t in entry.iter(f"{{{SHEET}}}t"))
                  for entry in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        rows = ET.fromstring(book.read("xl/" + target)).findall(f".//{{{SHEET}}}sheetData/{{{SHEET}}}row")
    output = {}
    header = None
    row_numbers = []
    for row in rows:
        n = int(row.attrib["r"])
        cells = {}
        for cell in row.findall(f"{{{SHEET}}}c"):
            col = cell.attrib["r"].removesuffix(str(n))
            value = cell.findtext(f"{{{SHEET}}}v")
            if col in ("F", "G", "H", "I") and value is not None:
                cells[col] = shared[int(value)] if cell.get("t") == "s" else value
        if n == 1:
            header = [cells.get(c) for c in "FGHI"]
        if cells.get("F") == SAMPLE:
            chrom = cells["G"]
            if chrom in output:
                raise ValueError("Repeated sample chromosome in published worksheet")
            output[chrom] = {k: integer(cells[c]) for k, c in zip(PUBLISHED_FIELDS, "HI")}
            row_numbers.append(n)
    if header != ["Sample", "chrom", "cis_count", "trans_count"] or set(output) != set(CHROMS):
        raise ValueError("Table S3 second block has unexpected header or autosomes")
    return output, row_numbers


def integer(text):
    if not text.isascii() or not text.isdecimal():
        raise ValueError("Expected a nonnegative integer contact count")
    return int(text)


def counts(path, native):
    output = {}
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        if native and next(rows, None) != NATIVE_HEADER:
            raise ValueError("Unexpected native header")
        for row in rows:
            if len(row) != (5 if native else 4) or not row[0] or row[0] in output:
                raise ValueError("Invalid or duplicated chromosome in " + path.name)
            values = list(map(integer, row[1:]))
            cis, first, second = (values[0], values[-2], values[-1])
            trans = first + second
            if native and values[1] != trans:
                raise ValueError("Native trans endpoints do not sum")
            output[row[0]] = dict(cis=cis, trans=trans, trans_first=first, trans_second=second)
    if not set(CHROMS).issubset(output):
        raise ValueError("Incomplete autosome coverage in " + path.name)
    if sum(x["trans_first"] for x in output.values()) != sum(x["trans_second"] for x in output.values()):
        raise ValueError("Trans endpoint totals differ for the complete library")
    return output


def summarize(left, right, chroms, field, right_field=None):
    diffs = [left[c][field] - right[c][right_field or field] for c in chroms]
    return dict(comparisons=len(diffs), exact=sum(d == 0 for d in diffs), different=sum(d != 0 for d in diffs),
                signed_difference_sum=sum(diffs), absolute_difference_sum=sum(map(abs, diffs)),
                maximum_absolute_difference=max(map(abs, diffs)))


def private_copy(folder, name, data):
    path = folder / name
    if not path.exists():
        with NamedTemporaryFile(dir=folder, delete=False) as stream:
            temp = Path(stream.name)
            try:
                stream.write(data)
                stream.flush()
                os.fsync(stream.fileno())
                try:
                    os.link(temp, path)
                except FileExistsError:
                    pass
            finally:
                temp.unlink()
    if path.is_symlink() or path.stat().st_uid != os.getuid() or path.stat().st_mode & 0o077 or path.read_bytes() != data:
        raise ValueError("Private output differs or has unsafe permissions: " + name)
    return fingerprint(path)


def compare(work, private):
    for name, (_, size, sha) in SOURCES.items():
        if fingerprint(work / name) != dict(bytes=size, sha256=sha):
            raise ValueError("Public source mismatch: " + name)
    published, row_numbers = table_s3(work / "mmc2.xlsx")
    independent = counts(work / "independent.tsv", False)
    native = counts(work / "native.tsv", True)
    if set(independent) != set(native):
        raise ValueError("Independent and native contig membership differs")
    all_counts = {field: summarize(native, independent, native, field)
                  for field in ["cis", "trans", "trans_first", "trans_second"]}
    published_checks = {name: {field: summarize(table, published, CHROMS, field) for field in PUBLISHED_FIELDS}
                        for name, table in [("java_minus_authors", native), ("independent_minus_authors", independent)]}
    trans_checks = {f"{field}_minus_author_trans": summarize(native, published, CHROMS, field, "trans")
                    for field in ["trans_first", "trans_second"]}
    buffer = StringIO()
    writer = csv.writer(buffer, delimiter="\t", lineterminator="\n")
    writer.writerow(["chrom", "author_cis", "author_trans", "independent_cis", "independent_trans",
                     "native_cis", "native_trans", "native_first", "native_second",
                     "cis_native_minus_author", "trans_native_minus_author"])
    for chrom in CHROMS:
        j, i, a = native[chrom], independent[chrom], published[chrom]
        writer.writerow([chrom, a["cis"], a["trans"], i["cis"], i["trans"], j["cis"], j["trans"], j["trans_first"],
                         j["trans_second"], j["cis"] - a["cis"], j["trans"] - a["trans"]])
    private.mkdir(parents=True, mode=0o700, exist_ok=True)
    if private.resolve() != private.absolute() or private.stat().st_uid != os.getuid() or private.stat().st_mode & 0o077:
        raise ValueError("A private results directory owned by the current user is required")
    kept = {name: private_copy(private, name, (work / name).read_bytes()) for name in ("independent.tsv", "native.tsv")}
    kept["comparison.tsv"] = private_copy(private, "comparison.tsv", buffer.getvalue().encode("utf-8"))
    complete = sum(x["cis"] + x["trans_first"] for x in independent.values())
    return dict(doi=DOI, geo_series="GSE298284", geo_sample="GSM9011325", sample=SAMPLE,
                reference_sha256={key: value[2] for key, value in SOURCES.items()},
                workbook=dict(sheet="Table S3", columns="F:I", sample_rows=row_numbers, autosomes=len(CHROMS)),
                pairs_processed=complete, observed_chromosomes_and_contigs=len(native),
                native_jar=fingerprint(work / "omicsmatic-0.4.1.jar"),
                all_chromosomes_and_contigs_java_minus_independent=all_counts,
                autosomes_against_table_S3=published_checks, autosome_trans_orientation_diagnostics=trans_checks,
                private_results=dict(directory=str(private), files=kept))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "private", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    os.umask(0o077)
    result = compare(args.work, args.private)
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    if any(x["different"] for x in result["all_chromosomes_and_contigs_java_minus_independent"].values()):
        raise SystemExit("Native and independent counts disagree. Inspect the retained private tables.")
