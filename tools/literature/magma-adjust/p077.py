# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare MAGMA adjustments with P077 Supplementary Table 15.

The article names a per-trait FDR. The two sorted blocks in the workbook
suggest a finer partition. Compare both without deduplicating set names.
The recovered partition is an inference, not an author-provided command.
"""
import csv
import hashlib
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12807864.1/41588_2025_2397_MOESM4_ESM.xlsx"
SHA256 = "39e20abc93cea66a99cf2eab548179f02d5dddb81aa68fda3cf8111b03785a3e"
SHEET = "ST 15 - MAGMA geneset analysis"
HEADER = ("NGENES", "BETA", "BETA_STD", "SE", "P", "FULL_NAME", "GWASTrait", "Adjusted_P")
SIZES = {"tissue_cell": 332, "gene_set": 32256, "pooled": 32588}
# Tissue/cell discoveries, other set discoveries, pooled discoveries,
# and changed threshold decisions when pooling within a trait.
COUNTS = {
    "resint_AVACM2": (108, 186, 309, 107),
    "as_metal": (123, 424, 557, 90),
    "resint_peak_velocity_aa": (123, 301, 411, 95),
    "resint_systole_pos_MeanPeakGradientMMHg_aa": (123, 288, 388, 97),
}
TOLERANCE = 1e-12


def _require(ok, detail):
    if not ok:
        raise ValueError("P077 ST15 check failed: " + str(detail))


def _families():
    return {f"P077_{i}_{block}": (trait, block)
            for i, trait in enumerate(COUNTS, 1) for block in SIZES}


def _block(row):
    return "tissue_cell" if row <= 1329 else "gene_set"


def _read_book(archive):
    with archive.open("rb") as f:
        digest = hashlib.sha256()
        for part in iter(lambda: f.read(1024 * 1024), b""):
            digest.update(part)
        _require(digest.hexdigest() == SHA256, "restore the original workbook from " + SOURCE)
        f.seek(0)
        with ZipFile(f) as book:
            sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
            _require(sheets[9].get("name") == SHEET, "worksheet name")
            strings = ["".join(item.itertext()) for item in
                       ET.fromstring(book.read("xl/sharedStrings.xml")).findall("{*}si")]
            with book.open("xl/worksheets/sheet10.xml") as stream:
                previous = 0
                for _, row in ET.iterparse(stream):
                    if not row.tag.endswith("}row"):
                        continue
                    number = int(row.get("r"))
                    values = {}
                    for cell in row.findall("{*}c"):
                        raw = cell.findtext("{*}v")
                        if raw is not None:
                            col = cell.get("r")[:-len(str(number))]
                            values[col] = strings[int(raw)] if cell.get("t") == "s" else raw
                    row.clear()
                    if number > 130353:
                        _require(not values, f"unexpected data at row {number}")
                        continue
                    _require(number == previous + 1, f"row order at {number}")
                    previous = number
                    if number == 1:
                        _require(tuple(values.get(k) for k in "ABCDEFGH") == HEADER, "headers")
                    else:
                        yield number, values["G"], values["F"], values["E"], values["H"]
                _require(previous == 130353, "incomplete worksheet")


def _writer(handle, header):
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(header.split())
    return writer


def prepare(archive: Path, directory: Path) -> None:
    """Write the manifest, input tables and local published comparison values."""
    _require(not any(directory.iterdir()), "use an existing empty directory")
    groups = {(trait, block): [] for trait in COUNTS for block in SIZES}
    names = {(trait, block): set() for trait in COUNTS for block in SIZES}
    with (directory / "published.tsv").open("x", newline="", encoding="utf-8") as f:
        published = _writer(f, "row trait p adjusted")
        for row, trait, name, raw, adjusted in _read_book(archive):
            _require(trait in COUNTS and name and 0 <= float(raw) <= 1 and 0 <= float(adjusted) <= 1,
                     f"invalid fields at row {row}")
            published.writerow([row, trait, raw, adjusted])
            for block in (_block(row), "pooled"):
                key = (trait, block)
                if block != "pooled" and groups[key]:
                    _require(float(groups[key][-1][1]) <= float(raw), f"block order at row {row}")
                groups[key].append((row, raw))
                names[key].add(name)

    with (directory / "manifest.tsv").open("x", newline="", encoding="utf-8") as f:
        manifest = _writer(f, "family trait kind results p_column method alpha n_tests")
        for family, (trait, block) in _families().items():
            key = (trait, block)
            size = SIZES[block]
            _require(len(groups[key]) == size, f"family size {family}")
            _require(len(names[key]) == (32563 if block == "pooled" else size), f"names {family}")
            path = directory / (family + ".gsa.out")
            with path.open("x", newline="", encoding="utf-8") as result:
                table = _writer(result, "VARIABLE TYPE P")
                for number, raw in groups[key]:
                    table.writerow([f"ST15_{number}", "SET", raw])
            manifest.writerow([family, trait, "set", path.name, "P", "bh", ".05", size])


def _bh(rows, published):
    """Step up in descending P order, including all tied tests."""
    n = len(rows)
    bound = 1.0
    answers = {}
    for i, number in enumerate(sorted(rows, key=lambda r: published[r][1], reverse=True)):
        bound = min(bound, published[number][1] * n / (n - i))
        answers[f"ST15_{number}"] = (number, bound)
    return answers


def check(directory: Path, output: Path) -> dict:
    """Check both Java analyses against the full families and the published rows."""
    families = _families()
    groups = {key: [] for key in families.values()}
    published = {}
    with (directory / "published.tsv").open(encoding="utf-8", newline="") as f:
        for i, record in enumerate(csv.DictReader(f, delimiter="\t"), 2):
            _require(int(record["row"]) == i, "published row order")
            trait = record["trait"]
            published[i] = (trait, float(record["p"]), float(record["adjusted"]))
            groups[trait, _block(i)].append(i)
            groups[trait, "pooled"].append(i)
    _require(len(published) == 130352, "published row count")
    expected = {family: _bh(groups[key], published) for family, key in families.items()}
    summary = {family: dict(trait=trait, block=block, n_tests=SIZES[block],
                            reported_significant=0, significant=0, decision_changes=0,
                            maximum_error_vs_published=0.0, maximum_error_vs_bh=0.0)
               for family, (trait, block) in families.items()}
    with (output / "results.tsv").open(encoding="utf-8", newline="") as f:
        rows = csv.DictReader(f, delimiter="\t")
        for row in rows:
            family, key = row["family"], row["id"]
            _require(family in expected and key in expected[family], f"unknown or repeated {family} {key}")
            number, bh = expected[family].pop(key)
            trait, p, reported = published[number]
            record = summary[family]
            _require(row["trait"] == trait and row["kind"] == "set" and row["p_column"] == "P"
                     and row["method"] == "bh" and int(row["n_tests"]) == record["n_tests"]
                     and float(row["alpha"]) == .05 and float(row["p"]) == p, f"metadata {family} {key}")
            adjusted = float(row["adjusted_p"])
            hit = adjusted < .05
            _require(abs(adjusted - bh) <= TOLERANCE and row["significant"] == str(hit).lower(),
                     f"adjustment {family} {key}")
            record["significant"] += hit
            record["reported_significant"] += reported < .05
            record["decision_changes"] += hit != (reported < .05)
            record["maximum_error_vs_published"] = max(record["maximum_error_vs_published"],
                                                        abs(adjusted - reported))
            record["maximum_error_vs_bh"] = max(record["maximum_error_vs_bh"], abs(adjusted - bh))
    for family, (trait, block) in families.items():
        _require(not expected[family], f"missing Java results for {family}")
        tissue, gene, pooled, changes = COUNTS[trait]
        record = summary[family]
        if block == "pooled":
            _require(record["reported_significant"] == tissue + gene and record["significant"] == pooled
                     and record["decision_changes"] == changes, f"pooling sensitivity {family}")
        else:
            _require(record["maximum_error_vs_published"] <= TOLERANCE and record["decision_changes"] == 0
                     and record["significant"] == (tissue if block == "tissue_cell" else gene),
                     f"published split {family}")
    return dict(source=SOURCE, sha256=SHA256, sheet=SHEET, published_rows=len(published),
                interpretation="Separate BH by trait within rows 2–1329 and 1330–130353 reproduces "
                               "the reported values. This split is inferred from the workbook. Pooling "
                               "both blocks per trait changes 389 decisions at adjusted P < 0.05.",
                shared_names_per_trait=25, absolute_tolerance=TOLERANCE, families=summary)
