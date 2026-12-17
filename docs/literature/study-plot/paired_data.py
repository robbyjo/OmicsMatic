# SPDX-License-Identifier: GPL-3.0-or-later
"""Published P-value pairs for numerical plot checks. No individual observations or network access."""
import csv
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile

# Public workbooks from the PMC Open Access distribution. Hash before opening ZIP members.
_WORKBOOKS = {
    "P072": ("10.1038/s41588-023-01584-8", "PMC10786718.1", "41588_2023_1584_MOESM4_ESM.xlsx",
             1373316, "5fab8e371bca73367f6cbfb850f310ae812639a4a618ffac6921d832871ea18b"),
    "P073": ("10.1038/s41588-024-02019-8", "PMC11631754.1", "41588_2024_2019_MOESM4_ESM.xlsx",
             395416, "8461899b50e85766188f0d98cb983558b0f0715d20b253900caf516684361b6e"),
    "P102": ("10.1038/s41588-024-01957-7", "PMC11549052.1", "41588_2024_1957_MOESM3_ESM.xlsx",
             40724834, "feda1143a43689b5c44d044dfa68a9d4dd16a71903c9adf48db7e526b39648a1"),
}
_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def _read(source, paper, *sheets):
    """Read only the pinned worksheet cells and the shared strings they reference."""
    doi, version, name, size, digest = _WORKBOOKS[paper]
    url = f"https://pmc-oa-opendata.s3.amazonaws.com/{version}/{name}"
    data = (source / name).read_bytes()
    if len(data) != size or sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected {paper} workbook. Restore {url} and check SHA-256 {digest}")
    meta = dict(paper=paper, doi=doi, file=name, bytes=size, sha256=digest, url=url)
    tables, strings = {}, {}
    with ZipFile(BytesIO(data)) as book:
        for sheet in sheets:
            table = tables[sheet] = {}
            for row in ET.fromstring(book.read(f"xl/worksheets/sheet{sheet}.xml")).iter(_NS + "row"):
                record = table[int(row.get("r"))] = {}
                for cell in row.findall(_NS + "c"):
                    col = cell.get("r").rstrip("0123456789")
                    value = cell.findtext(_NS + "v", "")
                    if cell.get("t") == "s":
                        value = int(value)
                        strings[value] = None
                    record[col] = value
        # The largest workbook contains over 600,000 strings in unrelated sheets.
        with book.open("xl/sharedStrings.xml") as stream:
            index, last = 0, max(strings)
            for _, node in ET.iterparse(stream):
                if node.tag != _NS + "si":
                    continue
                if index in strings:
                    strings[index] = "".join(node.itertext())
                node.clear()
                if index == last:
                    break
                index += 1
    for table in tables.values():
        for row in table.values():
            for key, value in row.items():
                if isinstance(value, int):
                    row[key] = strings[value]
    return meta, tables


def _write(first, second, pairs, expected, regional=False):
    if len(pairs) != expected or len({pair[0] for pair in pairs}) != expected:
        raise ValueError(f"Expected {expected} distinct paired identifiers")
    for key, left, right, *_ in pairs:
        if not key or not (0 < float(left) <= 1 and 0 < float(right) <= 1):
            raise ValueError(f"Invalid paired P-values at {key}")
    if first.resolve() == second.resolve():
        raise ValueError("Use distinct TSV paths")
    for index, path in enumerate((first, second), 1):
        with path.open("w", encoding="utf-8", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(["id", "p", "chr", "pos"] if regional else ["id", "p"])
            for pair in pairs:
                writer.writerow([pair[0], pair[index], *pair[3:]])


def prepare(source: Path, first: Path, second: Path):
    """P072. One hg19 locus, two models of the same multi-ancestry GWAS."""
    meta, tables = _read(source, "P072", 3, 6)
    # Use the Random-effect block. The MR-MEGA block has a different column order.
    lead = tables[3][99]
    if (lead["A"], lead["C"]) != ("Random-effect", "rs1944734"):
        raise ValueError("Unexpected lead row")
    proxy_rows = [r for r in tables[6].values() if r.get("D") == lead["C"]]
    if len(proxy_rows) != 21:
        raise ValueError("Expected 21 published proxy entries")
    unique = {}
    for row in proxy_rows:
        key = row["E"]
        values = (key, row["R"], row["S"], int(float(row["H"])), int(float(row["I"])))
        if unique.setdefault(key, values) != values:
            raise ValueError(f"Conflicting proxy values for {key}")
    pairs = [(lead["C"], lead["O"], lead["P"], int(float(lead["D"])), int(float(lead["E"])))]
    pairs.extend(unique.values())
    pairs.sort(key=lambda pair: pair[4])
    if any(pair[3] != 11 for pair in pairs):
        raise ValueError("Expected chromosome 11")
    _write(first, second, pairs, 9, regional=True)
    return dict(meta, first_label="Random effects", second_label="MR-MEGA",
                expected_intersection=9, build="hg19", locus="rs1944734",
                evidence=[
                    "Supplementary Table 3 row 99, columns C:E and O:P, gives the lead and both P-values.",
                    "Table 6 columns E, H:I and R:S give the proxy rsID, coordinates and P-values for lead D = rs1944734.",
                    "This lead has the most distinct complete proxies in Table 6. The 21 entries across methods "
                    "and populations agree on positions and both P-values for eight distinct proxies.",
                ],
                caveats=[
                    "Selected locus 42 compares two models of the same GWAS. It cannot establish colocalization.",
                    "The authors used LocusCompareR for brain eQTL versus GWAS comparisons at novel loci. "
                    "Tables 10 and 11 provide minima. The paired regional inputs for Supplementary Fig. 8 are absent.",
                ])


def prepare_p073(source: Path, first: Path, second: Path):
    """P073. Match the two lead variants exactly within a reported comparison."""
    meta, tables = _read(source, "P073", 12)
    pairs, variants = [], set()
    for number in range(4, 1249):
        row = tables[12][number]
        if row["I"] == row["K"]:
            variants.add(row["I"])
            pairs.append((f"ST11_{number}_{row['I']}", row["J"], row["L"]))
    if len(variants) != 95:
        raise ValueError("Expected 95 distinct shared lead variants")
    _write(first, second, pairs, 148)
    return dict(meta, first_label="GWAS lead", second_label="sQTL lead",
                expected_intersection=148, distinct_variants=95,
                evidence=[
                    "Supplementary Table 11 rows 4-1248, columns J and L. Retain 148 of 1,245 comparisons "
                    "where lead IDs in I and K agree exactly, including both allele fields.",
                    "Figure 5f uses the minimum P-value product after filtering duplicate positions. "
                    "The authors' script reads local merged tables and LD files.",
                ],
                figure_script="https://github.com/boxiangliulab/AIDA_phase1_sQTL/blob/"
                              "81c54ad947c843d78255ba8ac623f79a6863df43/Figures/Figure5/Figure5F.R",
                figure_script_sha256="3c01094fe775dde6c8d84d55ecbd85979f2e67b3901e93c6b42442f8232125cb",
                caveats=[
                    "Selected reported comparisons across traits and cell types. Row numbers in IDs keep "
                    "repeated variants separate. Only the scatterplot is meaningful.",
                    "The Figure 5 source workbook covers panel a. These GWAS/sQTL lead pairs do not reproduce "
                    "the cis-eQTL versus trans-sQTL regional plots in panel f.",
                ])


def prepare_p102(source: Path, first: Path, second: Path):
    """P102. Keep repeated variants distinct by published association number."""
    meta, tables = _read(source, "P102", 19)
    pairs, variants = [], set()
    # Stop before the independent annotation block below the association table.
    for number in range(14, 292):
        row = tables[19][number]
        if row["A"] != str(number - 13) or not row["B"].startswith("SV_"):
            raise ValueError(f"Unexpected Supplementary Table 18 row {number}")
        variants.add(row["B"])
        pairs.append((f"ST18_{row['A']}_{row['B']}", row["D"], row["J"]))
    if len(variants) != 99:
        raise ValueError("Expected 99 distinct structural variants")
    _write(first, second, pairs, 278)
    return dict(meta, first_label="SV-GWAS", second_label="SV-eQTL",
                expected_intersection=278, distinct_variants=99,
                evidence=[
                    "Supplementary Table 18 rows 14-291, association number A and SV index B. "
                    "Columns D and J report both P-values for the same SV in each comparison.",
                ],
                caveats=[
                    "This scatterplot mixes selected summaries from multiple loci and traits. "
                    "Association numbers distinguish repeated variants.",
                    "The table contains selected targets and omits other variants in the authors' regional analyses. "
                    "No posterior probabilities or linkage estimates are calculated.",
                ])
