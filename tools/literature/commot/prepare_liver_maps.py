"""Extract the two published liver spot maps and prepare a two-gene COMMOT sensitivity analysis."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from urllib.request import urlopen

PREFIX = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12695644.1/41588_2025_2407_"
SOURCES = [
    ("MOESM10_ESM.xlsx", "Fig. 6g", "51c4ea0bb1cff1ca7f37db8c112bd371c2e12e1ceff727401894064ae6e0b840"),
    ("MOESM16_ESM.xlsx", "Extended Data Fig. 5e", "dbceb7785a67c892c980170d2b88aab2ea5ab8007761962963f35a5f57d7ac7e"),
]
HEADER = ["spot", "RSPO3", "LGR6", "sample", "array_row", "array_col"]
SIZES = {"MASH-3096": 805, "MASH-9136": 601}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def extract(directory):
    import openpyxl
    tables, provenance = [], []
    for file, sheet, expected in SOURCES:
        url = PREFIX + file
        with urlopen(url, timeout=90) as response:
            data = response.read()
        require(hashlib.sha256(data).hexdigest() == expected, "Source workbook changed: " + sheet)
        book = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True)
        try:
            rows = iter(book[sheet].values)
            require(list(next(rows)) == [None] + HEADER[1:], "Unexpected sheet header")
            tables.append(list(rows))
        finally:
            book.close()
        provenance.append(dict(url=url, sheet=sheet, sha256=expected, bytes=len(data)))
    rows = tables[0]
    require(rows == tables[1], "The two published figure sheets disagree")
    require(Counter(row[3] for row in rows) == SIZES, "Unexpected sample sizes")
    require(len(set(row[0] for row in rows)) == len(rows), "Duplicated spot identifiers")
    require(len(set(row[3:] for row in rows)) == len(rows), "Duplicated within-section array positions")
    for spot, ligand, receptor, sample, row, col in rows:
        require(spot.startswith(sample + "_"), "Sample and spot identifiers differ")
        require(all(isinstance(x, int) and x >= 0 for x in (ligand, receptor, row, col)),
                "Invalid source counts or array indices")
        require((row + col) % 2 == 0, "Unexpected Visium grid parity")
    directory.mkdir(parents=True, exist_ok=False)
    spot_file = directory / "published-spots.tsv"
    with spot_file.open("x", newline="", encoding="utf8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(rows)
    receipt = dict(study_doi="10.1038/s41588-025-02407-8", sources=provenance, sheets_agree=True,
                   rows=len(rows), samples=SIZES, projection_sha256=hashlib.sha256(spot_file.read_bytes()).hexdigest())
    (directory / "paper-maps.json").write_text(json.dumps(receipt, indent=2) + "\n")


def prepare(source, directory):
    import anndata
    import commot
    import numpy as np
    import pandas as pd
    from scipy import sparse
    with source.open(encoding="utf8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        require(reader.fieldnames == HEADER, "Unexpected source projection")
        rows = list(reader)
    require(Counter(r["sample"] for r in rows) == SIZES, "Figure sample sizes differ")
    directory.mkdir(exist_ok=False)
    pair = pd.DataFrame([["RSPO3", "LGR6", "RSPO3-LGR6-figure"]], columns=["ligand", "receptor", "pathway"])
    pair.to_csv(directory / "pair.tsv", sep="\t", index=False)
    summary = {}
    for sample, count in SIZES.items():
        selected = [r for r in rows if r["sample"] == sample]
        values = np.array([[int(r["RSPO3"]), int(r["LGR6"])] for r in selected], dtype=float)
        data = anndata.AnnData(sparse.csr_matrix(values), obs=pd.DataFrame(index=[r["spot"] for r in selected]),
                               var=pd.DataFrame(index=["RSPO3", "LGR6"]), dtype="float64")
        array = np.array([[int(r["array_row"]), int(r["array_col"])] for r in selected])
        # Adjacent capture spots are one lattice unit apart, including diagonally adjacent rows.
        data.obsm["spatial"] = np.column_stack((array[:, 1] / 2, array[:, 0] * math.sqrt(3) / 2))
        data.obs["array_row"], data.obs["array_col"] = array.T
        data.write_h5ad(directory / (sample + ".h5ad"))
        filtered = commot.pp.filter_lr_database(pair.copy(), data, min_cell_pct=0.05)
        expressed = (values > 0).sum(axis=0)
        require(len(filtered) == int(np.min(expressed) >= 0.05 * count), "Expression filter disagrees")
        summary[sample] = dict(spots=count, RSPO3_positive_spots=int(expressed[0]), LGR6_positive_spots=int(expressed[1]),
                               RSPO3_count_sum=int(values[:, 0].sum()), LGR6_count_sum=int(values[:, 1].sum()),
                               pair_passes_five_percent=bool(len(filtered)))
    result = dict(samples=summary, radii_in_neighbor_spacings=[1.25, 2.25], targeted_filter=0,
                  expression="Published two-gene spot counts, preserved on their reported scale.",
                  interpretation="Targeted two-gene sensitivity analysis. The paper does not report a radius or publish the original numerical communication vectors.")
    (directory / "study-design.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    a = sub.add_parser("extract")
    a.add_argument("--out", required=True, type=Path)
    b = sub.add_parser("prepare")
    b.add_argument("--source", required=True, type=Path)
    b.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.command == "extract":
        extract(args.out)
    else:
        prepare(args.source, args.out)
