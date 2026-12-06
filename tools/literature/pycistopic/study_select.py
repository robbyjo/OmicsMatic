#!/usr/bin/env python3
"""Select the published Müllerian labels for a caller-supplied P008 library."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

GROUPS = {
    "epithelium": {
        "Fallopian Epi": "FallopianEpi",
        "Uterus/Cervix Epi": "UterusCervixEpi",
        "Upper Vagina Epi": "UpperVaginaEpi",
    },
    "mesenchyme": {
        "Fallopian Mese": "FallopianMese",
        "Uterus Mese": "UterusMese",
        "Cervix Mese": "CervixMese",
        "Upper Vagina Mese": "UpperVaginaMese",
    },
}


def select(metadata, out, library):
    with metadata.open(newline="") as stream:
        donor = [r for r in csv.DictReader(stream) if r["Sample"] == library]
    stages = {r["stage"] for r in donor}
    if len(stages) != 1:
        raise ValueError(
            "The requested library must occur with one stage in the supplied annotation file"
        )
    out.mkdir(parents=True, exist_ok=False)
    record = {
        "paper": "P008",
        "sample": library,
        "stage_PCW": stages.pop(),
        "source_annotated_cells": len(donor),
        "source_metadata_sha256": hashlib.sha256(metadata.read_bytes()).hexdigest(),
        "tissues": {},
    }
    for tissue, labels in GROUPS.items():
        destination = out / (tissue + ".tsv")
        seen = set()
        counts = Counter()
        with destination.open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(
                [
                    "barcode",
                    "HarmonisedClusters",
                    "cell",
                    "Sample",
                    "predictedGroup_Un",
                    "predictedScore_Un",
                ]
            )
            for row in donor:
                source = row["predictedGroup_Un"]
                if source not in labels or float(row["predictedScore_Un"]) < 0.5:
                    continue
                sample, sep, barcode = row["cell"].partition("#")
                if sample != library or sep != "#" or not barcode or barcode in seen:
                    raise ValueError("Malformed or duplicated released cell identity")
                seen.add(barcode)
                counts[labels[source]] += 1
                writer.writerow(
                    [
                        barcode,
                        labels[source],
                        row["cell"],
                        sample,
                        source,
                        row["predictedScore_Un"],
                    ]
                )
        record["tissues"][tissue] = {
            "barcodes": len(seen),
            "groups": dict(sorted(counts.items())),
            "tsv_sha256": hashlib.sha256(destination.read_bytes()).hexdigest(),
        }
    record["scope"] = (
        "All eligible, released donor cells at predictedScore_Un >= 0.5. The paper applied unseeded global random sampling before excluding some donors, and its historical downsampled barcode lists were not deposited."
    )
    (out / "selection.json").write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("metadata", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument(
        "--sample",
        required=True,
        help="Author library identifier in the supplied annotation file",
    )
    args = p.parse_args()
    select(args.metadata, args.out, args.sample)
