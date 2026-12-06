#!/usr/bin/env python3
"""Assemble compact tissue-level comparisons, donor input verification, and P094 source boundaries."""

import argparse
import hashlib
import json
from pathlib import Path


def read(path):
    return json.loads(path.read_text())


def assemble(args):
    selection = read(args.selection)
    tissues = {"epithelium": read(args.epithelium), "mesenchyme": read(args.mesenchyme)}
    refs = {"epithelium": 18, "mesenchyme": 24}
    jars = {record["jar_sha256"] for record in tissues.values()}
    if len(jars) != 1 or not selection.get("sample"):
        raise ValueError("Missing source library or inconsistent software artifact")
    for name, record in tissues.items():
        record["cross_version_binarization"] = read(getattr(args, name + "_cross"))
        record["cross_version_memberships_match"] = all(
            axis["only_v1_0_2"] == axis["only_v2_0a0"] == 0
            and axis["common_scores"]["pass"]
            for axis in record["cross_version_binarization"]["axes"].values()
        )
        if (
            record["topics"] != refs[name]
            or record["axes"]["cell"]["features"]
            != selection["tissues"][name]["barcodes"]
        ):
            raise ValueError(f"Unexpected number of topics or donor cells for {name}")
    libraries = {
        entry["sample"]: entry
        for entry in (read(args.female_library), read(args.male_library))
    }
    if selection["sample"] not in libraries:
        raise ValueError(
            "The selected source library is absent from the supplied library receipts"
        )
    p094 = read(args.p094)
    matches = p094["reported_only"] == p094["recomputed_only"] == 0
    status = (
        all(
            x["status"] == "PASS" and x["cross_version_memberships_match"]
            for x in tissues.values()
        )
        and matches
    )
    result = {
        "schema_version": 1,
        "status": "PASS" if status else "DISCREPANCY",
        "jar_sha256": jars.pop(),
        "P008": {
            "sample": selection["sample"],
            "historical_model_weights_available": False,
            "historical_whole_cohort_replayed": False,
            "historical_candidate_topic_counts": list(range(2, 51, 2)),
            "historical_MALLET_workers": {"epithelium": 20, "mesenchyme": 24},
            "comparison_workers": 1,
            "comparison_scope": "Two donor-specific reference models on all eligible published cells in a donor present in both author notebooks. The authors' original combined donor barcodes, weighted models and binarized memberships were absent from the located releases.",
            "historical_pycistopic_and_MALLET_versions": "The notebooks did not identify version numbers. The donor model benchmarks use explicit reference versions.",
            "notebook_sha256": {
                "epithelium": "ed42cbc20bae0334e39f7bbd527553c467648644770524c0f404239e5e108950",
                "mesenchyme": "5690f9e24d71bc612a3266e48506932a4107e5679aa5f2a750dd0eba7d24d656",
            },
            "selection": selection,
            "tissues": tissues,
            "libraries": libraries,
        },
        "P094": {
            "study_version": "2.0a0",
            "runtime_status": "SKIPPED_MISSING_ORIGINAL_INPUTS",
            "historical_model_weights_available": False,
            "historical_topic_fit_replayed": False,
            "release": {
                "code": "10.5281/zenodo.21825224",
                "tag": "v1.0.1",
                "commit": "ea1a5fcc81495d889c3d4252f62d658ce53df0b2",
                "data": "10.5061/dryad.7m0cfxq8t",
                "version_id": 443767,
                "file": "single_cell_multiom.tar.gz",
                "file_id": 4779127,
                "bytes": 62637797200,
                "publisher_sha256": "a2735e1313839a2bd6f41d4ca9f3b8fd5c58fcdb32cf99cf931e009b41185c19",
            },
            "action": "For a historical comparison, provide the authors' SEACells metacell membership or ordered metacell accessibility matrix, region and cell topic probabilities, chosen topic count, and the binarization settings and outputs. The archived public README lists single-cell matrices and fragments for twelve samples. The study portal lists RNA and spatial data.",
            "region_dictionary": p094,
        },
        "driver_sha256": {
            name: hashlib.sha256(
                Path(__file__).with_name(name).read_bytes()
            ).hexdigest()
            for name in (
                "study_evidence.py",
                "study_library.py",
                "study_model.py",
                "study_p094.py",
                "study_select.py",
                "study_cross_version.py",
            )
        },
    }
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if not status:
        raise ValueError("A discrepancy is retained in the study receipt")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in (
        "epithelium",
        "mesenchyme",
        "epithelium-cross",
        "mesenchyme-cross",
        "selection",
        "female-library",
        "male-library",
        "p094",
        "output",
    ):
        p.add_argument("--" + name, required=True, type=Path)
    assemble(p.parse_args())
