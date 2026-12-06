#!/usr/bin/env python3
"""Compare native Java, headless Java adapter and original CellProfiler on complete P040 ROI P001_1."""

import argparse
import csv
import json
import subprocess
from pathlib import Path
import pandas as pd
from study_p040 import compare, sha, write_json


def checked(command, log):
    with log.open("w") as f:
        subprocess.run(list(map(str, command)), stdout=f, stderr=subprocess.STDOUT, check=True)


def unique(root, name):
    hits = list(root.rglob(name))
    if len(hits) != 1:
        raise ValueError(f"Expected one {name} under {root}. Found {len(hits)}")
    return hits[0]


def bench(args):
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    prepared = args.prepared.resolve()
    export = args.export.resolve()
    java = [args.java, "-Xmx12g", "-jar", args.jar.resolve(), "cellprofiler"]
    native = out / "native"
    adapter = out / "adapter"
    checked(
        [
            *java,
            "measure",
            "--labels",
            prepared / "native-input/labels.tif",
            "--channels",
            prepared / "native-input/channels.tsv",
            "--out",
            native,
        ],
        out / "native.log",
    )
    checked(
        [
            *java,
            "run",
            "--pipeline",
            prepared / "p040-fullstack-measurement.cppipe",
            "--file-list",
            prepared / "files.txt",
            "--runtime",
            args.runtime.resolve(),
            "--version",
            "4.2.4",
            "--plugins-dir",
            args.plugins.resolve(),
            "--out",
            adapter,
        ],
        out / "adapter.log",
    )
    results = adapter / "results"
    direct = args.direct.resolve()
    actual_exports = {
        "native": native / "results/objects.tsv",
        "direct_upstream": direct / "cell.csv",
        "adapter_upstream": unique(results, "cell.csv"),
    }
    records = {}
    for name, file in actual_exports.items():
        receipt = out / (name + ".json")
        compare(export, prepared, file, "native" if name == "native" else "upstream", receipt)
        records[name] = json.loads(receipt.read_text())
    expected = pd.read_csv(actual_exports["direct_upstream"], float_precision="round_trip")
    observed = pd.read_csv(actual_exports["adapter_upstream"], float_precision="round_trip")
    pd.testing.assert_frame_equal(expected, observed, check_exact=True)
    with (direct / "Image.csv").open() as f:
        image = list(csv.DictReader(f))
    if (
        len(image) != 1
        or int(float(image[0]["Count_cell"])) != 1626
        or int(image[0]["Scaling_FullStack"]) != 65535
    ):
        raise ValueError("Unexpected original upstream image metadata")
    input_report = json.loads((prepared / "input.json").read_text())
    report = {
        "schema_version": 1,
        "status": "PASS",
        "jar_sha256": sha(args.jar),
        "roi": input_report["roi"],
        "image_count": 1,
        "image_width": 500,
        "image_height": 500,
        "objects": 1626,
        "channels": 40,
        "object_marker_pairs": 65040,
        "paper_source": input_report,
        **records,
        "direct_and_adapter_cell_table": {
            "rows": len(expected),
            "columns": len(expected.columns),
            "all_fields_exact": True,
            "file_bytes_identical": sha(actual_exports["direct_upstream"])
            == sha(actual_exports["adapter_upstream"]),
        },
        "runtime_version": "4.2.4",
        "upstream_source_date_revision": 424,
        "plugins": "ImcPluginsCP v4.2.1 (reference release); original custom plugin checkout unspecified.",
        "audit_sources": {
            "R_extraction_driver_sha256": sha(Path(__file__).with_name("study_extract_p040.R")),
            "measurement_driver_sha256": sha(Path(__file__).with_name("study_p040.py")),
            "benchmark_driver_sha256": sha(Path(__file__)),
        },
        "P018": "Published numeric WFA endpoints are described in STUDY-SOURCES.json. Matching original manually curated WFA/PV labels and source images were unavailable for the pixel-level P018 replay.",
        "scope": "Complete single released P040 image and given cell mask, measurement branch of its third project. Original probability maps and classifiers needed to replay earlier study segmentation branches were unavailable.",
    }
    write_json(out / "STUDY-COMPARISON.json", report)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("export", "prepared", "direct", "runtime", "plugins", "jar", "out"):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--java", default="java")
    bench(p.parse_args())
