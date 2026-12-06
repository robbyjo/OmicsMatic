#!/usr/bin/env python3
"""Check that the published P018 WFA project stops before headless ROI curation."""

import argparse
import hashlib
import json
import subprocess
import zipfile
from pathlib import Path

PROJECT = "CellProfilerPipelines-main/WFAAnalysis/Trinity_Database_tif_format_Lauraedit_juvenile.cpproj"
PROJECT_SHA256 = "931e3ccf1258fa3a51a58327d759af8e5740d54d0d77c69eb529f8e9ae1f5f27"


def file_sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def verify(args):
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    project = out / "wfa.cpproj"
    with zipfile.ZipFile(args.pipeline_archive) as archive:
        project.write_bytes(archive.read(PROJECT))
    if file_sha(project) != PROJECT_SHA256:
        raise ValueError("Unexpected P018 WFA project content")
    run = out / "run"
    invocation = [
        args.java,
        "-jar",
        str(args.jar.resolve()),
        "cellprofiler",
        "run",
        "--pipeline",
        str(project),
        "--file-list",
        str(args.file_list.resolve()),
        "--runtime",
        str(args.runtime.resolve()),
        "--version",
        "4.2.5",
        "--out",
        str(run),
    ]
    with (out / "cli.log").open("w") as log:
        status = subprocess.run(
            invocation, stdout=log, stderr=subprocess.STDOUT
        ).returncode
    warning = (run / "WARNINGS.md").read_text().strip()
    expected = [
        "EditObjectsManually",
        "GUI curation",
        "export label images",
        "cellprofiler measure",
    ]
    if (
        status == 0
        or not all(x in warning for x in expected)
        or any((run / "results").rglob("*"))
    ):
        raise ValueError("Expected an actionable stop before any headless analysis")
    result = {
        "schema_version": 1,
        "status": "EXPECTED_MANUAL_CURATION_STOP",
        "paper": "P018",
        "project": PROJECT,
        "project_sha256": PROJECT_SHA256,
        "reported_project_version": "4.2.5",
        "jar_sha256": file_sha(args.jar),
        "driver_sha256": file_sha(Path(__file__)),
        "cli_exit_code": status,
        "diagnostic": warning,
        "scientific_outputs": 0,
        "scope": "A supplied valid P040 file list satisfied the CLI's input option. The P018 project required manual edits before launching headless image analysis. P018 image and label values were unavailable for study replay.",
    }
    (out / "STUDY-P018-MANUAL.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("pipeline-archive", "file-list", "runtime", "jar", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--java", default="java")
    verify(parser.parse_args())
