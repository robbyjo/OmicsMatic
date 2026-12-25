#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java ScaleData with every scaled value in the original Seurat RNA capture."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import zipfile

ROOT = Path(__file__).resolve().parents[3]
EVIDENCE = ROOT / "docs/literature/seurat-workflow-development"
PREFIX = "captures/regression-irlba-rann-multilevel/worker/"
SHA256 = "9171e8a1cb32f3724dae884ff23b8f026bbbd7f6f16d0c0fa6acfe211970dbc1"
TOLERANCE = 1e-9


def require(ok, message):
    if not ok:
        raise ValueError(message)


def matrix(text, genes, cells, entries, name):
    """Convert one-based Matrix Market gene-by-cell coordinates to cell rows."""
    lines = text.splitlines()
    require(lines[0] == "%%MatrixMarket matrix coordinate real general",
            f"{name}: unexpected Matrix Market format")
    rows = iter(line for line in lines[1:] if not line.startswith("%"))
    require(tuple(map(int, next(rows).split())) == (genes, cells, entries),
            f"{name}: unexpected dimensions or entry count")
    data = [[None] * genes for _ in range(cells)]
    seen = 0
    for row in rows:
        feature, sample, token = row.split()
        i, j = int(sample) - 1, int(feature) - 1
        require(0 <= i < cells and 0 <= j < genes, f"{name}: out-of-range coordinate")
        value = float(token)
        require(data[i][j] is None and math.isfinite(value),
                f"{name}: duplicate or nonfinite entry at {feature},{sample}")
        data[i][j] = value
        seen += 1
    require(seen == entries, f"{name}: incomplete matrix")
    return [[0.0 if x is None else x for x in row] for row in data]


def reference():
    archive = EVIDENCE / "qualification-evidence.zip"
    pins = json.loads((EVIDENCE / "VALIDATION.json").read_bytes())
    digest = hashlib.sha256()
    with archive.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            digest.update(block)
    require(digest.hexdigest() == pins["archive"]["sha256"] == SHA256
            and archive.stat().st_size == pins["archive"]["bytes"],
            f"Restore the pinned Seurat workflow archive at {archive}")
    with zipfile.ZipFile(archive) as z:
        def read(name):
            key = PREFIX + name
            raw = z.read(key)
            pin = pins["payloads"][key]
            require(len(raw) == pin["bytes"] and hashlib.sha256(raw).hexdigest() == pin["sha256"],
                    f"Changed Seurat control member {key}")
            return raw.decode("utf-8")

        params = json.loads(read("parameters.json"))
        report = json.loads(read("worker-report.json"))
        versions = report["versions"]
        require(versions["Seurat"] == "5.6.0" and versions["SeuratObject"] == "5.4.0"
                and report["source_guards"]["ScaleData.default"] is True
                and report["source_guards"]["RegressOutMatrix"] is True,
                "Unexpected Seurat version or source checks")
        require(params["normalization"] == "LogNormalize" and params["scale_center"] is True
                and params["scale_scale"] is True and params["scale_max"] == 10
                and params["regressors"] == [{"name": "v1", "kind": "numeric"},
                                             {"name": "v2", "kind": "factor", "levels": ["l1", "l2"]}],
                "Unexpected archived scaling or covariate settings")
        cells = read("cells.txt").splitlines()
        genes = read("data-features.txt").splitlines()
        selected = read("scale-features.txt").splitlines()
        require(len(cells) == len(set(cells)) == 96 and len(genes) == len(set(genes)) == 300
                and len(selected) == len(set(selected)) == 80 and set(selected) <= set(genes),
                "Unexpected archived cell or feature identifiers")
        # Keep the original decimal covariates. Regenerating them with a sequence
        # can change their last bits. V2 uses the original lexical level order.
        metadata = read("metadata.tsv")
        rows = [s.split("\t") for s in metadata.splitlines()]
        require(rows[0] == ["cell", "v1", "v2"] and [r[0] for r in rows[1:]] == cells
                and all(len(r) == 3 and math.isfinite(float(r[1])) for r in rows[1:])
                and sorted({r[2] for r in rows[1:]}) == ["l1", "l2"], "Invalid archived metadata")
        expression = matrix(read("data.mtx"), 300, 96, 24518, "data.mtx")
        expected = matrix(read("scale.mtx"), 80, 96, 7680, "scale.mtx")
    return cells, genes, selected, metadata, expression, expected


def check(java, jar, d):
    """Run in a fresh directory and return a JSON-compatible comparison summary."""
    java, jar, d = Path(java), Path(jar), Path(d)
    require(all(p.is_absolute() for p in (java, jar, d)), "Supply absolute Java, JAR and output paths")
    cells, genes, selected, metadata, expression, expected = reference()
    d.mkdir(parents=True, exist_ok=False)
    (d / "meta.tsv").write_bytes(metadata.encode("utf-8"))
    (d / "features.tsv").write_bytes(("gene\n" + "\n".join(selected) + "\n").encode("utf-8"))
    with (d / "data.tsv").open("x", encoding="utf-8", newline="\n") as out:
        out.write("cell\t" + "\t".join(genes) + "\n")
        for cell, row in zip(cells, expression):
            out.write(cell + "\t" + "\t".join(format(value, ".17g") for value in row) + "\n")

    command = [str(java), "-jar", str(jar), "seurat-groups", "scale", "--expression", "data.tsv",
               "--metadata", "meta.tsv", "--regress", "v1,v2", "--factors", "v2",
               "--features", "features.tsv", "--out", "analysis"]
    log = d / "scale.log"
    with log.open("xb") as stream:
        try:
            result = subprocess.run(command, cwd=d, stdin=subprocess.DEVNULL, stdout=stream,
                                    stderr=subprocess.STDOUT, timeout=180, check=False)
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise RuntimeError(f"ScaleData could not finish. Read {log}. {exc}") from exc
    if result.returncode:
        tail = log.read_bytes()[-4096:].decode("utf-8", errors="replace")
        raise RuntimeError(f"ScaleData exited {result.returncode}. Read {log}.\n{tail}")

    output = d / "analysis/scaled.tsv"
    rows = [s.split("\t") for s in output.read_text(encoding="utf-8").splitlines()]
    require(len(rows) == len(cells) + 1 and rows[0] == ["cell", *selected],
            f"{output}: wrong row count or feature order")
    require([row[0] for row in rows[1:]] == cells, f"{output}: cell identifiers or order changed")
    maximum, worst, fields = 0.0, None, 0
    for row, target in zip(rows[1:], expected):
        require(len(row) == len(selected) + 1, f"{output}: wrong width at {row[0]}")
        for gene, raw, truth in zip(selected, row[1:], target):
            error = abs(float(raw) - truth)
            require(math.isfinite(error), f"{output}: nonfinite value at {row[0]}, {gene}")
            if error > maximum:
                maximum, worst = error, (row[0], gene, raw, truth)
            fields += 1
    require(fields == 7680, f"Only {fields} reference values checked")
    require(maximum <= TOLERANCE,
            f"Maximum absolute error {maximum} exceeds {TOLERANCE} at (cell, gene, actual, expected) {worst}")
    return dict(capture=PREFIX, archive_sha256=SHA256, seurat="5.6.0", seurat_object="5.4.0",
                cells=len(cells), input_genes=len(genes), scaled_genes=len(selected), fields=fields,
                cell_order_verified=True, feature_order_verified=True,
                max_absolute_error=maximum, tolerance=TOLERANCE)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(check(args.java.resolve(), args.jar.resolve(), args.out.resolve()), indent=2))
