#!/usr/bin/env python3
"""Select the documented inputs from operator-held study archives or create a deterministic numerical example."""

import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import random
import zipfile

MEMBERS = {
    "bin1.tsv": ("P019-BIN1-published-forest-plot-checks.zip", "bin1/all-15-qnorm.tsv"),
    "pheat.tsv": ("pheatmap-study-results-v1.zip", "matrices/P167.tsv"),
    "atac.tsv": ("fetal-liver-ATAC-Fig4d-128peaks-private-v1.zip", "sampled-ATAC.tsv"),
    "colors.tsv": ("fetal-liver-ATAC-Fig4d-128peaks-private-v1.zip", "colors.tsv"),
    "condition.tsv": ("fetal-liver-ATAC-Fig4d-128peaks-private-v1.zip", "condition.tsv"),
    "condition-colors.tsv": ("fetal-liver-ATAC-Fig4d-128peaks-private-v1.zip", "condition-colors.tsv"),
    "stock-rows.txt": ("fetal-liver-ATAC-Fig4d-128peaks-private-v1.zip", "stock-rows.txt"),
    "stock-cols.txt": ("fetal-liver-ATAC-Fig4d-128peaks-private-v1.zip", "stock-cols.txt"),
    "logcounts.tsv.gz": ("R031-public-germ-cell-markers-v1.zip", "prepared/assay.tsv.gz"),
    "cells.tsv": ("R031-public-germ-cell-markers-v1.zip", "prepared/SPD.tsv"),
    "pvalues.tsv": (
        "qvalue-published-study-evidence-v1.zip",
        "refs/R043/dMean__Epithelial_24_ct_all.tsv.gz",
    ),
}


SOURCE_SHA256 = {
    "atac.tsv": "2773fb17fa17b0d1dda10dcc22e3e1e773297c78f0da90586081850f9b7371f4",
    "bin1.tsv": "f47cc5302598cded10bf1a0961a6c395fed92600de5153a16d38a28096a707c7",
    "cells.tsv": "2d316d534fb7bd270037a8fc51eb2664803b180a9b2760ef6a0be4db0353ded9",
    "colors.tsv": "b9f6d604830e76aee16658134e345f8b6c232b683b4f620091de9c4afb47e1a4",
    "condition-colors.tsv": "65d591f29e5c6580b839a8911cd530923b28a0336cb97c455f5752cdc1a247c0",
    "condition.tsv": "2745f40b2edf42e7d96b2d07412242c676397d9589611d73af355fbf02ee5d4f",
    "logcounts.tsv.gz": "5cd7c49b974a28fa027c64437c666308bee74eed890386b1afe82354ab7b3250",
    "pheat.tsv": "287cfd3b7a74cbd87c9ddf2871f47f12d7c23e1a22d39e475e034e308fc84665",
    "pvalues.tsv": "75e54e53ee89f722be368a14b7d06feabd75dbe1b0caeaaeef4dbd6955b1f0a8",
    "stock-cols.txt": "1e41ce17da93c84a1e48682b7d654091ba3b468764fc4110fd2c6a6eb091f3c9",
    "stock-rows.txt": "a39f7c08077555883556d4f33a92b43e30461a961ecb5d5e8540dc7901dd6c20"
}


def tsv(path, header, rows):
    from contextlib import ExitStack

    with ExitStack() as stack:
        if path.suffix == ".gz":
            raw = stack.enter_context(path.open("wb"))
            compressed = stack.enter_context(gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0))
            stream = stack.enter_context(io.TextIOWrapper(compressed, encoding="utf-8", newline=""))
        else:
            stream = stack.enter_context(path.open("w", encoding="utf-8", newline=""))
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def restore(archives, dest):
    records = {}
    for name, (archive, member) in MEMBERS.items():
        hits = list(archives.rglob(archive))
        if len(hits) != 1:
            raise ValueError(f"Expected exactly one {archive} below the reference directory")
        with zipfile.ZipFile(hits[0]) as z:
            raw = z.read(member)
        if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256[name]:
            raise ValueError(f"Unexpected bytes for {archive}/{member}")
        target = dest / name
        if name == "pvalues.tsv":
            with gzip.open(io.BytesIO(raw), "rt", encoding="utf-8") as stream:
                rows = csv.DictReader(stream, delimiter="\t")
                tsv(
                    target,
                    ["id", "p", "reported_qval"],
                    ([r["phenotype_id"], r["pval_beta"], r["qval"]] for r in rows),
                )
        else:
            target.write_bytes(raw)
        records[name] = {
            "source_archive": archive,
            "source_member": member,
            "source_sha256": hashlib.sha256(raw).hexdigest(),
            "input_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
        }
    return records


def demo(dest):
    rng = random.Random(46017)
    tsv(
        dest / "bin1.tsv",
        ["study", "yi", "se"],
        ([f"study{i}", rng.gauss(0.15, 0.45), 0.08 + rng.random() * 0.12] for i in range(18)),
    )
    tsv(
        dest / "pvalues.tsv",
        ["id", "p"],
        ([f"gene{i}", rng.random() ** (3 if i % 3 == 0 else 1)] for i in range(2000)),
    )
    row_ids = [f"feature{i:02d}" for i in range(38)]
    cols = [f"sample{i}" for i in range(8)]
    for label in ("atac.tsv", "pheat.tsv"):
        tsv(
            dest / label, ["id", *cols], ([row, *[rng.gauss(0, 0.65) for _ in cols]] for row in row_ids)
        )
    tsv(dest / "colors.tsv", ["value", "color"], [[-2, "#2166AC"], [0, "#FFFFFF"], [2, "#B2182B"]])
    tsv(
        dest / "condition.tsv",
        ["id", "condition"],
        [[name, "FetuA" if i >= 4 else "untreated"] for i, name in enumerate(cols)],
    )
    tsv(
        dest / "condition-colors.tsv",
        ["annotation", "value", "color"],
        [["condition", "untreated", "#999999"], ["condition", "FetuA", "#AA6600"]],
    )
    (dest / "stock-rows.txt").write_text("\n".join(row_ids[::-1]) + "\n")
    (dest / "stock-cols.txt").write_text("\n".join(cols) + "\n")
    cells = [f"c{i}" for i in range(240)]
    tsv(
        dest / "cells.tsv",
        ["cell", "group"],
        [[c, "rest" if i < 120 else "case"] for i, c in enumerate(cells)],
    )

    def expr():
        for g in range(45):
            vals = []
            for i in range(len(cells)):
                effect = i >= 120 and g % 3 == 0
                vals.append(
                    0
                    if rng.random() < (0.32 if effect else 0.46)
                    else max(0.05, rng.gauss(1.8 + 0.55 * effect, 0.5))
                )
            yield [f"feature{g:02d}", *vals]

    tsv(dest / "logcounts.tsv.gz", ["gene", *cells], expr())
    return {"source": "seeded numerical example", "seed": 46017}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--archives", type=Path)
    group.add_argument("--demo", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    info = restore(args.archives, args.out) if args.archives else demo(args.out)
    (args.out / "source.json").write_text(json.dumps(info, indent=2) + "\n")
