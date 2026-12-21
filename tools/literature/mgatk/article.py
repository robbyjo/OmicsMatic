# SPDX-License-Identifier: GPL-3.0-or-later
"""P144 Methods, published depth distributions and gene-level Fisher transforms."""
import csv
import hashlib
import io
import math
from pathlib import Path
import urllib.request
import xml.etree.ElementTree as ET

COMMIT = "8c5d6d7d572bf1c37e2976f691568b1698ab9015"
GITHUB = f"https://raw.githubusercontent.com/reznik-lab/rrna-hotspots/{COMMIT}/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12597822.1/"
XML = "PMC12597822.1.xml"
PINS = {
    XML: "084f83cf713abecdee19731c157de0d166428cd5dd7cd00efc1a41c335288fc0",
    "results/143b/heteroplasmy_1227.csv": "f49f5678d76d07984668207756772b4bb65491b2427b50e1e7330cfb80e84eb6",
    "results/143b/be1_ranks.csv": "6f0a7e8ade40611528ba92000b0c76f3d0066196fc91c57fb48891fb2daf17e9",
    "results/143b/be2_ranks.csv": "781d6bd182d4beb3e38b0726b64749dca04b343d674c9522efddf198ea936956",
    "results/hek293/hek_ranks.csv": "715d313df76d53d362d34dbd72a7b3a9b227684babaff81ff8378d52a391c611",
    "src/143b/fig3_143b.R": "e37c56b107504228e171f28fd78ced9afe39733aae3778cd688630abc59d6872",
    "src/143b/rnaseq_lm_correlatehetgenexpression.R": "cc511654617935d914840b4267b24f1d59a88d6c5dc3193eef025a669dd1d76a",
    "src/143b/geneexpression_het_delta_boxplots_143b.R": "1460bc9bf287bc10bdab8933f0e842d335bc4d44f52553c260f5af21a55c4085",
    "src/143b/variant_calling.R": "0957b4e51f20299d8c57b74d034ca1f3e5547b369f78543af49c934260d9bd41",
    "src/hek293/process_seurat_hek.R": "8bf941289403205b6d26a6a11c99f44654fe6bdcca9f628eb9fb13bd9eab1cde",
    "src/hek293/rnaseq.R": "d981ec7a9e261286fbdce6c120157cc865756ac3ffc63aca924df49241861f20",
}


def require(ok, label):
    if not ok:
        raise ValueError("P144 verification failed for " + label)


def load(refs, sources):
    inputs = {}
    for remote, expected in PINS.items():
        name = Path(remote).name
        path = refs / name
        url = (PMC if remote == XML else GITHUB) + remote
        if path.exists():
            blob = path.read_bytes()
        else:
            with urllib.request.urlopen(url, timeout=90) as stream:
                blob = stream.read()
        require(hashlib.sha256(blob).hexdigest() == expected, name + " SHA-256")
        if not path.exists():
            with path.open("xb") as stream:
                stream.write(blob)
        inputs[name] = blob.decode("utf-8-sig")
        sources[name] = {"url": url, "sha256": expected}
    return inputs


def methods(inputs):
    root = ET.fromstring(inputs[XML])
    doi = root.findtext("./front/article-meta/article-id[@pub-id-type='doi']")
    require(doi == "10.1038/s41588-025-02374-0", "DOI")
    paragraphs = [" ".join("".join(p.itertext()).split()) for p in root.find("body").iter("p")]
    anchors = {
        51: ("mgatk v.0.7.0", "masked reference genome", "greater than 25 reads",
             "fewer than 250 reads", "greater than 5% mitochondrial gene expression"),
        52: ("Spearman correlation", "more than 50 cells", "Fisher Z", "linear regression model"),
        54: ("10% heteroplasmy increments", "at least 100 cells", "absolute delta"),
    }
    for n, phrases in anchors.items():
        require(all(p in paragraphs[n - 1] for p in phrases), f"body paragraph {n}")
    scripts = {
        "variant_calling.R": ("_counts_fw", "_counts_rev", "/ cov)"),
        "rnaseq_lm_correlatehetgenexpression.R": ("percent.mt < 5", "cov1227 >= 25", "cov1233 > 10"),
        "process_seurat_hek.R": ("percent.mt < 15", "cov1227 >= 25", "cov1227 < 250"),
        "fig3_143b.R": ("het > 0.05", "sum(nonzero_cells) > 50", "atanh("),
        "geneexpression_het_delta_boxplots_143b.R": ("het > 0.05", "het >= bin_value", "het < bin_value"),
        "rnaseq.R": ("het > 0.05", "het >= bin_value", "het < bin_value"),
    }
    for name, phrases in scripts.items():
        require(all(p in inputs[name] for p in phrases), name + " analysis scope")
    return {"doi": doi, "paragraphs": list(anchors), "source_commit": COMMIT,
            "script_differences": [
                "Scripts admit depth 25, use strict feature bounds and mitochondrial percentages below 5 (143B) or 15 (HEK293).",
                "Rank and threshold scripts restrict heteroplasmy to >0.05 and assign threshold equality to the upper group.",
                "The 143B adjusted model requires coverage above 10 at all four sites."
            ]}


def depths(text):
    fields = ("rows", "depth_0", "depth_1_24", "depth_25", "depth_26_249", "depth_250", "depth_over_250")
    expected = {
        "BErep1": [11934, 213, 2663, 120, 8763, 0, 175],
        "BErep2": [9850, 168, 2055, 94, 7394, 1, 138],
        "WT": [11052, 119, 2245, 108, 8543, 0, 37],
    }
    counts = {lib: [0] * len(fields) for lib in expected}
    seen = set()
    rows = csv.reader(io.StringIO(text))
    require(next(rows) == ["cell", "af1227", "cov1227", "lib"], "depth columns")
    for cell, af, cov, lib in rows:
        require(lib in counts and cell and (lib, cell) not in seen, "library and cell identity")
        seen.add((lib, cell))
        a, c = float(af), int(cov)
        require(0 <= a <= 1 and c >= 0 and (c or a == 0), "frequency and depth range")
        # A rounded fraction can establish compatibility only. No counts are imputed.
        require(abs(a*c - round(a*c)) <= c*0.00005 + 1e-9, "four-decimal compatibility")
        index = 1 if c == 0 else 2 if c < 25 else 3 if c == 25 else 4 if c < 250 else 5 if c == 250 else 6
        counts[lib][0] += 1
        counts[lib][index] += 1
    require(len(seen) == 32836 and counts == expected, "published depth distribution")
    return {"rows": len(seen), "integer_compatible_at_four_decimals": len(seen),
            "by_library": {k: dict(zip(fields, v)) for k, v in counts.items()},
            "scope": "Depth only. No feature or mitochondrial expression QC fields in this table."}


def ranks(text, column, expected_size, expected_mt):
    rows = csv.reader(io.StringIO(text))
    require(next(rows)[:3] == [column, "gene", "z"], column + " headers")
    last = math.inf
    genes = set()
    mt = None
    max_error = 0.0
    for raw, gene, z, *_ in rows:
        rho = float(raw)
        require(gene and gene not in genes and -1 < rho < 1 and rho <= last, column + " descending ranks")
        genes.add(gene)
        last = rho
        error = abs(math.atanh(rho) - float(z))
        require(error < 2e-15, column + " Fisher transform")
        max_error = max(max_error, error)
        if gene == "MT-CO1":
            mt = rho
    require(len(genes) == expected_size and mt == expected_mt, column + " gene count and MT-CO1")
    return {"genes": len(genes), "MT-CO1_rho": mt, "max_abs_fisher_error": max_error}


def check(refs: Path):
    """Return checked source identities and aggregate evidence. Never export cell rows."""
    refs.mkdir(parents=True, exist_ok=True)
    sources = {}
    inputs = load(refs, sources)
    article = methods(inputs)
    article["depth"] = depths(inputs["heteroplasmy_1227.csv"])
    article["ranks"] = {
        "BE1": ranks(inputs["be1_ranks.csv"], "BE1_ranks", 15660, -0.250900936212642),
        "BE2": ranks(inputs["be2_ranks.csv"], "BE2_ranks", 15280, -0.348726883849194),
        "HEK293": ranks(inputs["hek_ranks.csv"], "ranks", 16566, -0.306077291941437),
    }
    article["scope"] = "Published summary consistency only. No expression matrix or fitted regression replay."
    return sources, article
