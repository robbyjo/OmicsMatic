#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare independent numeric inputs for parallelDist checks on P054 and P156."""
import argparse
import collections
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import tarfile
import urllib.request

SOURCES = {
    "ordination_FL18S.R": [
        "https://raw.githubusercontent.com/tbnj/mfd_diversity_euk/37614826028efcf76a224201b45547eae055aa09/scripts/ordination_FL18S.R",
        "458c9127843786c4298dc4f55cbd24f9509670769dc45021a712bdda4df4550c"
    ],
    "ordination_FL16S.R": [
        "https://raw.githubusercontent.com/tbnj/mfd_diversity_bac/4d3a954a54c93f5a0b369cea943488b6ef4f90d6/scripts/ordination_FL16S.R",
        "6959e00600e64c1523a3ac060a2647ce4493565c0a196b9e4b3f8bd9ffabdb19"
    ],
    "pam.clustering.R": [
        "https://raw.githubusercontent.com/Krebslabrep/TF-chromatin/ae80dad27cba8bec44fcca1ef083f13d7dcd9ef6/scripts/functions/FootprintCharter_functions/pam.clustering.R",
        "67d36b616c6c7122887c655c63a99ad8373a807e1b0bfc4e44a6b357fe221746"
    ],
    "define.parameters.R": [
        "https://raw.githubusercontent.com/Krebslabrep/TF-chromatin/ae80dad27cba8bec44fcca1ef083f13d7dcd9ef6/scripts/functions/FootprintCharter_functions/define.parameters.R",
        "a194e4d1f600b1f0ae2d3ebb60f60ab112218d587658eb862012fb2cffe80355"
    ],
    "create.sliding.windows.R": [
        "https://raw.githubusercontent.com/Krebslabrep/TF-chromatin/ae80dad27cba8bec44fcca1ef083f13d7dcd9ef6/scripts/functions/FootprintCharter_functions/create.sliding.windows.R",
        "cae0ac18627a385406b31d41bce53d1619b7f90551344d21d26e63585f4f8490"
    ],
    "tables.tar.gz": [
        "https://zenodo.org/api/records/17162544/files/16S_18S_observational_tables.tar.gz/content",
        "253ef3b61133cbc4e0263da5b85d91ba03e19770a8a1ca69cb024536ce46d263"
    ],
    "metadata.xlsx": [
        "https://raw.githubusercontent.com/cmc-aau/mfd_metadata/b1b17d4b4e8e289c4380d878c8bf1516eb107791/analysis/releases/2025-04-14_mfd_db.xlsx",
        "02e1b31ca88fca4aad61911c9571d67a522fe908afa5f99858a0e9aa8c4a9d26"
    ],
    "richness_estimates_FL18S.R": [
        "https://raw.githubusercontent.com/tbnj/mfd_diversity_euk/37614826028efcf76a224201b45547eae055aa09/scripts/richness_estimates_FL18S.R",
        "884d7f85a9fb8874e9b3ba5f34d274ba46d83e7bf429f37faede2457d2789b15"
    ],
    "MFD_colors.R": [
        "https://raw.githubusercontent.com/tbnj/mfd_diversity_euk/37614826028efcf76a224201b45547eae055aa09/scripts/MFD_colors.R",
        "213db20fbc2d51a69084f5fea82f9491717729aa9358cfa2f94423b9b1a570c2"
    ]
}
GENUS = "2025-02-13_MFD_arcbac_genus_rarefaction_rel.csv"
COUNTS = "2025-04-16_MFD_18S_operon_OTU.csv"
MEMBERS = {
    GENUS: "8ccc4678a8af73c80c4d31ea8127095571038c067786906c29f6ed1a6ee20354",
    COUNTS: "cda07eaeff408fc4857a91e7698e64045280040dc8acbb77c3e40b858c53dcb7",
}


def require(test, message):
    if not test:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def skip(message):
    print("SKIP3. " + message, file=sys.stderr)
    sys.exit(3)


def obtain(name, cache):
    url, expected = SOURCES[name]
    path = cache / name
    if not path.exists():
        request = urllib.request.Request(url, headers={"User-Agent": "OmicsMatic-study-comparison"})
        try:
            with urllib.request.urlopen(request, timeout=180) as response, path.open("xb") as f:
                while block := response.read(1048576):
                    f.write(block)
        except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
            skip(f"Check access to {url}, discard any incomplete download and retry. {exc}")
    require(digest(path) == expected, f"Check SHA-256 of {name} in the cache")
    return path


def transfer(archive, out):
    # Only the two named numeric tables are read. Never unpack archive paths.
    found = set()
    with tarfile.open(archive, mode="r|gz") as tar:
        for member in tar:
            name = member.name.rsplit("/", 1)[-1]
            if name not in MEMBERS:
                continue
            require(name not in found and member.isfile(), f"Unexpected member {name}")
            with tar.extractfile(member) as f, (out / name).open("xb") as dest:
                while block := f.read(1048576):
                    dest.write(block)
            require(digest(out / name) == MEMBERS[name], f"Check content of {name}")
            found.add(name)
            if found == set(MEMBERS):
                break
    require(found == set(MEMBERS), "Incomplete public tables")


def write_rows(path, labels, data):
    with path.open("x", encoding="utf-8", newline="") as f:
        tsv = csv.writer(f, delimiter="\t", lineterminator="\n")
        tsv.writerow(["id", *(f"v{i+1}" for i in range(len(data[0])))])
        for label, values in zip(labels, data, strict=True):
            require(len(values) == len(data[0]), "Unexpected row width")
            tsv.writerow([label, *values])


def genus(out):
    # A deterministic spread over all sample columns keeps the reference check bounded.
    with (out / GENUS).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream)
        header = next(reader)
        require(header[-1] == "Genus" and len(header) == 10007, "Unexpected genus table")
        columns = [i for i, v in enumerate(header) if v.startswith("MFD")]
        require(len(columns) == 10001, "Unexpected sample labels")
        chosen = columns[::100]
        data = [[] for _ in chosen]
        for row in reader:
            require(len(row) == len(header), "Bad genus record")
            if row[-1] in ("", "Unclassified"):
                continue
            for values, i in zip(data, chosen):
                values.append(row[i])
    write_rows(out / "genus.tsv", [header[i] for i in chosen], data)
    return dict(samples=len(data), features=len(data[0]), sample_stride=100)


def community(out, workbook, openpyxl):
    with (out / COUNTS).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream)
        header = next(reader)
        require(len(header) == 458 and header[-7] == "Kingdom", "Unexpected count table")
        labels = header[1:-7]
        rows = [list(map(int, row[1:-7])) for row in reader]
    totals = dict(zip(labels, map(sum, zip(*rows, strict=True)), strict=True))
    depth = min(v for v in totals.values() if v > 6000)
    book = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
    try:
        sheet = book["variables"]
        sheet.reset_dimensions()  # published workbook reports an incorrect 1 x 1 used area
        records = sheet.iter_rows(min_col=2, max_col=10, values_only=True)
        expected = ("fieldsample_barcode", "mfd_sampletype", "mfd_areatype", "mfd_hab1")
        fields = (0, 6, 7, 8)
        names = next(records)
        require(tuple(names[i] for i in fields) == expected,
                "Metadata columns changed")
        groups = {}
        for record in records:
            sample, kind, area, habitat = (record[i] for i in fields)
            if sample not in totals or totals[sample] < depth or not (kind and area and habitat):
                continue
            require(sample not in groups, "Duplicate metadata")
            groups[sample] = (kind, area, habitat.replace("Sclerophyllous scrub", "Temperate heath and scrub"))
    finally:
        book.close()
    sizes = collections.Counter(groups.values())
    samples = [k for k, group in groups.items() if sizes[group] >= 9]
    kinds = ["Soil", "Sediment", "Water", "Other"]
    areas = ["Natural", "Subterranean", "Agriculture", "Urban"]
    samples.sort(key=lambda k: (kinds.index(groups[k][0]), areas.index(groups[k][1])))
    require(depth == 6235 and len(samples) == 363, f"Review sample selection, n={len(samples)}, depth={depth}")
    selected = [labels.index(k) for k in samples]
    rows = [row for row in rows if any(row[j] != 0 for j in selected)]
    data = [[row[j] for row in rows] for j in selected]
    write_rows(out / "counts.tsv", samples, data)
    return dict(samples=len(samples), features=len(rows), depth=depth, seed=123)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        import openpyxl
    except ImportError:
        skip("Install openpyxl into the verification environment or skip the study comparison.")
    args.cache.mkdir(exist_ok=True, parents=True)
    files = {name: obtain(name, args.cache) for name in SOURCES}
    out = args.out
    out.mkdir(parents=True)
    transfer(files["tables.tar.gz"], out)
    summary = dict(status="PASS", sources=SOURCES, members=MEMBERS, script_sha256=digest(Path(__file__)),
                   genus=genus(out), community=community(out, files["metadata.xlsx"], openpyxl),
                   tables={p.name: digest(p) for p in out.glob("*.tsv")})
    with (out / "study.json").open("x", encoding="utf-8", newline="\n") as f:
        json.dump(summary, f, indent=2)
        f.write("\n")
    print("PASS. Genus samples are a subset. The filtered community matrix is reconstructed.")
    print("P156 has script evidence only. The window comparison uses synthetic rows.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, csv.Error, tarfile.TarError) as exc:
        print(f"FAIL2. {exc}. Check the source files and use a fresh output directory.", file=sys.stderr)
        sys.exit(2)
