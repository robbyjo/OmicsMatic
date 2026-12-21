#!/usr/bin/env python3
"""Compare exact identifier pairs in the Spyrrow, CellChat, iTALK and CellPhoneDB releases."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
from urllib.error import URLError
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from spyrrow_reference import BASE, DATABASE, REVISION, SHA256, read_pairs, tsv

ITALK = "6d9b3907f00004fcac9514d2726ad68d524a952b"
CPDB = "05d95adc6ebb3546f302c8ec422d1b86594cd8df"
CPDB_URL = f"https://raw.githubusercontent.com/ventolab/cellphonedb-data/{CPDB}/data/"
CELLCHAT = "CellChatDB.human_unique.pickle"
CELLCHAT_CSV = "CellChatDB.human_orgininal.csv"
SOURCES = {
    DATABASE: (BASE + DATABASE, SHA256),
    CELLCHAT: (BASE + CELLCHAT, "8ea347fd679dd7aa6ce0279c41ce61d8b018e135d3fc143ab46ddabadb4e97c7"),
    CELLCHAT_CSV: (BASE + CELLCHAT_CSV, "88fd4582a908faae7a0c66e391d7530a1d2d25f9b6f8c0c05adf4d041e85a8af"),
    "LR_database.rda": (f"https://raw.githubusercontent.com/Coolgenome/iTALK/{ITALK}/data/LR_database.rda",
                        "ab41438722409d37fd697a48fcf75c9e5711df756f77f1c36eadd81087b86a1e"),
    "complex_input.csv": (CPDB_URL + "complex_input.csv", "8f6585073d7c49fe2dfd3c2fc028fc028b7f1e7f5c336342b5563d2b0e0c6c16"),
    "gene_input.csv": (CPDB_URL + "gene_input.csv", "090685d914a9f722955ca9140acebca789587b11e3995ef3ac160c181cf18c1a"),
    "interaction_input.csv": (CPDB_URL + "interaction_input.csv", "8e5fdcd3e08e3b1690457fda6b06c088f100674cabde7ff62711d9d09a239956"),
    "protein_input.csv": (CPDB_URL + "protein_input.csv", "031a05672f105bda97aab1fc5facf0d79ee6849e4ddd01c065d0b5d12c9fb929"),
}


def csv_rows(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def cellphonedb(data):
    symbols = defaultdict(set)
    flags = {}
    for row in csv_rows(data["gene_input.csv"]):
        if row["hgnc_symbol"]:
            symbols[row["uniprot"]].add(row["hgnc_symbol"])
    for row in csv_rows(data["protein_input.csv"]):
        flags[row["uniprot"]] = row["receptor"] == "True"
    for row in csv_rows(data["complex_input.csv"]):
        name = row["complex_name"]
        symbols[name].add(name)
        flags[name] = row["receptor"] == "True"
    direct, directed = set(), set()
    interactions = csv_rows(data["interaction_input.csv"])
    for row in interactions:
        a, b = row["partner_a"], row["partner_b"]
        for left in symbols[a]:
            for right in symbols[b]:
                direct.add((left, right))
                if flags.get(a) is False and flags.get(b) is True:
                    directed.add((left, right))
                elif flags.get(b) is False and flags.get(a) is True:
                    directed.add((right, left))
    return direct, directed, len(interactions)


def italk_table(data, rscript, stage):
    rda = stage / "LR_database.rda"
    rda.write_bytes(data)
    r = """x <- new.env()
    load(commandArgs(TRUE)[1], envir=x)
    cols <- c("Pair.Name", "Ligand.ApprovedSymbol", "Ligand.Name",
              "Receptor.ApprovedSymbol", "Receptor.Name", "Classification")
    stopifnot(identical(names(x$database), cols))
    stopifnot(!any(as.matrix(x$database) == "NA", na.rm=TRUE))
    write.table(x$database, commandArgs(TRUE)[2], sep="\\t", row.names=FALSE,
                quote=TRUE, qmethod="double", na="NA", fileEncoding="UTF-8")
    """
    # On Windows, a multiline Rscript -e argument may stop after the first line
    # and return success. Pass a script and a file path so every row is checked.
    script, table = stage / "export.R", stage / "database.tsv"
    script.write_text(r, encoding="utf-8")
    subprocess.run([rscript, "--vanilla", str(script), str(rda), str(table)],
                   check=True, capture_output=True)
    if not table.is_file():
        raise ValueError("R produced no iTALK table. Check Rscript and retry with the pinned database.")
    with table.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if len(rows) != 2649 or any(None in row or None in row.values() for row in rows):
        raise ValueError("Incomplete iTALK export. Restore the pinned database and check Rscript.")
    return rows


def write_italk(rows, target):
    with target.open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def italk_pairs(rows):
    classes = defaultdict(set)
    for row in rows:
        classes[(row["Ligand.ApprovedSymbol"], row["Receptor.ApprovedSymbol"])].add(row["Classification"])
    return classes, len(rows)


def audit(data, stage, rscript):
    combined = read_pairs(data[DATABASE], SHA256, 4028)
    cellchat = set(read_pairs(data[CELLCHAT], SOURCES[CELLCHAT][1], 1978))
    raw = {(r["ligand"], r["receptor"]) for r in csv_rows(data[CELLCHAT_CSV])}
    italk_rows = italk_table(data["LR_database.rda"], rscript, stage)
    italk, italk_count = italk_pairs(italk_rows)
    cpdb, directed, cpdb_count = cellphonedb(data)
    counts = Counter(combined)
    public = stage / "products"
    public.mkdir()
    write_italk(italk_rows, public / "italk.tsv")
    (public / "interactions.tsv").write_bytes(tsv(combined))
    flags = ["cellchat_unique", "cellchat_csv", "italk", "cpdb_a_b", "cpdb_b_a", "cpdb_ligand_receptor"]
    matches = Counter()
    union = set()
    with (public / "membership.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["source_row", "ligand", "receptor", "italk_classes", *flags])
        for i, pair in enumerate(combined, 1):
            evidence = [pair in cellchat, pair in raw, pair in italk, pair in cpdb, pair[::-1] in cpdb, pair in directed]
            writer.writerow([i, *pair, "|".join(sorted(italk.get(pair, ()))), *map(int, evidence)])
            if any(evidence):
                union.add(pair)
        for label, resource in zip(flags, [cellchat, raw, italk.keys(), cpdb, {(b,a) for a,b in cpdb}, directed]):
            matches[label] = len(counts.keys() & resource)
    def info(pair):
        return {"ligand": pair[0], "receptor": pair[1]}
    report = dict(
        upstream_revision=REVISION, source_rows=len(combined), unique_pairs=len(counts),
        duplicate_rows=[dict(**info(pair), occurrences=n) for pair,n in counts.items() if n>1],
        distinct_ligands=len({l for l,_ in combined}), distinct_receptors=len({r for _,r in combined}),
        inputs={n:dict(url=u,bytes=len(data[n]),sha256=h) for n,(u,h) in SOURCES.items()},
        cellchat_paired_pickle=len(cellchat), cellchat_input_csv_distinct_pairs=len(raw),
        cellchat_pickle_pairs_absent_from_combined=[info(p) for p in sorted(cellchat - counts.keys())],
        italk_rows=italk_count, italk_distinct_pairs=len(italk), cellphonedb_interactions=cpdb_count,
        exact_matches_among_unique_spyrrow_pairs=dict(matches), matched_any=len(union),
        no_exact_match=len(counts)-len(union),
        interpretation="Counts describe overlapping identifier pairs and do not establish which database supplied a row. CellPhoneDB 2.0.0 accessions use the HGNC symbols in gene_input.csv, retaining literal complex names. Both partner orientations are reported. The directed subset requires exactly one receptor flag. Aliases and complex subunits were not expanded.",
        output_sha256={name:hashlib.sha256((public/name).read_bytes()).hexdigest() for name in ["interactions.tsv","membership.tsv"]})
    (public / "sources.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    return public


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--italk-only", action="store_true", help="Export all six fields of the original iTALK human reference only")
    p.add_argument("--inputs", type=Path, help="Directory of the eight pinned source files; omit to download")
    p.add_argument("--rscript", default="Rscript", help="R executable for the pinned iTALK data file")
    p.add_argument("--out", required=True, type=Path, help="New output directory")
    args = p.parse_args()
    if args.out.exists():
        p.error("Choose a new output directory")
    try:
        data = {}
        names = ["LR_database.rda"] if args.italk_only else list(SOURCES)
        for name in names:
            url, digest = SOURCES[name]
            if args.inputs:
                value = (args.inputs / name).read_bytes()
            else:
                with urlopen(url, timeout=60) as source:
                    value = source.read(1_000_000)
            if hashlib.sha256(value).hexdigest() != digest:
                raise ValueError(f"{name} SHA-256 mismatch. Restore the pinned source.")
            data[name] = value
        with TemporaryDirectory(dir=args.out.absolute().parent) as temp:
            if args.italk_only:
                products = Path(temp) / "products"
                products.mkdir()
                rows = italk_table(data["LR_database.rda"], args.rscript, Path(temp))
                write_italk(rows, products / "italk.tsv")
            else:
                products = audit(data, Path(temp), args.rscript)
            args.out.mkdir()
            published = []
            try:
                for entry in list(products.iterdir()):
                    published.append(entry.rename(args.out / entry.name))
            except OSError:
                for target in published:
                    target.unlink()
                args.out.rmdir()
                raise
        return 0
    except (FileNotFoundError, URLError) as ex:
        print(f"SKIP3. {ex}. Restore the listed inputs or supply --rscript.", file=sys.stderr)
        return 3
    except (ValueError, OSError, subprocess.CalledProcessError) as ex:
        print(f"FAIL2. {ex}. Verify the source release and select a new output directory.", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
