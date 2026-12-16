"""Prepare a local, one-locus LocusZoom 1.4 SQLite database from identified public tracks."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import re
import sqlite3
import tempfile


def text(path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open(encoding="utf-8")


def build(db, args, chrom, start, end):
    db.executescript("""
        CREATE TABLE snp_pos (snp TEXT, chr INTEGER, pos INTEGER);
        CREATE TABLE refsnp_trans (rs_orig TEXT, rs_current TEXT);
        CREATE TABLE refFlat (geneName TEXT, name TEXT, chrom TEXT, strand TEXT, txStart INTEGER,
                              txEnd INTEGER, cdsStart INTEGER, cdsEnd INTEGER, exonCount INTEGER,
                              exonStarts TEXT, exonEnds TEXT);
        CREATE TABLE recomb_rate (chr INTEGER, pos INTEGER, recomb REAL, cm_pos REAL);
    """)
    mapped = {}
    with text(args.markers) as source:
        for row in csv.DictReader(source, delimiter="\t"):
            position = int(row["position"])
            if row["chromosome"].removeprefix("chr") != str(chrom) or not start <= position <= end:
                continue
            for marker in [row["marker"].lower(), row.get("rsid", "").lower()]:
                if marker and mapped.setdefault(marker, position) != position:
                    raise ValueError(f"Ambiguous coordinate for {marker}")
    if not mapped:
        raise ValueError("No supplied markers fall within the regional database")
    db.executemany("INSERT INTO snp_pos VALUES (?,?,?)", ((m, chrom, p) for m, p in mapped.items()))
    db.executemany("INSERT INTO refsnp_trans VALUES (?,?)", ((m, m) for m in mapped))
    with text(args.refflat) as source:
        genes = (r for r in csv.reader(source, delimiter="\t")
                 if r[2] == f"chr{chrom}" and int(r[5]) >= start and int(r[4]) <= end)
        db.executemany("INSERT INTO refFlat VALUES (?,?,?,?,?,?,?,?,?,?,?)", genes)
    if args.recomb:
        with text(args.recomb) as source:
            data = json.load(source)["data"]
        observations = zip(data["chromosome"], data["position"], data["recomb_rate"], data["pos_cm"], strict=True)
        db.executemany("INSERT INTO recomb_rate VALUES (?,?,?,?)",
                       (r for r in observations if str(r[0]) == str(chrom) and start <= r[1] <= end))
    db.execute("CREATE INDEX sx ON snp_pos(snp)")
    db.execute("CREATE INDEX rx ON refsnp_trans(rs_orig)")
    db.commit()
    if db.execute("PRAGMA integrity_check").fetchone() != ("ok",):
        raise ValueError("SQLite integrity check failed")


def main():
    import os
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--markers", type=Path, required=True, help="Tab-delimited marker, chromosome, position and optional rsid")
    p.add_argument("--refflat", type=Path, required=True, help="UCSC assembly-matched eleven-column refFlat")
    p.add_argument("--recomb", type=Path, help="Statgen LocusZoom public example recombination JSON")
    p.add_argument("--region", required=True, help="One autosomal interval, e.g. 1:436210-1436210")
    p.add_argument("--out", type=Path, required=True, help="New local SQLite file")
    args = p.parse_args()
    region = re.fullmatch(r"(?:chr)?([1-9]|1[0-9]|2[0-2]):([0-9]+)-([0-9]+)", args.region)
    if not region:
        p.error("Specify an autosomal interval")
    chrom, start, end = map(int, region.groups())
    if not 0 < start < end:
        p.error("Specify positive increasing positions")
    with tempfile.TemporaryDirectory(dir=args.out.parent) as temp:
        path = Path(temp) / "region.db"
        db = sqlite3.connect(path)
        try:
            build(db, args, chrom, start, end)
        finally:
            db.close()
        os.link(path, args.out)


if __name__ == "__main__":
    main()
