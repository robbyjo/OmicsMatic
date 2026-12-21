#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check ukb-loci on the published R047 Table S9 sentinels and source flags."""
import argparse
from collections import Counter
import csv
from decimal import Decimal, InvalidOperation, localcontext
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from typing import NamedTuple
from xml.etree import ElementTree as ET
import zipfile


BOOK = "41586_2025_9272_MOESM4_ESM.xlsx"
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/" + BOOK
SHA = "4f4378c1839bcde87b58fa3d1ebd95f60bdcfa36d8cb8de14fc58a33ae4892ad"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
GROUPS = ("AFR", "ASJ", "EAS", "NFE", "SAS")
COMMON = "trait chrom pos id"
FLAGS = COMMON + " gwas_novel ot_novel"
CLASSES = "gwas_only ot_only both neither"
CHROM = [str(x) for x in range(1, 23)] + ["X", "Y"]
MHC = (25_500_000, 34_000_000)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


class Hit(NamedTuple):
    trait: str
    chrom: str
    pos: int
    identifier: str
    p: Decimal
    gwas: int
    ot: int
    novel: int
    mhc: int
    start: int
    end: int

    def interval(self):
        if self.mhc:
            return MHC
        return max(0, self.pos - 500_000), self.pos + 500_000


def records(archive, shared, sheet):
    # Phenotype and ancestry columns differ between the two sheets.
    header = {}
    needed = {"MARKERNAME", "PHENOTYPE", "CHROMOSOME", "POSITION", "LOG10P", "HLA",
              "region_start", "region_end", "region_size", "region_index", "NOVEL",
              "GWAScatalog_NOVEL", "OpenTargets_NOVEL", *("LOG10P_" + k for k in GROUPS)}
    with archive.open(f"xl/worksheets/sheet{sheet}.xml") as stream:
        for _, row in ET.iterparse(stream, events=("end",)):
            if row.tag != NS + "row":
                continue
            index = int(row.attrib["r"])
            values = {}
            for cell in row.iter(NS + "c"):
                key = re.sub(r"\d+$", "", cell.attrib["r"])
                if index != 2 and key not in header:
                    continue
                value = cell.findtext(NS + "v")
                if value is not None:
                    values[key] = shared[int(value)] if cell.get("t") == "s" else value
            row.clear()
            if index == 2:
                header = {k: v for k, v in values.items() if v in needed}
                require(set(header.values()) == needed and len(header) == len(needed), "Check S9 headers")
            elif index > 2:
                yield index, {header[k]: v for k, v in values.items()}


def parse(archive, shared, sheet, report):
    hits, regions, traits = [], set(), set()
    ancestry, flags = Counter(), Counter()
    sheet_name = "S9a" if sheet == 1 else "S9b"
    with localcontext() as ctx:
        # S9 -log10(P) exceeds 25,000. Never pass through binary floating point.
        ctx.prec = 36
        cutoff = -Decimal("5e-8").log10()
        for index, row in records(archive, shared, sheet):
            label = f"{sheet_name}-{index}"
            trait, chrom, pos = row["PHENOTYPE"], row["CHROMOSOME"], int(row["POSITION"])
            score = Decimal(row["LOG10P"])
            require(score >= cutoff and chrom in CHROM and pos > 0, f"Invalid sentinel {label}")
            require(row["MARKERNAME"].startswith(f"{chrom}:{pos}:"), f"Marker mismatch at {label}")
            p = Decimal(10) ** (-score)
            ancestry_hits = {g for g in GROUPS if row.get("LOG10P_" + g) not in (None, "NA")
                             and Decimal(row["LOG10P_" + g]) >= cutoff}
            if not ancestry_hits:
                ancestry["meta_only"] += 1
            elif len(ancestry_hits) > 1:
                ancestry["multiple"] += 1
            elif "NFE" in ancestry_hits:
                ancestry["nfe_only"] += 1
            else:
                ancestry["one_non_nfe"] += 1
            novel, gwas, ot, mhc = (int(row[k]) for k in ("NOVEL", "GWAScatalog_NOVEL",
                                                        "OpenTargets_NOVEL", "HLA"))
            require({gwas, ot, novel, mhc} <= {0, 1} and novel == gwas * ot, f"Check flags at {label}")
            flags[("both", "gwas_only", "ot_only", "neither")[2 * gwas + ot]] += 1
            require(mhc == int(chrom == "6" and MHC[0] <= pos <= MHC[1]), f"Check HLA at {label}")
            lo, hi = int(row["region_start"]), int(row["region_end"])
            require(hi - lo == int(row["region_size"]) and 0 <= lo <= pos <= hi, f"Check bounds at {label}")
            hits.append(Hit(trait, chrom, pos, label, p, gwas, ot, novel, mhc, lo, hi))
            regions.add(row["region_index"])
            traits.add(trait)
    expected = (23_454, 68, 3_138) if sheet == 1 else (5_220, 228, 1_622)
    require(len(regions) == len(hits) and (len(hits), len(traits), flags["neither"]) == expected,
            f"Check {sheet_name} counts")
    report[sheet_name] = dict(rows=len(hits), traits=len(traits), ancestry=dict(ancestry), reported=dict(flags))
    return hits


def read_hits(data, report):
    require(len(data) == 11_545_637 and hashlib.sha256(data).hexdigest() == SHA,
            "Expected the pinned Table S9 workbook")
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        shared = ["".join(x.itertext()) for x in
                  ET.fromstring(archive.read("xl/sharedStrings.xml")).findall(NS + "si")]
        hits = parse(archive, shared, 1, report) + parse(archive, shared, 2, report)
    hits.sort(key=lambda v: (v.trait, CHROM.index(v.chrom), v.pos))
    counts, ancestry = Counter(), Counter()
    for sheet in ("S9a", "S9b"):
        counts.update(report[sheet]["reported"])
        ancestry.update(report[sheet]["ancestry"])
    require(ancestry == dict(meta_only=1934, multiple=180, nfe_only=26478, one_non_nfe=82),
            "Ancestry counts differ from the article")
    require(counts == dict(gwas_only=1143, ot_only=2339, both=20432, neither=4760),
            "Unexpected source flags")
    report.update(ancestry=dict(ancestry), summary=dict(counts), sentinels=len(hits))
    exact = zero = mhc = outside = 0
    exceptions = []
    previous = None
    for hit in hits:
        if previous and (previous.trait, previous.chrom) == (hit.trait, hit.chrom):
            require(previous.end < hit.start, f"Overlapping published regions near {hit.identifier}")
        previous = hit
        lo, hi = hit.interval()
        require(hit.start <= lo <= hi <= hit.end, f"Unexpectedly narrow region at {hit.identifier}")
        exact += (hit.start, hit.end) == (lo, hi)
        zero += hit.start == 0
        mhc += hit.mhc
        if hit.chrom == "6" and not hit.mhc and hit.start <= MHC[1] and hit.end >= MHC[0]:
            outside += 1
        if hit.mhc and (hit.start > hit.pos - 500_000 or hit.end < hit.pos + 500_000):
            exceptions.append(dict(id=hit.identifier, trait=hit.trait, pos=hit.pos,
                                   published_start=hit.start, published_end=hit.end))
    require((exact, zero, mhc, outside, len(exceptions)) == (3547, 191, 155, 9, 2),
            "Published sentinel boundary evidence changed")
    report["intervals"] = dict(exact=exact, published_wider=len(hits) - exact,
                               start_zero=zero, mhc_centers=mhc, outside_centers_overlapping_mhc=outside,
                               mhc_flank_exceptions=exceptions)
    report["scope"] = (
        "S9 releases sentinels only. Published intervals are disjoint within trait and chromosome. "
        "Each sentinel window lies within its published region, so replay must yield one locus per input. "
        "Two MHC sentinels have less than 500 kb to the published left boundary. "
        "This supports replacing their windows with the fixed block. Full candidate lists, historical "
        "EFO mappings and matching database records are unavailable in S9. The source flags test their "
        "combination only. No independent novelty claim is made.")
    return hits


def save_examples(folder, hits):
    folder.mkdir()
    with (folder / "meta.tsv").open("x", encoding="utf-8", newline="") as m, \
            (folder / "flags.tsv").open("x", encoding="utf-8", newline="") as f:
        meta = csv.writer(m, delimiter="\t", lineterminator="\n")
        flags = csv.writer(f, delimiter="\t", lineterminator="\n")
        meta.writerow((COMMON + " p").split())
        flags.writerow(FLAGS.split())
        for hit in hits:
            meta.writerow((*hit[:4], hit.p))
            flags.writerow((*hit[:4], hit.gwas, hit.ot))


def rows(path, header):
    require(path.is_file(), f"Missing result file {path.name}")
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        require(next(reader, None) == header.split(), f"Check {path.name} header")
        yield from reader


def compare(work, hits, report):
    # Check every cell, including P values too small to represent as binary64.
    expected = {h.identifier: h for h in hits}
    require(len(expected) == len(hits), "Duplicate example ID")
    for row in rows(work / "meta/loci.tsv", "trait chrom start end pos id p variants mhc"):
        require(len(row) == 9 and row[5] in expected, "Unexpected or repeated sentinel")
        h = expected.pop(row[5])
        actual = (row[0], row[1], int(row[2]), int(row[3]), int(row[4]), Decimal(row[6]), row[7], int(row[8]))
        require(actual == (h.trait, h.chrom, *h.interval(), h.pos, h.p, "1", h.mhc),
                f"Sentinel replay disagrees at {h.identifier}")
    require(not expected, f"Missing {len(expected)} sentinel results")
    calls = rows(work / "reported/reported.tsv", FLAGS + " novel")
    for row, h in zip(calls, hits, strict=True):
        require(row == list(map(str, (*h[:4], h.gwas, h.ot, h.novel))),
                f"Published flag replay disagrees at {h.identifier}")
    totals = list(rows(work / "reported/summary.tsv", CLASSES))
    require(totals == [[str(report["summary"][key]) for key in CLASSES.split()]],
            "Reported summary does not match both sheets")
    report["checked_loci"] = report["checked_flags"] = len(hits)


def run(args):
    for dest in (args.out, args.examples):
        if dest is not None:
            require(not dest.exists() and not dest.is_symlink(), "Choose a new output path")
    jar, java = args.jar.resolve(strict=True), args.java.resolve(strict=True)
    source = args.refs / BOOK
    report = dict(study="R047", source=dict(url=URL, bytes=source.stat().st_size, sha256=SHA),
                  jar_sha256=digest(jar))
    hits = read_hits(source.read_bytes(), report)
    with TemporaryDirectory(prefix="r047-s9-") as temp:
        work = Path(temp)
        inputs = work / "examples"
        save_examples(inputs, hits)
        for mode, name in (("meta", "meta.tsv"), ("reported", "flags.tsv")):
            path = inputs / name
            before = digest(path)
            proc = subprocess.run([java, "-jar", jar, "ukb-loci", mode, "--input", path,
                                   "--out", work / mode, "--no-config", "--no-log"],
                                  cwd=work, capture_output=True, stdin=subprocess.DEVNULL, timeout=360)
            if proc.returncode == 3:
                raise FileNotFoundError(f"ukb-loci {mode} reported missing prerequisites")
            require(proc.returncode == 0, f"ukb-loci {mode} failed. {proc.stderr[-400:].decode(errors='replace')}")
            require(before == digest(path), f"Input changed during {mode} replay")
        compare(work, hits, report)
    require(digest(jar) == report["jar_sha256"] and digest(source) == SHA,
            "Input changed during study comparison")
    if args.examples is not None:
        save_examples(args.examples, hits)
    report["status"] = "PASS"
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print("PASS. Replayed 28,674 published sentinels and paired flags, including 4,760 marked novel.")
    print("WARNING. " + report["scope"], file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "refs", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--examples", type=Path, help="New directory for the normalized S9 inputs")
    try:
        run(parser.parse_args())
    except FileNotFoundError as exc:
        print("SKIP3. Verify Java, the JAR, output parent and the pinned S9 workbook.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, IndexError, InvalidOperation, csv.Error,
            ET.ParseError, zipfile.BadZipFile, subprocess.SubprocessError) as exc:
        print("FAIL2. Check S9 edition, CLI results and fresh output paths.", exc, file=sys.stderr)
        sys.exit(2)
