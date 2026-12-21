# SPDX-License-Identifier: GPL-3.0-or-later
"""Independently check both numerical screens against the released P054 summary table."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree as ET


SOURCES = {
    "mags_shallow_all.tsv": {
        "source": "https://zenodo.org/records/17162544/files/Nitrifiers.tar.gz?download=1",
        "archive_md5": "9b65d9984cb41a929613758919ed2fcf",
        "archive_bytes": 227609509,
        "member": "./Nitrifiers/data/mags_shallow_all.tsv",
        "sha256": "99b033b0682f2f789439603cfcfa04bf47405802637189a192a65320c89a7a60",
        "bytes": 5438660
    },
    "P054.xml": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12823411.1/PMC12823411.1.xml",
        "bytes": 388425,
        "sha256": "273bc543d947cea576060534baa5705c21d8c7b193d0f44cd555f68f938257a5"
    }
}

def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(p):
    with p.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def calculate(r):
    group = r["gtdb_classification"].split(";")[0].removeprefix("d__")
    bacterial = group == "Bacteria"
    require(group in ("Archaea", "Bacteria"), "Unexpected domain")
    unique = int(r["bakta_tRNA_uniq" if bacterial else "uniq_trna_arc"])
    named = "bakta" if bacterial else "barrnap"
    markers = ["5S", "16S", "23S"]
    absent = {k: [m for m in markers if int(r[k+"_"+m]) == 0] for k in ["bakta", "barrnap"]}
    missing = [m for m in markers if all(m in sub for sub in absent.values())]
    complete = Decimal(r["Completeness_CheckM2"])
    contamination = Decimal(r["Contamination_CheckM2"])

    def screen(missing_types):
        if complete < 50 or contamination >= 10:
            return "BELOW"
        if missing_types or unique < 18 or complete <= 90 or contamination >= 5:
            return "MQ"
        return "HQ"

    first, second = screen(absent[named]), screen(missing)
    reported = r["MAG_status"]
    split = not missing and all(absent.values())
    return dict(bin=r["bin"], domain=group, reported=reported, completeness=str(complete),
                contamination=str(contamination), unique_count=str(unique),
                noncanonical_unique=str(unique > 20).lower(), named_source=named,
                missing_named=",".join(absent[named]), missing_union=",".join(missing),
                split_evidence=str(split).lower(), named_screen=first, union_screen=second,
                named_match=str(first == reported).lower(), union_match=str(second == reported).lower())


def compare(source, dest):
    totals = {}
    seen = set()
    counts = Counter()
    for r, observed in zip(rows(source), rows(dest/"screens.tsv"), strict=True):
        expected = calculate(r)
        key = r["bin"]
        require(key not in seen and expected == observed, f"Check every result field for {key}")
        seen.add(key)
        group = expected["domain"]
        c = totals.setdefault(group, Counter())
        c["rows"] += 1
        for k in ("reported", "named", "union"):
            c[k+"_hq"] += expected[k if k == "reported" else k+"_screen"] == "HQ"
        for k in ("named", "union"):
            c[k+"_differences"] += expected[k+"_match"] == "false"
        c["unique_over_20"] += expected["noncanonical_unique"] == "true"
        c["split_evidence"] += expected["split_evidence"] == "true"
        if group == "Bacteria":
            for k in ["bakta_tRNA_all", "bakta_5S", "bakta_16S", "bakta_23S"]:
                counts[k] += int(r[k])
        if expected["named_match"] == "false" and expected["split_evidence"] == "true":
            counts["split_among_differences"] += 1
    require(len(seen) == 19253, "Unexpected number of published observations")
    require(counts == dict(bakta_tRNA_all=587944, bakta_5S=8133, bakta_16S=2691,
                           bakta_23S=2168, split_among_differences=2), "Check published RNA totals")
    summary = list(rows(dest/"summary.tsv"))
    require(len(summary) == len(totals) == 2 and {r["domain"] for r in summary} == set(totals),
            "Check group membership")
    for record in summary:
        group = record.pop("domain")
        require({k: int(v) for k, v in record.items()} == dict(totals[group]), "Check summary for "+group)
    expected = {"Bacteria": [18079, 593, 547, 593, 46, 0, 2765, 5],
                "Archaea": [1174, 96, 96, 96, 0, 0, 283, 1]}
    for group, values in expected.items():
        require([totals[group][f] for f in ("rows", "reported_hq", "named_hq", "union_hq", "named_differences",
                                           "union_differences", "unique_over_20", "split_evidence")] == values,
                "Check totals for "+group)
    return dict(rows=len(seen), decisions=2*len(seen), summary=totals, counts=counts,
                screens_sha256=sha(dest/"screens.tsv"))


def verify(args):
    for p in [args.java, args.jar, *(args.refs/k for k in SOURCES)]:
        if not p.is_file():
            raise FileNotFoundError(2, "Missing input", str(p))
    for k, v in SOURCES.items():
        p = args.refs/k
        require(p.stat().st_size == v["bytes"] and sha(p) == v["sha256"], f"Restore {k}")
    paragraphs = ["".join(p.itertext()) for p in ET.parse(args.refs/"P054.xml").findall("./body//p")]
    method, = [i for i, text in enumerate(paragraphs) if "Bakta" in text]
    require(all(s in paragraphs[method] for s in ["1.8.1", "5.0", "full", "barrnap", "CheckM2"])
            and "MIMAG" in paragraphs[method], "Check P054 Methods")
    args.work.mkdir(parents=True)
    dest = args.work/"screen"
    source = args.refs/"mags_shallow_all.tsv"
    jar = sha(args.jar)
    cmd = [args.java, "-jar", args.jar, "checkm2", "p054-quality", "--input", source, "--out", dest]
    result = subprocess.run(cmd, cwd=args.work, capture_output=True, text=True)
    require(result.returncode == 0, "Check the JAR and study input. "+result.stderr[-400:])
    require("sensitivity" in (dest/"WARNINGS.md").read_text(encoding="utf-8"), "Check study warnings")
    study = compare(source, dest)
    require(sha(args.jar) == jar and sha(source) == SOURCES[source.name]["sha256"], "Inputs changed")
    table = args.work/"P054-comparison.tsv"
    table.write_bytes((dest/"summary.tsv").read_bytes())
    report = dict(jar_sha256=jar, study_sha256=sha(Path(__file__)), methods_paragraph=method+1,
                  P054=study, tables={table.name: sha(table)})
    (args.work/"study.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print("WARNING. Review 46 discrepancies and 3,048 counts above 20. The combined screen is exploratory.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "work", "refs"):
        parser.add_argument("--"+option, type=lambda p: Path(p).resolve(), required=True)
    try:
        verify(parser.parse_args())
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore {exc.filename} before retrying.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}. Check the table and use a fresh work directory.", file=sys.stderr)
        sys.exit(2)
