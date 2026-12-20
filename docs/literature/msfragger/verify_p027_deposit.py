#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the two P027 protein workbooks and audit the P027/P133 PRIDE deposits.

Python 3.11+, standard library. Only public data are read. No SDK or search
engine is invoked. RAW verification covers the first 128 bytes and size only.
"""
import argparse
import csv
import hashlib
import io
import json
import re
import sys
import time
import urllib.error
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


API = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/"
FTP = "https://ftp.pride.ebi.ac.uk/pride/data/archive/"
SUPPLEMENT = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12779559.1/41586_2025_9853_MOESM6_ESM.xlsx"
SUPPLEMENT_SHA = "fec1f887fe600cdd1a7d664214865c66eac323ee1bebb7e56f4e8810806a9f98"
WORKBOOK = "3xHA-CAAP1_IP-MS.xlsx"
DEPOSIT_SHA = "c8bcf5064a5a817b80d3f065b83655698a5ea0e2c373b9d132df97cdbf9381a2"
# Canonical listing digests exclude mutable download statistics.
PROJECTS = {
    "P027": ("PXD068578", "2025/09", 4,
             "04fa4e7a694ea6477a6ccbdc881634db57a1db3d79d58c4f7bb20d032e36afa6",
             "2b2e12a1da9d1d36bde332d64bb918014046566f88e781decee4e870a4572316"),
    "P133": ("PXD066297", "2025/08", 9,
             "30b08250973764d2bd90fc000ad8ec26e90825cb61d5560319aae452b1e368ee",
             "728058755d8499c5a35d40a68b59434063cd43ee89c5a6647b57ad40f44ec61a"),
}
RAW_PREFIX = {
    "3HA_CAAP1.raw": "3f4dae8aa8ce3930f4ab30dc6118dbbfd054a02a9cd465ce9cbebc8fed10a5c8",
    "Control.raw": "fe4420b0abeb5ebbdc62aed9626ed9f629862599189bb7ec19d4edcb8204ddd5",
    "P20230726-07.raw": "b5b11a7e5c22e278b486cc39ba90d155d7dc55d964eb40bb1431dca675b9b79f",
    "P20230726-08.raw": "a371bcddd543e1d372c673602029d32dceeccf7d64a9190b4d8bca17ed4e2968",
    "P20230726-09.raw": "23edc72fb7ff0496748d6ae19de1a1ae504ac89ad8b8d52a521a7402f9cfd757",
    "P20230726-10.raw": "b56bcc1fb42a9999948da6f288b5b8155f9ce054659d6b52a2b61989142766f4",
    "P20230726-11.raw": "4b0df6fd5811d81280e8e0c76047de453022ade90321bee15f8615a560b013b9",
    "P20230726-12.raw": "3ef234c6c166947b939e3c2886131697ff9c2eaa7ab50fe1e2d2e6d87510e7ad",
}
P133_FILES = {
    "2023-04-10-decoys-uniprot_hum_proteome.fasta":
        "237d5c0d23923b5ee8e57b1a2528d82f203be63f1b628b7d802bb1c8a1c50034",
    "combined_protein.tsv": "494c490166b3f0ef884a9214ea481f99f7a5d387b6dcb2e037ac6089ea93dfbe",
}


class Changed(Exception):
    """A public artifact differs from the pinned version."""


class Unavailable(Exception):
    """A required public artifact could not be obtained."""


def check(ok, message):
    if not ok:
        raise Changed(message)


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def fetch(url, size, prefix=False):
    headers = {"User-Agent": "OmicsMatic-public-proteomics-audit/1", "Accept-Encoding": "identity"}
    if prefix:
        headers["Range"] = "bytes=0-127"
    for attempt in range(3):
        target = url
        if attempt == 1 and url.startswith(FTP):
            target = url.replace("ftp.pride.ebi.ac.uk", "ftp.ebi.ac.uk")
        try:
            with urllib.request.urlopen(urllib.request.Request(target, headers=headers), timeout=45) as reply:
                if prefix:
                    check(reply.status == 206 and reply.headers.get("Content-Range") == f"bytes 0-127/{size}",
                          f"Unexpected RAW range or file size at {url}")
                else:
                    check(reply.status == 200, f"Unexpected response at {url}")
                blob = reply.read((128 if prefix else size) + 1)
                return blob, reply.headers.get("total_records")
        except (OSError, urllib.error.URLError) as exc:
            if attempt == 2:
                raise Unavailable(f"Could not retrieve {url}") from exc
            time.sleep(2 ** attempt)


def verified(url, size, digest, prefix=False):
    blob, _ = fetch(url, size, prefix)
    check(len(blob) == (128 if prefix else size) and sha(blob) == digest, f"Size or SHA-256 changed at {url}")
    if prefix:
        check(blob.startswith(b"\x01\xa1" + "Finnigan".encode("utf-16le")), "Unexpected Thermo RAW signature")
    return blob


def inventory(paper):
    accession, month, count, pin, design_sha = PROJECTS[paper]
    endpoint = API + accession + "/files?pageSize=100"
    blob, total = fetch(endpoint, 1_000_000)
    items = json.loads(blob)
    check(len(items) == count and (total is None or int(total) == count),
          f"Check the complete file inventory for {accession}")
    listing = sorted([v["fileName"], v["fileSizeBytes"], v["accession"], v["fileCategory"]["value"], v["checksum"]]
                     for v in items)
    check(sha(json.dumps(listing, separators=(",", ":")).encode()) == pin,
          f"File metadata changed for {accession}")
    base = FTP + month + "/" + accession + "/"
    for item in items:
        check(item["projectAccessions"] == [accession], "PRIDE project changed")
        location = (base + item["fileName"]).replace("https://", "ftp://")
        check(location in {x["value"] for x in item["publicFileLocations"]}, "PRIDE file location changed")
    design_name = accession + "_community_annotated.sdrf.tsv"
    pins = {design_name: design_sha, **({WORKBOOK: DEPOSIT_SHA} if paper == "P027" else P133_FILES)}

    def read(entry):
        name, size, file_id, category, _ = entry
        url = base + name
        raw = category == "RAW"
        digest = RAW_PREFIX[name] if raw else pins[name]
        content = verified(url, size, digest, raw)
        record = dict(name=name, accession=file_id, bytes=size, url=url, category=category)
        record["first_128_sha256" if raw else "sha256"] = digest
        if category == "FASTA":
            headers = sum(line.startswith(b">") for line in content.splitlines())
            check(headers == 0, "Reassess the P133 FASTA before any use")
            record.update(fasta_headers=headers, usable_for_search=False)
        return record, content

    with ThreadPoolExecutor(max_workers=3) as pool:
        pairs = list(pool.map(read, listing))
    files = [record for record, _ in pairs]
    content = {r["name"]: b for r, b in pairs}
    raw = {r["name"] for r in files if r["category"] == "RAW"}
    design = list(csv.DictReader(io.StringIO(content[design_name].decode("utf-8-sig")), delimiter="\t"))
    check(len(design) == len(raw) and {d["comment[data file]"] for d in design} == raw,
          f"SDRF and RAW filenames disagree for {accession}")
    annotations = {k: sorted({d[f"comment[{k}]"] for d in design})
                   for k in ("sdrf annotation tool", "instrument", "precursor mass tolerance", "fragment mass tolerance")}
    report = dict(accession=accession, api_url=endpoint, total_records=count, listing_sha256=pin, files=files,
                  raw_files=len(raw), raw_bytes=sum(r["bytes"] for r in files if r["category"] == "RAW"),
                  design=dict(rows=len(design), annotations=annotations, community_annotated=True),
                  spectrum_match_table_available=False)
    return report, content.get(WORKBOOK)


def workbook(blob, journal):
    # Both OOXML files are hashed before parsing. Missing text fields may be
    # implicit, so use cell coordinates even if a row contains fewer than 10 cells.
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        sheets = ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")
        expected = "CAAP1 IP-MS" if journal else "Sheet1"
        check([s.get("name") for s in sheets] == [expected], "Unexpected worksheet")
        strings = ["".join(v.itertext()) for v in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        rows = []
        for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}row"):
            values = [None] * 10
            seen = set()
            for cell in row.findall("{*}c"):
                ref = cell.get("r")
                if not re.fullmatch(r"[A-J][0-9]+", ref):
                    check(cell.find("{*}v") is None, "Unexpected populated column")
                    continue
                col = ord(ref[0]) - ord("A")
                check(col not in seen, "Duplicate cell")
                seen.add(col)
                value = cell.findtext("{*}v")
                values[col] = strings[int(value)] if cell.get("t") == "s" else value
            rows.append(tuple(values))
    header = ("Protein", "Protein ID", "Entry Name", "Gene", "Protein Length", "Organism", "Protein Existence",
              "Description", "Control", "3xHA-CAAP1" if journal else "CAAP1")
    if journal:
        rows.pop(0)
    check(rows.pop(0) == header, "Unexpected workbook header")
    proteins = {r[1]: r for r in rows}
    check(len(proteins) == len(rows) == 2041 and all(proteins), "Missing or duplicate protein accession")
    return proteins


def compare(deposit):
    archive = workbook(deposit, False)
    article = workbook(verified(SUPPLEMENT, 169303, SUPPLEMENT_SHA), True)
    check(archive.keys() == article.keys(), "Protein accession sets changed")
    cells = sum(x == y for k, row in archive.items() for x, y in zip(row, article[k], strict=True))
    check(cells == len(archive) * 10, "At least one protein field or count differs")
    control, caap1 = (sum(int(row[i]) for row in archive.values()) for i in (8, 9))
    return dict(proteins=len(archive), columns=10, matched_cells=cells, control_total=control, caap1_total=caap1,
                rows_in_same_position=sum(a == b for a, b in zip(archive, article, strict=True)),
                supplement_url=SUPPLEMENT, supplement_sha256=SUPPLEMENT_SHA, deposit_sha256=DEPOSIT_SHA)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path, help="New JSON report")
    args = parser.parse_args()
    if args.out.exists() or args.out.is_symlink() or not args.out.parent.is_dir():
        parser.error("FAIL2. Choose a new output file in an existing writable directory.")
    try:
        p027, deposit = inventory("P027")
        comparison = compare(deposit)
        p133, _ = inventory("P133")
        report = dict(status="PASS", verifier_sha256=sha(Path(__file__).read_bytes()),
                      projects={"P027": p027, "P133": p133}, comparison=comparison, licensed_search="SKIP3",
                      warnings=["RAW files were checked only by size and first 128 bytes.",
                                "Community SDRF annotations do not establish the original search configuration.",
                                "P133's file labeled FASTA contains no protein sequences.",
                                "No licensed search was executed and no PSMs were inferred from protein counts."])
        with args.out.open("x", encoding="utf-8") as dest:
            json.dump(report, dest, indent=2, allow_nan=False)
            dest.write("\n")
    except Unavailable as exc:
        print("SKIP3.", exc, "Check public access and retry later. No search was attempted.", file=sys.stderr)
        return 3
    except Changed as exc:
        print("FAIL2.", exc, "Inspect the source versions before retrying.", file=sys.stderr)
        return 2
    except (OSError, ValueError, IndexError, KeyError, TypeError, csv.Error, ET.ParseError, zipfile.BadZipFile):
        print("FAIL2. Check the metadata, file formats and output permissions.", file=sys.stderr)
        return 2
    print(f"PASS. P027 matched {comparison['matched_cells']:,} fields by accession. Both inventories verified.")
    print("SKIP3. Licensed searches remain skipped. No spectrum assignments are supplied. "
          "Do not use the P133 manifest as a sequence database.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
