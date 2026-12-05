"""Audit P032 public proteomics file metadata and two aggregate SAINTexpress workbooks."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
from html.parser import HTMLParser
import io
import json
from pathlib import Path
import re
import sys
import tarfile
import time
from urllib.error import URLError
from urllib.parse import unquote
from urllib.request import Request, urlopen
from zipfile import ZipFile

from openpyxl import load_workbook

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "souporcell"))
from p032_sources import RangedArchive

PRIDE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2024/12/PXD056255/"
ZENODO = "https://zenodo.org/api/records/13924126"
JOURNAL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11754113.1/"
BIOC = "https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.17/bioc/src/contrib/"
RELEASES = {"MSstats": ("4.8.7", "72bd14fc0926852930bba35ae0c47613d2af870c33b123279cff012d3be51b97"),
            "artMS": ("1.18.0", "79917c85fd7dab02d01539f11b430ade25fa85ff4f71679fd94251c0061cd9c8")}
TABLES = {"zenodo": ("data_tables/S15_MED12_IP-MS_SAINT_results.xlsx",
                     "b7df87ea543fcdcd599dfa1cd500b6dada51eb30750b136e90cbf88c8f4d4ca4"),
          "journal": ("2023-10-17819C-s3/2023-10-17819C-S4_MED12_IP-MS_SAINT_results.xlsx",
                      "7bcea83727dca473a5acc61622c979881f249ff65c103c19e66d1a415060ab5c")}


def request(url, limit=None):
    for attempt in range(3):
        try:
            with urlopen(url, timeout=60) as response:
                return response.read() if limit is None else response.read(limit)
        except (URLError, TimeoutError) as error:
            if attempt == 2:
                source = url.full_url if isinstance(url, Request) else url
                raise OSError("Cannot read public release " + source) from error
            time.sleep(2**attempt)


def fetch(url):
    return request(url)


def length(url):
    with urlopen(Request(url, method="HEAD"), timeout=90) as response:
        return int(response.headers["Content-Length"])


class Directory(HTMLParser):
    def __init__(self):
        super().__init__()
        self.names = set()

    def handle_starttag(self, tag, attrs):
        href = unquote(dict(attrs).get("href", ""))
        if tag == "a" and href and not href.startswith(("?", "/")) and "/" not in href:
            self.names.add(href)


def pride():
    directory = Directory()
    directory.feed(fetch(PRIDE).decode())
    names = sorted(directory.names - {"checksum.txt"})
    groups = {}
    for name in names:
        if name.endswith(".raw"):
            kind = "raw"
        elif name.endswith(".pep.xml"):
            kind = "search"
        elif name.endswith((".sdrf.txt", ".sdrf.tsv")):
            kind = "design"
        elif name.endswith(".fas"):
            kind = "database"
        else:
            raise ValueError("Unexpected file in public deposit: " + name)
        groups.setdefault(kind, []).append(name)
    if {k:len(v) for k,v in groups.items()} != {"raw":12, "search":12, "design":2, "database":1}:
        raise ValueError("The public PRIDE inventory changed.")

    def header(name):
        selection = Request(PRIDE + name, headers={"Range":"bytes=0-24575"})
        text = request(selection, 24576).decode(errors="replace")
        match = re.search(r'<search_summary\b[^>]*>', text)
        if not match:
            raise ValueError("Missing search metadata in " + name)
        return [re.search(r'\b'+field+r'="([^"]+)"', match[0]).group(1) for field in ("search_engine", "search_engine_version")]

    with ThreadPoolExecutor(4) as pool:
        identifications = dict(zip(groups["search"], pool.map(header, groups["search"])))
    designs = {}
    for name in groups["design"]:
        rows = list(csv.DictReader(io.StringIO(fetch(PRIDE + name).decode()), delimiter="\t"))
        if {r["comment[data file]"] for r in rows} != set(groups["raw"]):
            raise ValueError("An SDRF differs from the complete RAW-file axis.")
        design = [(r["characteristics[phenotype]"],r["factor value[phenotype]"],r["characteristics[biological replicate]"]) for r in rows]
        designs[name] = {"rows":len(design), "distinct_state_bait_replicate":len(set(design)),
                         "runs_by_state_and_bait":dict(sorted(Counter(state+" / "+bait for state,bait,rep in design).items()))}
    checksum = fetch(PRIDE+"checksum.txt")
    return {"directory":PRIDE,"separate_administrative_checksum_sha256":hashlib.sha256(checksum).hexdigest(),"project":"https://www.ebi.ac.uk/pride/archive/projects/PXD056255",
            "file_count":len(names),"files_by_category":groups,"search_header_engine_version":identifications,"designs":designs}


def workbook(blob):
    formulas = load_workbook(io.BytesIO(blob), read_only=True, data_only=False)
    cached = load_workbook(io.BytesIO(blob), read_only=True, data_only=True)
    try:
        if len(formulas.worksheets) != 1:
            raise ValueError("Expected one SAINTexpress table.")
        raw_rows = iter(formulas.active.rows)
        cached_rows = iter(cached.active.rows)
        names = [cell.value for cell in next(raw_rows)]
        if names != [cell.value for cell in next(cached_rows)] or None in names or len(set(names)) != len(names):
            raise ValueError("Invalid column names.")
        records = []
        formula_counts = Counter()
        for raw, values in zip(raw_rows, cached_rows, strict=True):
            row = {}
            for key, item, value in zip(names, raw, values, strict=True):
                if item.data_type == "f":
                    formula_counts[(key, item.value, value.value)] += 1
                    row[key] = ("formula", item.value, value.data_type, value.value)
                else:
                    row[key] = item.value
            if any(value is not None for value in row.values()):
                records.append(row)
        counts = [{"column":key[0],"formula":key[1],"cached_value":key[2],"rows":n}
                  for key,n in sorted(formula_counts.items())]
        return formulas.active.title, names, records, counts
    finally:
        formulas.close()
        cached.close()


def compare_tables():
    record = json.loads(fetch(ZENODO))
    archive = next(e for e in record["files"] if e["key"]=="data_tables.zip")
    journal = JOURNAL+"41586_2024_8314_MOESM3_ESM.zip"
    sources = {"zenodo":(archive["links"]["self"],archive["size"]), "journal":(journal,length(journal))}
    tables, verified = {}, {}
    for key,(url,size) in sources.items():
        member, expected = TABLES[key]
        with ZipFile(RangedArchive(url,size)) as bundle:
            blob=bundle.read(member)
        actual=hashlib.sha256(blob).hexdigest()
        if actual!=expected:
            raise ValueError(key+" SAINTexpress workbook has changed.")
        sheet,columns,rows,formulas=workbook(blob)
        tables[key]=rows
        verified[key]={"archive":url,"member":member,"workbook_sha256":actual,"bytes":len(blob),
                       "sheet":sheet,"columns":columns,"data_rows":len(rows),"formula_cells":formulas}
    key=lambda r:(r["Bait"],r["Prey"])
    order={k:[key(row) for row in rows] for k,rows in tables.items()}
    if any(len(k)!=len(set(k)) for k in order.values()):
        raise ValueError("Bait and Prey no longer uniquely identify each row.")
    by={kind:{key(r):r for r in rows} for kind,rows in tables.items()}
    shared=[k for k in verified["zenodo"]["columns"] if k in verified["journal"]["columns"]]
    keys=set(by["zenodo"]) & set(by["journal"])
    mismatch={col:sum(by["zenodo"][k][col]!=by["journal"][k][col] for k in keys) for col in shared}
    condition=Counter((r["Bait"],r["Condition"]) for r in tables["journal"])
    return {"sources":verified, "zenodo_archive_md5":archive["checksum"], "key_columns":["Bait","Prey"],
            "ordered_keys_identical":order["journal"]==order["zenodo"], "shared_keys":len(keys),
            "journal_only_keys":len(by["journal"].keys()-keys),"zenodo_only_keys":len(by["zenodo"].keys()-keys),
            "compared_cells":len(keys)*len(shared),"disagreements_by_column":mismatch,
            "journal_only_columns":[k for k in verified["journal"]["columns"] if k not in shared],
            "journal_condition_by_bait":[{"bait":k[0],"condition":k[1],"rows":v} for k,v in sorted(condition.items())]}


def releases():
    result={}
    for name,(version,expected) in RELEASES.items():
        url=BIOC+name+"_"+version+".tar.gz"
        original=fetch(url)
        sha=hashlib.sha256(original).hexdigest()
        if sha!=expected:
            raise ValueError("Unexpected "+name+" release SHA-256.")
        with tarfile.open(fileobj=io.BytesIO(original)) as src:
            description=src.extractfile(name+"/DESCRIPTION").read().decode()
            fields={k:re.search("^"+k+r": (.+)$",description,re.M).group(1) for k in ("Version","License")}
            if fields["Version"]!=version:
                raise ValueError("Release DESCRIPTION disagrees with archive name.")
        result[name]=dict(fields,bytes=len(original),sha256=sha,source=url)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    response={"article":"https://doi.org/10.1038/s41586-024-08314-y","pride":pride(),
              "aggregate_saint_sources":compare_tables(),"release_archives":releases()}
    with args.out.open("x",encoding="utf8") as handle:
        handle.write(json.dumps(response,indent=2)+"\n")


if __name__=="__main__":
    main()
