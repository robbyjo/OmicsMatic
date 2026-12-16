"""Extract observational LD rows from the released P035 and P072 supplementary workbooks."""
import argparse
import csv
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile


WORKBOOKS = {
    "P072": "5fab8e371bca73367f6cbfb850f310ae812639a4a618ffac6921d832871ea18b",
    "P035": "fd849f24da3744d8a57c40b16fb5afb6e1968d33a68544aa1c548c1509a6d765",
}
COLUMNS = ["paper","source_table","source_row","method","population","lead","query_pos","proxy",
           "chrom","pos","reported_alleles","reported_distance","reported_r2","correlated_alleles"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dump(path, fields, records):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=fields,delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


class Workbook:
    def __init__(self, path, paper):
        if sha(path) != WORKBOOKS[paper]:
            raise ValueError("Expected frozen "+paper+" workbook")
        self.zip = ZipFile(path)
        self.strings = ["".join(el.itertext()) for el in ET.fromstring(self.zip.read("xl/sharedStrings.xml"))]

    def rows(self, index):
        root = ET.fromstring(self.zip.read("xl/worksheets/sheet"+str(index)+".xml"))
        for row in root.iterfind(".//{*}row"):
            values = {}
            for cell in row.findall("{*}c"):
                ref = re.match("[A-Z]+",cell.get("r")).group()
                v = cell.findtext("{*}v")
                if v is not None:
                    values[ref] = self.strings[int(v)] if cell.get("t") == "s" else v
            if values:
                yield int(row.get("r")),values


def p072(book):
    lookup = defaultdict(set)
    for tab in (3,4):
        for _,r in book.rows(tab):
            if re.fullmatch(r"rs\d+",r.get("C","")):
                lookup[r["C"]].add((int(float(r["D"])),int(float(r["E"]))))
    out = []
    for line,r in book.rows(6):
        if r.get("B") not in ("EUR","EAS"):
            continue
        chrom,pos = int(float(r["H"])),int(float(r["I"]))
        offset = int(float(r["F"]))
        query_position = pos - offset
        if lookup[r["D"]] != {(chrom,query_position)}:
            raise ValueError("Proxy position, signed distance and independent lead table disagree")
        out.append(dict(zip(COLUMNS,["P072",6,line,r["A"],r["B"],r["D"],query_position,
                    r["E"],chrom,pos,r["K"],offset,r["G"],r.get("J","")])))
    if len(out) != 464:
        raise ValueError("Expected 464 author rows")
    return out


def p035(book, coordinate_lookup):
    coordinates = defaultdict(set)
    for index in range(26,38):
        for _,r in book.rows(index):
            if re.fullmatch(r"rs\d+",r.get("B","")):
                coordinates[r["B"]].add((int(float(r["C"])),int(float(r["D"]))))
    original = []
    for index in (47,48):
        for row,r in book.rows(index):
            if not re.fullmatch(r"rs\d+",r.get("F","")):
                continue
            chrom,pos = int(r["B"].removeprefix("chr")),int(r["C"])
            if r["E"] != ".":
                coordinates[r["E"]].add((chrom,pos))
            original.append((index-1,row,chrom,pos,r))
    known = json.loads(coordinate_lookup.read_bytes())
    for marker,entry in known.items():
        if not coordinates[marker]:
            coordinates[marker].update((int(v["seq_region_name"]),int(v["start"])) for v in entry["mappings"]
                                       if v.get("assembly_name") == "GRCh37" and re.fullmatch(r"\d+",v["seq_region_name"]))
    out=[]
    for table,row,chrom,pos,r in original:
        q = coordinates[r["F"]]
        matches_on_chromosome = {ap for ac,ap in q if ac==chrom}
        if len(matches_on_chromosome) > 1:
            raise ValueError("Conflicting lead coordinates in released data")
        qpos = next(iter(matches_on_chromosome), "")
        out.append(dict(zip(COLUMNS,["P035",table,row,r["A"],"EUR",r["F"],qpos,
                                     r["E"],chrom,pos,r["D"],"","",""])))
    if len(out) != 19631:
        raise ValueError("Expected 19,631 author annotation rows")
    return out


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--paper",choices=list(WORKBOOKS),required=True)
    p.add_argument("--workbook",type=Path,required=True)
    p.add_argument("--grch37-lookup",type=Path,help="P035 Ensembl GRCh37 JSON for leads missing an author coordinate")
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    book=Workbook(args.workbook,args.paper)
    rows=p072(book) if args.paper=="P072" else p035(book,args.grch37_lookup)
    dump(args.out,COLUMNS,rows)
