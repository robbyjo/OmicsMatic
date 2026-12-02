"""Write the HaploReg epigenome key from an archived v4.2 SNP detail page."""
import argparse
import csv
from pathlib import Path
import re

from lxml import html


def detail_rows(path):
    # The provider advertises UTF-8 and also emits individual Latin-1 nonbreaking spaces.
    text=path.read_bytes().decode("utf8","surrogateescape").replace("\udca0","\u00a0")
    text.encode("utf8",errors="strict")
    tree=html.fromstring(text)
    return [[" ".join(c.text_content().split()) for c in tr.xpath("./td|./th")] for tr in tree.xpath("//tr")]


def epigenomes(path):
    rows=[r for r in detail_rows(path) if r and re.fullmatch(r"E[0-9]{3}",r[0])]
    if len(rows)!=127 or len({r[0] for r in rows})!=127 or any(len(r)!=11 for r in rows):
        raise ValueError("Unexpected HaploReg v4.2 epigenome table")
    return rows


def write_key(detail,out):
    with out.open("x",encoding="utf8",newline="") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n",quoting=csv.QUOTE_NONE)
        writer.writerow(["epigenome_id","group","mnemonic","description"])
        for r in epigenomes(detail):writer.writerow(r[:4])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--detail",type=Path,required=True);parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args();write_key(args.detail,args.out)
