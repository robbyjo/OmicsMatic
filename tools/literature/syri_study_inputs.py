"""Recover the two chromosome 19 comparisons and the authors' inversion table."""
import argparse
from decimal import Decimal
import gzip
import hashlib
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile

GRAPES = (("WGT2T_hap1","72f742154b7836a2cb499c42beb0c8af","grape-ref"),
          ("WGT2T_hap2","744528d53c7f944c43045551e7d62b0e","grape-query"))


def extract_grapes(directory):
    for hap, expected, label in GRAPES:
        source = directory / (hap+".fa.gz")
        with source.open("rb") as stream:
            if hashlib.file_digest(stream,"md5").hexdigest()!=expected:
                raise ValueError("Grapevine deposit differs: "+hap)
        wanted = (">"+hap+"_chr19").encode()
        parts = []
        matching = False
        hits = 0
        with gzip.open(source, "rb") as stream:
            for line in stream:
                if line.startswith(b">"):
                    matching = line.strip()==wanted
                    hits += matching
                elif matching:
                    parts.append(line.strip())
        seq = b"".join(parts)
        if hits!=1 or not seq: raise ValueError("Missing or duplicate "+wanted.decode())
        with (directory/(label+".fa")).open("wb") as stream:
            stream.write(b">chr19\n")
            for i in range(0,len(seq),80):
                stream.write(seq[i:i+80]+b"\n")


def extract_l1(directory):
    """Convert RepeatMasker's inclusive query coordinates to BED for the chosen reference."""
    source=directory/"mouse-repeatMasker.out.gz"
    with source.open("rb") as stream:
        if hashlib.file_digest(stream,"md5").hexdigest()!="5ad287e5d21d3a815c6a91ad4b04f78d":
            raise ValueError("UCSC RepeatMasker source differs")
    count=0
    with gzip.open(source,"rt") as rows, (directory/"mouse-L1.bed").open("w",newline="\n") as out:
        for row in rows:
            f=row.split()
            if len(f)>10 and f[4]=="OZ077260.1" and f[10]=="LINE/L1":
                out.write(f"chr19\t{int(f[5])-1}\t{int(f[6])}\n")
                count+=1
    if not count: raise ValueError("No chr19 LINE/L1 models")
    return count


def inversion_table(directory):
    with ZipFile(directory/"mouse.xlsx") as z:
        strings=["".join(e.itertext()) for e in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        def cells(sheet):
            root=ET.fromstring(z.read(f"xl/worksheets/sheet{sheet}.xml"))
            for row in root.findall(".//{*}row"):
                values={}
                for c in row.findall("{*}c"):
                    v=c.find("{*}v")
                    if v is not None and v.text:
                        values[c.get("r").rstrip("0123456789")]=strings[int(v.text)] if c.get("t")=="s" else v.text
                yield values
        assert "Centromere" in next(cells(12))["A"]
        rows=list(cells(19))
        assert "Inversions" in rows[0]["A"] and "CAST/EiJ" in rows[2]["A"]
        coordinates=[(row["A"],int(Decimal(row["B"])),int(Decimal(row["C"]))) for row in rows[5:] if row.get("A","").startswith("chr")]
    with (directory/"mouse-ST19.tsv").open("w", newline="\n") as out:
        out.write("chromosome\tstart_as_reported\tend_as_reported\n")
        for chrom,start,end in coordinates:out.write(f"{chrom}\t{start}\t{end}\n")
    return coordinates


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    a=parser.parse_args()
    extract_grapes(a.directory)
    print("ST19 coordinate rows",len(inversion_table(a.directory)))
    print("Reference chromosome 19 L1 intervals",extract_l1(a.directory))
