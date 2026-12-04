"""Compare Arriba's MCF-7 calls with the Edgren and TopHat-Fusion public benchmarks.

Resolve the benchmark coordinate convention from both published 50-base arms
against the input GRCh37 assembly before comparing one-based Arriba breakpoints.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree

EDGREN = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3091304/fullTextXML"
KIM = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3245612/fullTextXML"
TOPHAT = "https://ccb.jhu.edu/software/tophat/data/result.html"
GENE = "https://www.ncbi.nlm.nih.gov/gene/81671"
PUBLISHED = {("BCAS4", "BCAS3"), ("ARFGEF2", "SULF2"), ("RPS6KB1", "TMEM49")}
CANONICAL = {"TMEM49": "VMP1"}
HEADINGS = re.compile(r"<H1>.*?MCF7 (chr\w+)-(chr\w+) (\d+) (\d+) ([fr]{2})</H1>\s*<PRE>\s*([^<]+)")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path, label):
    root = ElementTree.parse(path)
    table, = [t for t in root.findall(".//table-wrap") if t.findtext("label") == label]
    for tr in table.findall(".//tr"):
        yield [" ".join("".join(c.itertext()).split()) for c in tr if c.tag in ("th", "td")]


def normalize(fasta, chrom, printed, direction, sided, anchor):
    start = printed - 100
    region = f"{chrom.removeprefix('chr')}:{start}-{printed + 100}"
    output = subprocess.check_output(["samtools", "faidx", fasta, region], text=True)
    window = "".join(output.splitlines()[1:]).upper()
    if len(anchor) != 50 or len(window) != 201:
        raise ValueError("Missing benchmark anchor or genome window at " + region)
    genomic = anchor if direction == "f" else anchor.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    if window.count(genomic) != 1:
        raise ValueError("The entire published arm must place uniquely within its reported region: " + region)
    ascending_junction_at_end = (sided == 0) == (direction == "f")
    pos = start + window.index(genomic) + (len(anchor) - 1 if ascending_junction_at_end else 0)
    if pos != printed + 1:
        raise ValueError("Published coordinate convention differs: " + region)
    return dict(chromosome=chrom, printed=printed, one_based=pos,
                strand=direction, flank_nt=len(anchor), flank_sha256=hashlib.sha256(anchor.encode()).hexdigest())


def expected(work, fasta):
    # Original table 1 gives ordered partners and support from the authors' aligner.
    counts = {(r[1], r[3]): {"paired_end": int(r[5]), "junction": int(r[6])}
              for r in rows(work / "edgren.xml", "Table 1") if r[0] == "MCF-7"}
    if counts.keys() != PUBLISHED:
        raise ValueError("The original MCF-7 gene-pair census changed")
    kim = {tuple(r[1].split("-")): (r[3], r[4]) for r in rows(work / "kim.xml", "Table 2")
           if r[0] == "MCF7" and tuple(r[1].split("-")) in PUBLISHED}
    references = []
    for m in HEADINGS.finditer((work / "tophat.html").read_text(encoding="latin1")):
        lines = m[6].splitlines()
        if len(lines) < 4:
            continue
        labels = lines[3].split()
        pair = tuple(v for v in labels if any(v in p for p in PUBLISHED))
        if pair not in PUBLISHED:
            continue
        anchors = lines[1].split()
        ends = [normalize(fasta, m[i+1], int(m[i+3]), m[5][i], i, anchors[i]) for i in range(2)]
        references.append(dict(pair=list(pair), edgren_support=counts[pair], top_hat_table_2=(m[3], m[4]) == kim[pair],
                               ends=ends))
    if len(references) != 4 or sum(x["top_hat_table_2"] for x in references) != 3:
        raise ValueError("Expected the three Table 2 junctions and one additional reported isoform")
    return references


def observations(path, references):
    results = []
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pair = (row["#gene1"], row["gene2"])
            group = [r for r in references if tuple(CANONICAL.get(x,x) for x in r["pair"])
                     == tuple(CANONICAL.get(x,x) for x in pair)]
            if not group:
                continue
            actual = [row[f"breakpoint{i}"].removeprefix("chr") for i in (1,2)]
            match = [r for r in group if [e["chromosome"].removeprefix("chr")+":"+str(e["one_based"]) for e in r["ends"]] == actual]
            results.append(dict(pair=pair, breakpoints=actual, exact_published_pair=bool(match),
                                top_hat_table_2=any(r["top_hat_table_2"] for r in match),
                                support={k:int(row[k]) for k in ("split_reads1","split_reads2","discordant_mates")},
                                confidence=row["confidence"], filters=row["filters"]))
    return results


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ["source", "fasta", "out"]:
        cli.add_argument("--"+name, required=True, type=Path)
    cli.add_argument("--calls", nargs=2, metavar=("RELEASE", "DIRECTORY"), action="append", default=[])
    args = cli.parse_args()
    refs = expected(args.source, args.fasta)
    out = dict(dataset="Edgren MCF-7 SRR064286", authors_references=[EDGREN, KIM, TOPHAT],
               gene_alias={"original":"TMEM49","current":"VMP1","source":GENE},
               edgren_supplement_8="Additional file 8 omits the three known MCF-7 pairs. Coordinates come from the independent TopHat-Fusion analysis of these public reads.",
               printed_coordinate_offset=1, source_sha256={n:sha(args.source/n) for n in ["edgren.xml","kim.xml","tophat.html","edgren-S8.pdf"]},
               hg19_benchmark=refs, direct={})
    for version, report_dir in args.calls:
        directory = Path(report_dir)
        names = ("fusions.tsv", "fusions.discarded.tsv")
        out["direct"][version] = {n:dict(tsv_sha256=sha(directory/n), matching_gene_pairs=observations(directory/n, refs)) for n in names}
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
