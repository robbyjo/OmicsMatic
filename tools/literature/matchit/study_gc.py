"""Recompute exon GC counts against the immutable, streamed public Broad hg38 FASTA."""
import argparse
import base64
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.request import Request, urlopen

URL = ("https://storage.googleapis.com/download/storage/v1/b/gcp-public-data--broad-references/"
       "o/hg38%2Fv0%2FHomo_sapiens_assembly38.fasta?generation=1575676516681666&alt=media")
SIZE = 3249912778
MD5 = "f/E0lT3MqMiZdFO7uAtrXg=="


def analyze(exons, counts, out):
    with exons.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    by_chr = defaultdict(list)
    for row in rows:
        by_chr[row["CHR"]].append(row)
    observed = {}
    reference = hashlib.md5()
    digest = hashlib.sha256()
    size = 0

    def chromosome(header, parts):
        chrom = header.split(maxsplit=1)[0].decode()
        if chrom not in by_chr:
            return
        assert b"  AC" in header
        seq = b"".join(parts).replace(b"\n",b"").replace(b"\r",b"").upper()
        for r in by_chr[chrom]:
            start, end = int(r["start"]), int(r["end"])
            assert 0 < start < end <= len(seq)
            inclusive = seq[start-1:end]
            bed = inclusive[1:]
            def gc(b):
                numerator = b.count(b"G") + b.count(b"C")
                return numerator, numerator + b.count(b"A") + b.count(b"T")
            si, di = gc(inclusive)
            sb, db = gc(bed)
            saved = float(r["GC"])
            observed[r["id"]] = (si,di,sb,db,round(si/di,2)==saved,round(sb/db,2)==saved)

    header, parts = b"", []
    with urlopen(Request(URL,headers={"Accept-Encoding":"identity"}),timeout=90) as src:
        while True:
            buf=src.read(4*1024*1024)
            if not buf:
                break
            if not buf.endswith(b"\n"):
                buf+=src.readline()
            size+=len(buf)
            reference.update(buf)
            digest.update(buf)
            segments=buf.split(b">")
            if header:
                parts.append(segments[0])
            else:
                assert not segments[0]
            for segment in segments[1:]:
                if header:
                    chromosome(header,parts)
                header, sep, seq = segment.partition(b"\n")
                assert sep
                parts=[seq]
        chromosome(header,parts)
    assert size == SIZE and base64.b64encode(reference.digest()).decode()==MD5
    assert len(observed)==len(rows)
    with counts.open("x",newline="") as stream:
        t=csv.writer(stream,delimiter="\t",lineterminator="\n")
        t.writerow(["id","source_gc_bases","source_acgt_bases","bed_gc_bases","bed_acgt_bases",
                    "python_round_source_agrees","python_round_bed_agrees"])
        for r in rows:
            t.writerow([r["id"],*observed[r["id"]]])
    # R's round(x, 2) differs from Python's at some binary/decimal ties.
    code = """
        args <- commandArgs(TRUE)
        x <- read.delim(args[1])
        g <- read.delim(args[2])
        stopifnot(identical(x$id,g$id))
        s <- round(g$source_gc_bases / g$source_acgt_bases, 2)
        b <- round(g$bed_gc_bases / g$bed_acgt_bases, 2)
        cat(sum(s == x$GC), sum(b == x$GC), as.character(getRversion()))
    """
    check = subprocess.check_output(["Rscript","--vanilla","-e",code,str(exons),str(counts)],text=True).split()
    source_matches, bed_matches = map(int,check[:2])
    if source_matches != len(rows):
        raise ValueError("The source-faithful rounded GC differs from the released covariates")
    result=dict(status="PASS", tested_exons=len(rows),source_matching=source_matches,
                bed_matching=bed_matches, R_round_version=check[2],
                python_round_source_matches=sum(x[4] for x in observed.values()),
                python_round_bed_matches=sum(x[5] for x in observed.values()),
                source_fraction_half_ties=sum((2*100*x[0]) % (2*x[1]) == x[1] for x in observed.values()),
                reference=dict(source=URL,bytes=size,md5_base64=MD5,sha256=digest.hexdigest(),
                               generation="1575676516681666",full_readback=True),
                source_coordinates="Biostrings subseq(start,end) with one-based inclusive coordinates",
                ratio="Number of G+C bases divided by number of A+C+G+T bases",
                stored_lengths="end-start", comparison="Saved rounded GC from the authors' released exome data frame",
                counts_sha256=hashlib.sha256(counts.read_bytes()).hexdigest())
    with out.open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("exons","counts","out"):
        parser.add_argument(name,type=Path)
    args=parser.parse_args()
    analyze(args.exons,args.counts,args.out)
