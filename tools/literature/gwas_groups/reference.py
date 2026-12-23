#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Recreate the P200 GWAS summary subset and public high-coverage reference panel."""
import argparse
import collections
import concurrent.futures
import csv
import gzip
import hashlib
import io
import http.client
import time
import json
from pathlib import Path
import re
import runpy
import struct
import sys
import urllib.error
import urllib.request
from decimal import Decimal

FTP = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90809001-GCST90810000/GCST90809428/"
GWAS = FTP + "GCST90809428.tsv.gz"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def tsv(path, header, rows):
    with path.open("x", encoding="utf8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def fetch(url, bounds=None):
    headers = {} if bounds is None else {"Range": f"bytes={bounds[0]}-{bounds[1]}"}
    for attempt in range(8):
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=90) as response:
                if bounds:
                    start, end = bounds
                    expected = f"bytes {start}-{end}/"
                    if response.status != 206 or not response.headers.get("Content-Range", "").startswith(expected):
                        raise ValueError("Remote server did not return the requested byte range")
                payload = response.read()
                if bounds and len(payload) != end - start + 1:
                    raise OSError("Incomplete range")
                return payload
        except (OSError, http.client.HTTPException):
            if attempt == 7:
                raise
            time.sleep(1 + attempt)


def summary(work, source=GWAS):
    """Verify all compressed bytes and retain the qualifying statistics only."""
    size, chunk = 543999930, 2 << 20
    if source == GWAS:
        ranges = [(i, min(size, i+chunk)-1) for i in range(0, size, chunk)]
        with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
            raw = b"".join(pool.map(lambda r: fetch(GWAS, r), ranges))
    else:
        raw = Path(source).read_bytes()
    if len(raw) != 543999930 or hashlib.md5(raw).hexdigest() != "694ee8aa9123a7f1cd8f3d3582070865":
        raise ValueError(f'Check GCST90809428.tsv.gz release and checksum. Received {len(raw)} bytes, MD5 {hashlib.md5(raw).hexdigest()}')
    hits = []
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as data:
        assert data.readline().split()[:8] == [b"chromosome", b"base_pair_location", b"effect_allele",
                                                b"other_allele", b"beta", b"standard_error",
                                                b"effect_allele_frequency", b"p_value"]
        total = 0
        for total, line in enumerate(data, 1):
            fields = line.split(b"\t", 8)
            p = float(fields[7])
            if not (0 < p <= 1):
                raise ValueError(f"Unexpected P at record {total}")
            if p <= 5.00001e-7:
                score = fields[7].decode("ascii")
                if Decimal(score) < Decimal("5e-7"):
                    chrom, pos, ea, oa = [s.decode("ascii") for s in fields[:4]]
                    hits.append((int(chrom), int(pos), oa, ea, score))
    hits.sort()
    assert len(hits) == len(set(x[:4] for x in hits))
    tsv(work / "eligible.tsv", ["chr", "pos", "other", "effect", "p"], hits)
    return dict(source=GWAS, bytes=len(raw), sha256=sha(raw), rows=total, eligible=len(hits),
                significant=sum(Decimal(x[4]) < Decimal("5e-8") for x in hits))


BASE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
POP = BASE + "20130606_g1k_3202_samples_ped_population.txt"
VCFS = BASE + "working/20220422_3202_phased_SNV_INDEL_SV/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13393102.2/"
WORKBOOK = PMC + "mmc2.xlsx"
PAPER = PMC + "PMC13393102.2.xml"


def fine_bins(index, chrom):
    """Locate 16 kb leaf bins. Avoid whole-chromosome chunks from long structural variants."""
    f = io.BytesIO(gzip.decompress(index))

    def read(fmt):
        return struct.unpack("<"+fmt, f.read(struct.calcsize("<"+fmt)))

    assert f.read(4) == b"TBI\x01"
    n, _, _, _, _, _, _, length = read("8i")
    assert n == 1 and f.read(length).strip(b"\0") == f"chr{chrom}".encode()
    result = {}
    for _ in range(read("i")[0]):
        key, count = read("Ii")
        chunks = [read("QQ") for _ in range(count)]
        if 4681 <= key < 37449:
            result[key-4681] = (min(a for a,b in chunks) >> 16, max(b for a,b in chunks) >> 16)
    return result


def small_spans(index, chrom, query):
    bins = fine_bins(index,chrom)
    spans = []
    for slot in sorted({(pos-1) >> 14 for pos in query}):
        start, last = bins[slot]
        end = last+65535
        if spans and start <= spans[-1][1]+32768 and end-spans[-1][0] <= 1000000:
            spans[-1] = (spans[-1][0],max(end,spans[-1][1]))
        else:
            spans.append((start,end))
    if any(b-a > 2000000 for a,b in spans):
        raise ValueError("Unexpectedly large leaf bin. Review before downloading.")
    return spans


def subset(chrom, rows, people, helper):
    url = VCFS + f"1kGP_high_coverage_Illumina.chr{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
    idx = fetch(url + ".tbi")
    header = fetch(url, (0, 65535))
    names, = [s.split("\t")[9:] for s in helper["decompress_complete"](header).decode().splitlines()
              if s.startswith("#CHROM\t")]
    assert len(names) == len(set(names)) == 3202
    selection = [names.index(name) for name in people]
    query = {int(r["pos"]) for r in rows}
    spans = small_spans(idx,chrom,query)
    ranges, panel = [], {}
    for a, b in spans:
        data = fetch(url, (a,b))
        ranges.append([a,b,sha(data)])
        for line in helper["decompress_complete"](data).splitlines(keepends=True):
            lead = line.split(b"\t",2)
            if len(lead) != 3 or lead[0] != f"chr{chrom}".encode() or not line.endswith(b"\n"):
                continue
            pos = int(lead[1])
            if pos not in query:
                continue
            cells = line.decode().rstrip("\r\n").split("\t")
            ref, alt = cells[3:5]
            if "," in alt or not re.fullmatch("[ACGT]+", ref+alt):
                continue
            assert len(cells) == 3202+9 and cells[8].split(":")[0] == "GT"
            key = (pos, ref, alt)
            calls = [cells[9+i].split(":")[0].replace("/","|") for i in selection]
            assert key not in panel or panel[key] == calls
            panel[key] = calls
    encoded, missing = [], []
    for r in rows:
        pos, other, effect = int(r["pos"]), r["other"], r["effect"]
        matches = [k for k in ((pos,other,effect),(pos,effect,other)) if k in panel]
        if len(matches) != 1:
            missing.append([chrom,pos,other,effect,r["p"],"AMBIGUOUS" if matches else "NO_ALLELE_MATCH"])
            continue
        key, = matches
        calls = panel[key]
        bits = {"0|0":3, "0|1":2, "1|0":2, "1|1":0, ".|.":1}
        packed = bytearray((len(calls)+3)//4)
        for i,gt in enumerate(calls):
            packed[i//4] |= bits[gt] << (2*(i%4))
        encoded.append((chrom,pos,key[1],key[2],r["p"],packed))
    audit = dict(url=url, index_sha256=sha(idx), header_sha256=sha(header), ranges=ranges,
                 candidates=len(rows), matched=len(encoded))
    return encoded, missing, audit


def panel(work, tabix):
    meta = fetch(POP)
    assert sha(meta) == "4e164b717433fc9bfc16e29b20e5b4659b4216185b3275322d421fe3d323c132"
    persons = [r for r in csv.DictReader(meta.decode().splitlines(),delimiter=" ") if r["Superpopulation"]=="EUR"]
    names = [r["SampleID"] for r in persons]
    assert len(set(names)) == len(names) == 633
    # Model all samples as unrelated for the first comparison. The second
    # comparison restricts to records with neither parent recorded.
    keep = [i for i,r in enumerate(persons) if r["FatherID"] == "0" and r["MotherID"] == "0"]
    with (work/"eligible.tsv").open() as f:
        groups = collections.defaultdict(list)
        for r in csv.DictReader(f,delimiter="\t"):
            groups[int(r["chr"])].append(r)
    matched, excluded, sources = [], [], []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        jobs = [pool.submit(subset, chrom, group, names, tabix) for chrom,group in sorted(groups.items())]
        for job in jobs:
            encoded, unmatched, source = job.result()
            matched.extend(encoded)
            excluded.extend(unmatched)
            sources.append(source)
    assert len({r[:4] for r in matched}) == len(matched)
    tsv(work/"unmatched.tsv",["chr","pos","other","effect","p","reason"],excluded)
    associations = []
    with (work/"panel.bim").open("x",newline="\n") as bim, (work/"panel.bed").open("xb") as bed:
        bed.write(b"\x6c\x1b\x01")
        for chrom,pos,ref,alt,p,data in matched:
            id_ = f"{chrom}:{pos}:{ref}:{alt}"
            bim.write(f"{chrom} {id_} 0 {pos} {alt} {ref}\n")
            bed.write(data)
            associations.append(["MD",chrom,pos,id_,p])
    with (work/"panel.fam").open("x",newline="\n") as fam:
        for i in range(len(names)):
            fam.write(f"F S{i} 0 0 0 -9\n")
    (work/"founders.keep").write_bytes("".join(f"F S{i}\n" for i in keep).encode())
    tsv(work/"hits.tsv",["trait","chr","pos","id","p"],associations)
    return dict(population=POP, population_sha256=sha(meta), samples=len(names), without_parents=len(keep),
                matched=len(matched), unmatched=len(excluded), sources=sources)


def finish(work, scan, refs):
    paths = ["eligible.tsv","unmatched.tsv","hits.tsv","founders.keep","panel.bed","panel.bim","panel.fam"]
    record = dict(scan=scan, panel=refs, files={name:sha((work/name).read_bytes()) for name in paths})
    (work/"sources.json").write_bytes((json.dumps(record,indent=2,sort_keys=True)+"\n").encode())
    return record


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--archive", help="Optional local original GCST90809428.tsv.gz path")
    args = parser.parse_args()
    args.out.mkdir()
    tabix = runpy.run_path(str(Path(__file__).resolve().parents[1]/"hyprcoloc_study_fetch.py"))
    try:
        scan = summary(args.out, args.archive or GWAS)
        refs = panel(args.out, tabix)
        record = finish(args.out, scan, refs)
        print(json.dumps(record["files"],indent=2))
    except (FileNotFoundError,urllib.error.URLError,TimeoutError,http.client.HTTPException) as exc:
        print(f"SKIP3. Restore public reference access and retry in a new directory. {exc}",file=sys.stderr)
        return 3
    except (AssertionError, ValueError, OSError) as exc:
        print(f"FAIL2. Check release, file integrity and write permissions. Retry in a new directory. {exc}",
              file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
