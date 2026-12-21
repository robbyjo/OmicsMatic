#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""P042 breakpoint and tile controls, with the authors' expressions as an independent R check."""
import argparse
import bisect
from collections import Counter, defaultdict
import csv
import hashlib
import io
import itertools
import json
from pathlib import Path
import random
import subprocess
import sys
import urllib.error
import urllib.request
from xml.etree import ElementTree as ET
from study_seqc import worksheet

ROOT = Path(__file__).resolve().parents[3]
DOC = ROOT / "docs/literature/delly"
REF = Path(__file__).with_name("tiles_reference.R")
BASE = ("https://raw.githubusercontent.com/RyulKim-Inocras/breast_cancer/"
        "ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/")
SCRIPT = BASE + "Figure_3/structural_variation_and_copy_number_variation_landscape.R"
EXAMPLE = BASE + "Example_data/df_sv_all.tsv"
PUBLISHED = BASE + "Example_data/df_sv_tiles.tsv"
SIZES = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes"
HCC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC9746098.1/13059_2022_2816_MOESM4_ESM.xlsx"
PINS = {
    SCRIPT: (26058,"aa40cec6d65c767b7fb53eb5d3aa828dd924dca3bdaf45e98569b78ef394820b"),
    EXAMPLE: (734,"140299aaeb597ff2d6ca1d46a48231f6ee2306a3c0e781ab1711ada8143642fe"),
    PUBLISHED: (525,"b2b6e822394d29a79dd2234957076c7ad62069abc5e33004ed345c78b52d901e"),
    SIZES: (11672,"e1d9152418038457a959e949d99c9caf7ae3e4f87cfbb4ffe7d8b9a54ba1202b"),
    HCC: (156417,"11e8d6393b83f0e0b7fdb0b13a57376663fc9662116d78c89a0d5fa530df096b")
}
COUNTER = "fb8422adace243061ea3836871d1bbb9aecfe0c1949aa2f47fca9949679b63cb"
EVENTS = "tumor_id CHROM1 POS1 CHROM2 POS2".split()
HEADER = "CHROM1 START1 END1 CHROM2 START2 END2 n".split()
DETAIL = HEADER + "n1 n2 unique_tumors both_directions events".split()
CHROMS = ["chr" + str(i) for i in (*range(1,23),"X","Y")]


def check(value, detail):
    if not value:
        raise ValueError(detail)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def fetch(url):
    size, digest = PINS[url]
    with urllib.request.urlopen(url, timeout=90) as response:
        data = response.read(size + 1)
    check(len(data) == size and sha(data) == digest, "Unexpected bytes from " + url)
    return data


def readtab(path):
    with path.open(encoding="utf8", newline="") as f:
        yield from csv.reader(f, delimiter="\t")


def write(path, header, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(header)
        out.writerows(rows)


def sources(root):
    lines = fetch(SCRIPT).decode().splitlines()
    code = "\n".join(s.strip() for s in lines[119:122])
    check(sha(code.encode()) == COUNTER, "Figure 3 counter changed")
    (root / "counter.R").write_bytes(code.encode() + b"\n")
    (root / "example.tsv").write_bytes(fetch(EXAMPLE))
    (root / "published.tsv").write_bytes(fetch(PUBLISHED))
    sizes = dict(row.split() for row in fetch(SIZES).decode().splitlines())
    grid = [(c, str(a), str(min(a+4999999,int(sizes[c]))))
            for c in CHROMS for a in range(1,int(sizes[c])+1,5000000)]
    check(len(grid) == 631, "Assembly")
    book = list(worksheet(io.BytesIO(fetch(HCC)),1))
    check(len(book) == 1790 and book[0][:5] == ["SV_id","Chrom1","Pos1","Chrom2","Pos2"]
          and len(book[-1]) == 1 and book[-1][0].startswith("Table S4:"), "Unexpected worksheet")
    check(len({r[0] for r in book[1:-1] if len(r) == 13}) == 1788, "Consensus keys")
    write(root / "hcc1395.tsv", EVENTS, (("HCC1395", *r[1:5]) for r in book[1:-1]))
    # All boundaries, both directions, technical repeats, capped colors and shortened terminal tiles.
    edges = []
    for c, a, b in grid:
        edges.extend([("A",c,a,c,b),("B",c,b,c,a),("C",c,b,c,b),
                      ("D",c,a,c,str(int(b)-1)),("D",c,a,c,str(int(b)-1))])
    for i in range(27):
        edges.append((str(i),"chr8",35000001,"chr11",65000001))
        edges.append((str(i),"chr11",65000001,"chr8",35000001))
    write(root / "edges.tsv", EVENTS, edges)
    return grid


def scale_rows(grid):
    rng = random.Random(42)
    for i in range(208540):
        a, b = rng.choices(grid, k=2)
        yield f"T{i%1364}", a[0], rng.randrange(int(a[1]),int(a[2])), b[0], rng.randrange(int(b[1]),int(b[2]))


def expected(grid, path):
    index = {t:i for i,t in enumerate(grid)}
    starts = {c:[int(t[1]) for t in grid if t[0] == c] for c in CHROMS}

    def locate(c, p):
        slot = bisect.bisect_right(starts[c],p) - 1
        return grid[index[(c,"1","5000000")] + slot]

    directions = defaultdict(set)
    freq = Counter()
    dropped = []
    with path.open(encoding="utf8", newline="") as f:
        for ix,row in enumerate(csv.DictReader(f,delimiter="\t"),1):
            a,b = [locate(row["CHROM"+k],int(row["POS"+k])) for k in ("1","2")]
            flags = [row["POS1"] == a[2], row["POS2"] == b[2]]
            if any(flags):
                dropped.append([str(ix), *(str(v).lower() for v in flags)])
                continue
            directions[a,b].add(row["tumor_id"])
            freq[tuple(sorted((a,b),key=index.get))] += 1
    detail = {}
    for (a,b), n in freq.items():
        x, y = directions.get((a,b),set()), directions.get((b,a),set())
        total = (len(x)+len(y)) // (2 if a == b else 1)
        detail[a,b] = (total,len(x),len(y),len(x | y),0 if a == b else len(x & y),n)
    return detail, dropped


def audit_map(path, subset, counts, supplied):
    doc = ET.parse(path)
    seen = {}
    for node in doc.iter():
        if "data-n" not in node.attrib:
            continue
        i, j = int(node.get("data-i")), int(node.get("data-j"))
        key = subset[i],subset[j]
        n = int(node.get("data-n"))
        check(key not in seen and i <= j and int(node.get("x")) == i and
              int(node.get("y")) == len(subset)-1-j and f"n = {n}" in node[0].text, path.name)
        if n == 0:
            check(node.get("fill") == "#ffffff", "Zero color")
        if n >= 20:
            check(node.get("fill") == "#72152e", "Saturated color")
        seen[key] = n
    allowed = set(subset)
    check(seen == {k:v for k,v in counts.items() if k[0] in allowed and k[1] in allowed and (v or supplied)},
          "Missing or additional cells in " + path.name)
    total = len(subset)*(len(subset)+1)//2
    missing = total-len(seen) if supplied else 0
    check(("Gray indicates missing data." in path.read_text(encoding="utf8")) == (missing>0), "Missing cell legend")
    return dict(cells=len(seen),missing=missing,peak=max(seen.values(),default=0))


def validate(args, grid, label, published):
    base = args.out
    supplied = label == "published"
    path = base / (label + ".tsv")
    dest = base / label
    subprocess.run([args.java,"-Xmx2g","-jar",args.jar,"delly","p042-tiles",
                    "--counts" if supplied else "--input",path,"--out",dest],check=True)
    check(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == 0, label)
    cases = 0
    if supplied:
        counts = published
        check(not (dest / "orientation.tsv").exists(), "Invented orientations")
        dropped = []
    else:
        detail, dropped = expected(grid,path)
        counts = {k:v[0] for k,v in detail.items()}
        grid_index = {t:i for i,t in enumerate(grid)}
        actual = readtab(dest / "orientation.tsv")
        check(next(actual) == DETAIL, "Orientation header")
        for (a,b), vals in sorted(detail.items(),key=lambda v: (grid_index[v[0][0]],grid_index[v[0][1]])):
            check(next(actual) == [*a,*b,*map(str,vals)], f"Orientation mismatch {a} {b}")
        check(next(actual,None) is None, "Additional orientation rows")
        if label != "scale":
            # Exercise the original expressions on every positive cell plus separate cohort or boundary rows.
            keys = set(counts)
            if label == "example":
                check(len(keys) == 10 and not keys.intersection(published), "Example and published scopes")
                keys.update(published)
            if label == "edges":
                keys.update(zip(grid,grid[1:]))
            cases = len(keys)
            write(base / (label+"-queries.tsv"), DETAIL[:9],
                  ((*a,*b,*detail.get((a,b),(0,0,0))[:3]) for a,b in sorted(keys)))
    excluded = readtab(dest / "excluded.tsv")
    check(next(excluded) == ["record","POS1_at_END","POS2_at_END"] and list(excluded) == dropped, "Endpoints")
    if dropped or supplied:
        check((dest / "WARNINGS.md").is_file(), "Missing diagnostic")
    output = readtab(dest / "df_sv_tiles.tsv")
    check(next(output) == HEADER, "Tile header")
    processed = 0
    for pair in itertools.combinations_with_replacement(grid,2):
        if supplied and pair not in counts:
            continue
        row = next(output,None)
        check(row == [*pair[0],*pair[1],str(counts.get(pair,0))], f"{label} pair mismatch {pair}")
        processed += 1
    check(next(output,None) is None, "Extra pairs")
    maps = {}
    for name,chroms in [("autosomes",CHROMS[:22]), ("chr8-chr11",["chr8","chr11"]), ("chr17-chr20",["chr17","chr20"])]:
        maps[name] = audit_map(dest / (name+".svg"), [t for t in grid if t[0] in chroms], counts,supplied)
    return dict(pairs=processed, records=sum(1 for _ in readtab(path))-1, positive=sum(v>0 for v in counts.values()),
                dropped=len(dropped), peak=max(counts.values()), author_pairs=cases, maps=maps,
                input_sha256=sha(path.read_bytes()), files={p.name:sha(p.read_bytes()) for p in dest.iterdir()
                                                          if p.suffix in (".tsv",".svg")})


def main(args):
    base = args.out
    base.mkdir(parents=True,exist_ok=False)
    grid = sources(base)
    published = {(tuple(r[:3]),tuple(r[3:6])):int(r[6]) for r in list(readtab(base / "published.tsv"))[1:]}
    check(len(published) == 10 and max(published.values()) == 107 and sum(n>0 for n in published.values()) == 5,
          "Cohort fragment")
    write(base / "scale.tsv", EVENTS, scale_rows(grid))
    result = dict(jar_sha256=sha(args.jar.read_bytes()),sources=PINS,counter=COUNTER,
                  verifier_sha256=sha(Path(__file__).read_bytes()),reference_sha256=sha(REF.read_bytes()),cases={})
    for label in ("example","published","hcc1395","edges","scale"):
        outcome = validate(args,grid,label,published)
        result["cases"][label] = outcome
        print(label,outcome["positive"],outcome["pairs"],flush=True)
    direct = subprocess.check_output([args.rscript,"--vanilla",REF,base],text=True)
    result["original_r"] = direct.splitlines()
    check(result["jar_sha256"] == sha(args.jar.read_bytes()), "Package changed")
    (base / "comparison.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n",encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    try:
        main(parser.parse_args())
    except (FileNotFoundError,PermissionError,urllib.error.URLError) as e:
        print(f"SKIP3. {e}. Restore runtimes and public data access. Retry in a new directory.",file=sys.stderr)
        sys.exit(3)
    except Exception as e:
        print(f"FAIL2. {e}. Check input versions, hashes and R dependencies. Discard partial validation.",file=sys.stderr)
        sys.exit(2)
