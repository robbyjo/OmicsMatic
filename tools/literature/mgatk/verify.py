#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Recheck P144 against published measurements, original kernels and R."""
import argparse
import base64
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import urllib.request
import zlib
import article
import upstream
from upstream import digest, SITES

HERE = Path(__file__).resolve().parent
ZENODO = "https://zenodo.org/api/records/15367353/files/rrna-hotspots-data.zip/content"
HEK = "hek_processed_seurat.rds"
PIN = "5efc24e06ba2db14011a5fd996c8654fad73ec2fc5410f1ab9b821047891f2f2"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def hashes(folder, pattern):
    return {p.name: digest(p.read_bytes()) for p in sorted(folder.glob(pattern)) if p.is_file()}


def retrieve(refs):
    path = refs / HEK
    if not path.exists():
        start, size = 3173474902 + 30 + 69 + 32, 175689504
        decoder = zlib.decompressobj(-15)
        data = bytearray()
        for offset in range(0, size, 2**25):
            left = start + offset
            right = left + min(size-offset, 2**25)-1
            request = urllib.request.Request(ZENODO, headers={"Range": f"bytes={left}-{right}"})
            with urllib.request.urlopen(request, timeout=180) as response:
                content_range = response.headers.get("Content-Range", "")
                require(response.status == 206 and content_range.startswith(f"bytes {left}-{right}/"),
                        "Request just the HEK member or supply the pinned RDS in --refs")
                data.extend(decoder.decompress(response.read(right-left+1)))
        data.extend(decoder.flush())
        require(decoder.eof and zlib.crc32(data) == 0xc576f53e and digest(data) == PIN, "Zenodo member changed")
        path.write_bytes(data)
    require(digest(path.read_bytes()) == PIN, "Check HEK293 RDS version")
    return path


def rows(path, delimiter="\t"):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def execute(args, destination, options):
    subprocess.run([args.java, "-Xmx2400m", "-jar", args.jar, "mitohpc", "mgatk",
                    *options, "--out", destination], check=True)
    require(json.loads((destination / "analysis-status.json").read_bytes())["exit_code"] == 0, destination)
    return hashes(destination, "*.tsv")


def study(args, data, result):
    products = execute(args, result, ["--profile", "hek293", "--cells", data/"qc.tsv",
                       "--frequencies", data/"af.tsv", "--expression", data/"rna.tsv"])
    return products


def examples(path, original):
    path.mkdir(exist_ok=True)
    (path/"input.sam").write_bytes(upstream.fixture())
    (path/"input.bam").write_bytes(base64.b64decode(original["bam"], validate=True))
    require(digest((path/"input.bam").read_bytes()) == original["bam_sha256"], "Control BAM mismatch")
    (path/"qc.tsv").write_bytes(b"barcode\tfeatures\tmitochondrial_percent\nA\t1000\t5\nB\t7000\t0\n")
    names = [f"c{i}" for i in range(1001)]
    metrics = ["barcode\tfeatures\tmitochondrial_percent"]
    counts = ["barcode\tposition\t" + "\t".join(f"{b}_{d}" for b in "ACGT" for d in ("forward","reverse"))]
    for i, cell in enumerate(names):
        metrics.append(f"{cell}\t{2000+i}\t2.5")
        alt = [i % 101, (i*13) % 79, (i*17) % 97, (i*29) % 89]
        for j, site in enumerate(SITES):
            line = [0]*8
            line["ACGT".index("ACTT"[j])*2] = alt[j]
            line["ACGT".index("GTCC"[j])*2+1] = 100-alt[j]
            counts.append("\t".join(map(str, [cell, site, *line])))
    expr = ["gene\t" + "\t".join(names)]
    for j, size in enumerate([1001, 50, 51, 990, 999, 802]):
        y = [1 + (i*43+j*11+i*i) % (13+j*3) + ((i % 101)//10 if j == 4 else 0)
             if i < size else 0 for i in range(len(names))]
        expr.append(f"gene{j}\t" + "\t".join(map(str, y)))
    for name, lines in [("counts",counts), ("cells",metrics), ("expression",expr)]:
        (path/(name+".tsv")).write_bytes(("\n".join(lines)+"\n").encode())


def controls(args, path, scratch, original, products):
    require(original["archive"] == upstream.ARCHIVE and original["kernels"] == upstream.KERNELS
            and original["input_sha256"] == digest(upstream.fixture()), "Check original version and control")
    fields = 0
    for kernel in upstream.KERNELS:
        for filtered in (False, True):
            for ext in ("sam","bam"):
                key = kernel + ("_filtered" if filtered else "")
                name = ("paired" if "overlap" in kernel else "reads") + ("-filtered" if filtered else "")
                if ext == "sam":
                    name += "-sam"
                opts = ["--cells", path/"qc.tsv", "--input", path/("input."+ext)]
                if "overlap" in kernel:
                    opts.extend(["--overlap","true"])
                if filtered:
                    opts.extend(["--base-quality","20","--map-quality","10"])
                dest = scratch/name
                products[name] = execute(args, dest, opts)
                actual = {r["barcode"]+":"+r["position"]: list(map(int,list(r.values())[2:]))
                          for r in rows(dest/"counts.tsv")}
                require(len(actual) == 8 and actual == original["cases"][key], f"Strand counts differ in {name}")
                for row in rows(dest/"cells.tsv"):
                    v = actual[row["barcode"]+":1227"]
                    require(int(row["depth"]) == sum(v) and row["status"] == "PASS" and
                            float(row["h1227"]) == sum(v[:2]) / (sum(v[:2])+sum(v[4:6])), "Check focal fraction")
                fields += 8*8
    return fields


def compare(args, directory, release, processed):
    cells = rows(directory/"cells.tsv")
    require(len(cells) == 8122 and all(c["status"] == "PASS" for c in cells), "Check HEK QC")
    annotations = rows(directory/"associations.tsv")
    results = {r["gene"]: r for r in annotations if r["rho"] != "NA"}
    published = {r["gene"]: r for r in rows(args.refs/"hek_ranks.csv", delimiter=",")}
    common = set(published) & set(results)
    errors = [abs(float(results[g]["rho"]) - float(published[g]["ranks"])) for g in common]
    zerrors = [abs(float(results[g]["z"]) - float(published[g]["z"])) for g in common]
    cohort = dict(cells=len(cells), above_005=sum(float(c["h1227"]) > 0.05 for c in cells),
                  methods_qc=sum(int(c["depth"]) > 25 and float(c["mitochondrial_percent"]) <= 5 for c in cells),
                  genes=len(annotations), matched=len(common), extra=len(results.keys()-common),
                  missing=len(published.keys()-common), max_abs_rho_error=max(errors), max_abs_z_error=max(zerrors),
                  MT_CO1=float(results["MT-CO1"]["rho"]), inputs=processed, products=release)
    require(len(annotations) == 36601 and len(common) == len(published) == len(results) == 16566
            and max(errors+zerrors) < 1e-12, f"HEK replication needs review {cohort}")
    return cohort


def verify(args, scratch):
    args.refs.mkdir(parents=True, exist_ok=True)
    sources, evidence = article.check(args.refs)
    path = retrieve(args.refs)
    sources[HEK] = {"url": ZENODO, "sha256": PIN, "member": "multiome/hek293/processed/"+HEK}
    original = json.loads((args.refs/"upstream.json").read_bytes())
    examples(args.examples, original)
    products = {}
    fields = controls(args, args.examples, scratch, original, products)
    dest = scratch/"model"
    products["model"] = execute(args, dest, ["--cells", args.examples/"cells.tsv",
        "--counts", args.examples/"counts.tsv", "--expression", args.examples/"expression.tsv", "--adjust","true"])
    stats = json.loads(subprocess.check_output([args.rscript, "--vanilla", HERE/"compare.R", args.examples, dest]))
    require(stats["genes"] == 6 and stats["max_abs_error"] < 1e-10, "Check independent R agreement")
    data = scratch/"processed"
    data.mkdir()
    subprocess.run([args.rscript,"--vanilla",HERE/"extract.R",path,data], check=True)
    report = study(args, data, scratch/"study")
    hek = compare(args, scratch/"study", report, hashes(data,"*.tsv"))
    return dict(jar_sha256=digest(args.jar.read_bytes()), sources=sources, article=evidence, expression=hek,
                inputs=hashes(args.examples,"*"), products=products, statistics=stats, strand_fields=fields,
                control_sha256=digest((args.refs/"upstream.json").read_bytes()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jar","refs","examples","out"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--rscript", default="Rscript")
    args = p.parse_args()
    if not (args.refs/"upstream.json").is_file():
        sys.exit("First run upstream.py > upstream.json on Linux and copy its JSON to --refs.")
    require(not args.out.exists() and not args.examples.exists(), "Choose new output paths")
    with tempfile.TemporaryDirectory(prefix="mgatk-comparison-") as tmp:
        summary = verify(args, Path(tmp))
    with args.out.open("x", encoding="utf-8") as output:
        json.dump(summary, output, indent=2, allow_nan=False)
        output.write("\n")


if __name__ == "__main__":
    main()
