#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay synthetic LDSC controls and optionally both P023 coordinate conventions."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

import score

REFERENCE = {
    "bed": [
        "a04fa0fefeb33abd3e1f81d905db6b3b72f8d6432a4b8b8bd227bb835f384189",
        18
    ],
    "gene0": [
        "fc0a0ee047264fd771885857004c33aa6af77c12f204d466ea14ecc9527a995d",
        12
    ],
    "gene1": [
        "9af4a797672e4731375deff84a07538a61eca8e0360aebe1411e6219ff0d5020",
        18
    ],
    "gene10": [
        "938d21cb23dfb58e9ca9b9f9b6e13a10943855521403c401218d3f09ebbf6885",
        63
    ],
    "gene100000": [
        "0015e21521d1ace977b1628f9b22184a6d393628e60905dbb0d7773b1195f59b",
        301
    ]
}
INPUTS = {
    "x.bim": "53d9faaa2959d0184248b2f34d6311269250c06b5766efd5df5c2b724ae22697",
    "x.bed": "2bcd73dcc444fb0bbae30ad18c7817e3db3f58bd8941d1cb5a8ec07542283d36",
    "genes": "483e6dee058dbc1cb8ff8e36c687919fe3527762d9c86fc604b9cd40fbc4474e",
    "coords": "46e8812cb05e3e4f48e8c0bcdbde632a1ae00322936d88abf520eec89b9fa632"
}
STUDY = score.ROOT / "docs/literature/macs3-hmmratac"


def fixture(d):
    data = {
        'x.bim': ''.join(f'1 rs{i} {i/100:.2f} {i} A G\n' for i in range(1, 302)),
        'x.bed': 'chr1\t300\t400\nchr1\t0\t1\nchr1\t6\t14\nchr1\t14\t19\nchr1\t10\t17\nchr2\t1\t300\nchr1\t200\t203\n',
        'genes': 'one\ntwo\nthree\nfour\nmissing\n',
        'coords': 'GENE CHR START END\none chr1 2 3\ntwo 1 41 41\ntwo chr1 39 47\nthree 1 290 290\nfour 2 1 300\n'
    }
    for name, body in data.items():
        (d/name).write_bytes(body.encode('ascii'))
    return data


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def synthetic(d, command):
    original = {}
    fixture(d)
    for name, expected in INPUTS.items():
        score.require(digest(d/name) == expected, f"Source fixture changed: {name}")
    for key, (expected, hits) in REFERENCE.items():
        options = (["--bed-file", "x.bed"] if key == "bed" else
                   ["--gene-set-file", "genes", "--gene-coord-file", "coords", "--windowsize", key[4:]])
        score.run(d, key, [*command, "--bimfile", "x.bim", *options, "--out", key])
        raw = gzip.decompress((d/key/"thin.annot.gz").read_bytes())
        score.require(hashlib.sha256(raw).hexdigest() == expected and raw.count(b"1\n") == hits,
                      f"{key} differs from the original make_annot.py output")
        original[key] = dict(hits=hits, snps=len(raw.splitlines()) - 1, sha256=expected)
    for name, code, label, opts in [
            ("missing", 3, "SKIP3", ["--bed-file", "absent.bed"]),
            ("invalid", 2, "FAIL2", ["--bed-file", "x.bed", "--windowsize", "1"])]:
        proc = subprocess.run([*command, "--bimfile", "x.bim", *opts, "--out", name],
                              cwd=d, timeout=45, capture_output=True)
        score.require(proc.returncode == code and label.encode() in proc.stderr
                      and label in (d/name/"WARNINGS.md").read_text(encoding="utf-8")
                      and not list((d/name).glob("*.gz")) and not list((d/name).glob("*.tsv")),
                      f"{name} did not exit {code} with instructions and no results")
    return dict(original=original, missing_exit=3, invalid_exit=2)


def p023(d, command, inputs):
    pins = json.loads((STUDY/"STUDY-LDSC-REFERENCES.json").read_bytes())
    release = json.loads((STUDY/"STUDY-LDSC-K562.json").read_bytes())["results"]["K562"]
    known = {r["file"]: r for r in pins["objects"]}

    def pinned(name):
        path = inputs/name
        score.require(digest(path) == known[name]["sha256"], f"Wrong P023 reference: {name}")
        return path

    bed = pinned(release["file"])
    report = {}
    for rule, column, total in [("one-base", "one_base_sensitivity", "all_singlebase"),
                                ("p023-point", "included", "all_in")]:
        rows = []
        for i in range(1, 23):
            expected = release["per_chromosome"][str(i)]["all"]
            bim = pinned(f"1000G.EUR.QC.{i}.bim")
            key = f"chr{i}-{rule}"
            score.run(d, key, [*command, "--bimfile", bim, "--bed-file", bed,
                               "--snp-convention", rule, "--out", key])
            with (d/key/"coverage.tsv").open(encoding="utf-8", newline="") as stream:
                row, = csv.DictReader(stream, delimiter="\t")
            with gzip.open(d/key/"thin.annot.gz", "rb") as stream:
                raw = stream.read()
            count, hits = raw.count(b"\n") - 1, raw.count(b"1\n")
            score.require(count == int(row["variants"]) == expected["variants"]
                          and hits == int(row["hits"]) == expected[column],
                          f"{key} failed the published reference comparison")
            rows.append(dict(chromosome=i, snps=count, hits=hits,
                             thin_sha256=hashlib.sha256(raw).hexdigest()))
        n = sum(r["snps"] for r in rows)
        k = sum(r["hits"] for r in rows)
        score.require(n == release["counts"]["all"] and k == release["counts"][total], rule)
        report[rule] = dict(snps=n, hits=k, chromosomes=rows)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    parser.add_argument("--p023", type=Path, help="Folder with 22 pinned BIMs and the public K562 BED")
    args = parser.parse_args()
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    java, jar = args.java.resolve(), args.jar.resolve()
    cmd = [java, "-Xmx768m", "-jar", jar, "ldsc-tools", "make-annot", "--genome-build", "GRCh37"]
    checks = synthetic(root, cmd)
    checks["scores"] = score.check(java, jar, root/"scoring")
    print(checks["scores"], flush=True)
    if args.p023:
        checks["p023"] = p023(root, cmd, args.p023.resolve())
    (root/"checks.json").write_bytes((json.dumps(checks, indent=2) + "\n").encode())
