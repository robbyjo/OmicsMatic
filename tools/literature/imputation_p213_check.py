"""Check P213's released association coordinates and the native chromosome X partition on measured public genotypes."""
import argparse
import collections
import gzip
import hashlib
import io
import json
from pathlib import Path
import posixpath
import re
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
import zipfile


SUPPLEMENT = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13277697.1/mmc2.zip"
SOURCE_SHA = "ff5ec4ff7c64092080266d8622011c36f60b8f7a5915a199b78b2eb90d58e31d"
SOURCE_VCF = ("https://1000genomes.s3.amazonaws.com/release/20130502/"
              "ALL.chrX.phase3_shapeit2_mvncall_integrated_v1b.20130502.genotypes.vcf.gz")
INDEX_SHA = "2d802d60bbf10a97fb4d65d8eba9c92c6a03f86446f433d7eee7499a06d77226"
BOUNDS = ((60001, 2699520), (154931044, 155260560))


def check(value, reason):
    if not value:
        raise ValueError(reason)


def region(position):
    for label, (start, stop) in zip(("PAR1", "PAR2"), BOUNDS):
        if start <= position <= stop:
            return label
    return "nonPAR"


def published_keys(supplement):
    check(hashlib.sha256(supplement).hexdigest() == SOURCE_SHA, "Unexpected P213 supplement checksum")
    with zipfile.ZipFile(io.BytesIO(supplement)) as archive:
        workbook = archive.read("supptables_final.xlsm")
    with zipfile.ZipFile(io.BytesIO(workbook)) as source:
        strings = ET.fromstring(source.read("xl/sharedStrings.xml"))
        shared = ["".join(node.text or "" for node in si.findall(".//{*}t")) for si in strings.findall("{*}si")]
        sheets = ET.fromstring(source.read("xl/workbook.xml"))
        rels = ET.fromstring(source.read("xl/_rels/workbook.xml.rels"))
        paths = {rel.get("Id"): posixpath.normpath(posixpath.join("xl", rel.get("Target"))).lstrip("/")
                 for rel in rels}
        keys = []
        counts = collections.Counter()
        for sheet in sheets.findall(".//{*}sheet"):
            if sheet.get("name") not in ("Table18_PAR_eqtls", "Table19_nonPAR_eqtls"):
                continue
            reference = sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            selected = ET.fromstring(source.read(paths[reference]))
            for row in selected.findall(".//{*}row"):
                fields = {}
                for cell in row.findall("{*}c"):
                    value = cell.findtext("{*}v")
                    if value is not None:
                        col = re.match(r"[A-Z]+", cell.get("r")).group()
                        fields[col] = shared[int(value)] if cell.get("t") == "s" else value
                key = fields.get("C", "")
                if key.startswith("X:"):
                    _, pos, ref, alt = key.split(":")
                    reported = fields.get("U", fields.get("I"))
                    check(reported.startswith(region(int(pos))), "Reported region disagreement at " + key)
                    keys.append((int(pos), ref, alt))
                    counts[reported] += 1
    check(len(keys) == 269 and len(set(keys)) == 211, "Unexpected study association census")
    return keys, counts


def regions(keys):
    requested = [(position, position) for position, _, _ in keys]
    requested.extend((edge - 10000, edge + 10000) for bounds in BOUNDS for edge in bounds)
    merged = []
    for start, end in sorted(requested):
        if merged and start <= merged[-1][1] + 1:
            merged[-1][1] = max(end, merged[-1][1])
        else:
            merged.append([start, end])
    return merged


def fetch(url):
    with urllib.request.urlopen(url, timeout=90) as response:
        return response.read()


def select_reference(out, keys, reference):
    wanted = out / "regions.tsv"
    wanted.write_text("".join(f"X\t{lo}\t{hi}\n" for lo, hi in regions(keys)), encoding="utf-8")
    if reference == SOURCE_VCF:
        index = out / "source.tbi"
        index.write_bytes(fetch(reference + ".tbi"))
        check(hashlib.sha256(index.read_bytes()).hexdigest() == INDEX_SHA, "Unexpected public reference index")
        reference += "##idx##" + str(index.resolve())
    output = out / "phase3-X-slice.vcf.gz"
    subprocess.run(["bcftools", "view", "--no-version", "--regions-overlap", "0", "-R", str(wanted),
                    "-Oz", "-o", str(output), reference], check=True)
    return output


def make_fixture(out):
    path = out / "boundary.vcf"
    with path.open("w", encoding="utf-8", newline="\n") as output:
        output.write("##fileformat=VCFv4.2\n")
        output.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        output.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tboundary_sample\n")
        for boundary in (n for bounds in BOUNDS for n in bounds):
            for pos in (boundary - 1, boundary, boundary + 1):
                chrom = "23" if region(pos) == "nonPAR" else "25"
                output.write(f"{chrom}\t{pos}\tedge_{pos}\tA\tC\t.\tPASS\t.\tGT\t./.\n")
    return path


def records(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf8") as stream:
        return stream.read().splitlines()


def compare(jar, source, folder):
    split = folder / "split"
    joined = folder / "join"
    folder.mkdir()
    command = ["java", "-jar", str(jar), "michigan-imputation"]
    subprocess.run(command + ["split-x", "--vcf", str(source), "--build", "hg19", "--out", str(split),
                               "--no-config", "--no-log"], check=True)
    original = records(source)
    header = [r for r in original if r.startswith("#")]
    body = [r for r in original if not r.startswith("#")]
    n = len(header[-1].split("\t")) - 9
    if n == 2504:
        header_sha = hashlib.sha256(("\n".join(header) + "\n").encode("utf-8")).hexdigest()
        body_sha = hashlib.sha256(("\n".join(body) + "\n").encode("utf-8")).hexdigest()
        check(header_sha == "b6410bf1b4a9f20502b57b08feaab5940888622027d0b022e73ee21c0feeac49",
              "The selected Phase 3 reference header or sample order has changed")
        check(body_sha == "601ff8a89dc076ef3ecd9fea959c1f9d1143c175dd8938f7f084fda645ca6346",
              "Different measured Phase 3 records or genotype data")
    groups = collections.Counter()
    alleles = set()
    sides = {"par": [], "nonpar": []}
    for line in body:
        chrom, pos, _, ref, alts, _ = line.split("\t", 5)
        pos = int(pos)
        label = region(pos)
        sides["nonpar" if label == "nonPAR" else "par"].append(line)
        groups[label] += 1
        for alt in alts.split(","):
            alleles.add((pos, ref, alt))
    for side in sides:
        check(records(split / (side + ".vcf")) == header + sides[side], "Changed " + side + " records or header")
    subprocess.run(command + ["join-x", "--par", str(split / "par.vcf"), "--nonpar", str(split / "nonpar.vcf"),
                               "--build", "hg19", "--out", str(joined), "--no-config", "--no-log"], check=True)
    check(records(joined / "joined.vcf") == original, "Changed joined records or header")
    return {"samples": n, "records_by_region": dict(groups), "complete_rows_and_header_match": True}, alleles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path, help="New directory for source selection and comparisons")
    parser.add_argument("--supplement", type=Path, help="Local original mmc2.zip; default downloads from PMC")
    parser.add_argument("--reference", default=SOURCE_VCF, help="Source Phase 3 chromosome X VCF with tabix index")
    parser.add_argument("--slice", type=Path, help="Reuse an already selected full 2,504-person source slice")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    keys, counts = published_keys(args.supplement.read_bytes() if args.supplement else fetch(SUPPLEMENT))
    source = args.slice or select_reference(args.out, keys, args.reference)
    checked, measured = compare(args.jar, source, args.out / "phase3")
    check(checked["samples"] == 2504 and checked["records_by_region"] == {"PAR1": 934, "PAR2": 292, "nonPAR": 660},
          "Input differs from the measured Phase 3 selection")
    fixture, _ = compare(args.jar, make_fixture(args.out), args.out / "boundary")
    matched = set(keys) & measured
    check(len(matched) == 209 and sum(key in matched for key in keys) == 267, "Different reference allele overlap")
    summary = dict(published_associations=len(keys), published_groups=dict(counts), published_alleles=len(set(keys)),
                   exact_reference_alleles=len(matched), association_rows_with_reference_allele=sum(
                       key in matched for key in keys), phase3=checked, boundary_fixture=fixture)
    (args.out / "comparison.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
