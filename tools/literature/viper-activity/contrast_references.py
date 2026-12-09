"""Freeze or restore the nine untreated human profiles in GEO series GSE161368."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import urllib.request

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161368/"
SOURCES = {
    "metadata": ("matrix/GSE161368_series_matrix.txt.gz", 4835,
                 "7d6aabef0fad09bd066fe3346d6f4decf34fe9ad7bb188e668c2f3dcac1a1485"),
    "counts": ("suppl/GSE161368_raw_count_matrix.csv.gz", 3246047,
               "54b7b18602b698a8ccbc1035daa1b86e5414471f113809013b5ee4f6046d3727")}
STATES = {"HPAFII": "GLS", "PATU8988S": "GLS", "KP4": "MOS"}
EXPECTED = {"HPAFII": ["GSM4905468", "GSM4905469", "GSM4905470"],
            "KP4": ["GSM4905519", "GSM4905520", "GSM4905521"],
            "PATU8988S": ["GSM4905534", "GSM4905535", "GSM4905536"]}
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/viper-activity/P134/GSE161368-untreated/"
FILES = ("counts.tsv", "samples.tsv")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def compressed_table(name, delimiter):
    rel, size, digest = SOURCES[name]
    with urllib.request.urlopen(GEO + rel, timeout=60) as stream:
        data = stream.read(size + 1)
    if len(data) != size or sha(data) != digest:
        raise ValueError("GEO source changed: " + rel)
    return csv.reader(io.StringIO(gzip.decompress(data).decode("utf-8-sig")), delimiter=delimiter)


def select_samples():
    rows = list(compressed_table("metadata", "\t"))
    def field(name):
        result, = [r[1:] for r in rows if r and r[0] == name]
        return result
    titles = field("!Sample_title")
    accessions = field("!Sample_geo_accession")
    clinical = [r[1:] for r in rows if r and r[0] == "!Sample_characteristics_ch1"]
    selected = []
    for i, (title, accession) in enumerate(zip(titles, accessions, strict=True)):
        attrs = dict(col[i].split(": ", 1) for col in clinical)
        if attrs["treatment"].lower() == "untreated":
            line = attrs["cell line"]
            selected.append((accession, title, line, STATES[line]))
    for line, expected in EXPECTED.items():
        if [r[0] for r in selected if r[2] == line] != expected:
            raise ValueError("Unexpected untreated replicate accessions for " + line)
    if len(titles) != 69 or len(selected) != 9:
        raise ValueError("Unexpected series size or group composition")
    return selected


def project(folder):
    samples = select_samples()
    with (folder / "samples.tsv").open("x") as output:
        print("sample\tgeo_title\tcell_line\tgroup", file=output)
        for sample in samples:
            print(*sample, sep="\t", file=output)
    reader = compressed_table("counts", ",")
    header = next(reader)
    if len(set(header)) != len(header) or len(header) != 70 or header[0] != "Genes (entrez)":
        raise ValueError("Unexpected GEO count header")
    take = [header.index(title) for _, title, _, _ in samples]
    seen = set()
    zero = fractional = 0
    with (folder / "counts.tsv").open("x") as output:
        print("gene", *(s[0] for s in samples), sep="\t", file=output)
        for row in reader:
            ident = row[0]
            if not ident.isdigit() or ident in seen or len(row) != len(header):
                raise ValueError("Invalid or duplicate Entrez row " + ident)
            seen.add(ident)
            vals = [row[i] for i in take]
            nums = [float(v) for v in vals]
            if any(v < 0 or not math.isfinite(v) for v in nums):
                raise ValueError("Expected nonnegative finite estimated counts")
            fractional += sum(not v.is_integer() for v in nums)
            zero += int(all(v == 0 for v in nums))
            print(ident, *vals, sep="\t", file=output)
    if (len(seen), zero, fractional) != (25448, 7844, 44864):
        raise ValueError("Reference matrix changed")
    return dict(genes=len(seen), untreated=len(samples), zero_in_all_nine=zero,
                fractional_count_entries=fractional, samples=[r[0] for r in samples])


def read_object(uri, generation):
    return subprocess.check_output(["gcloud", "storage", "cat", f"{uri}#{generation}"])


def freeze(folder, manifest):
    stats = project(folder)
    objects = {}
    for name in FILES:
        path = folder / name
        data = path.read_bytes()
        uri = PREFIX + name
        proc = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri],
                              capture_output=True, text=True)
        if proc.returncode and "412" not in proc.stderr and "precondition" not in proc.stderr.lower():
            raise RuntimeError(proc.stderr)
        obj = json.loads(subprocess.check_output(
            ["gcloud", "storage", "objects", "describe", uri, "--format=json"]))
        gen = str(obj["generation"])
        if int(obj["size"]) != len(data) or read_object(uri, gen) != data:
            raise ValueError("Complete generation differs: " + uri)
        objects[name] = dict(uri=uri, generation=gen, bytes=len(data), sha256=sha(data),
                             crc32c=obj.get("crc32c_hash", obj.get("crc32c")), full_generation_readback=True)
    sources = {k: dict(url=GEO + rel, bytes=n, sha256=h) for k, (rel, n, h) in SOURCES.items()}
    with manifest.open("x") as output:
        json.dump(dict(paper="P134", accession="GSE161368", sources=sources,
                       selection=stats, objects=objects), output, indent=2)
        output.write("\n")


def restore(folder, manifest):
    report = json.loads(manifest.read_bytes())
    if set(report["objects"]) != set(FILES):
        raise ValueError("Unexpected reference manifest")
    for name, record in report["objects"].items():
        if record["uri"] != PREFIX + name or not str(record["generation"]).isdigit():
            raise ValueError("Unexpected reference location for " + name)
        data = read_object(record["uri"], record["generation"])
        if len(data) != record["bytes"] or sha(data) != record["sha256"]:
            raise ValueError("Checksum mismatch for " + name)
        with (folder / name).open("xb") as output:
            output.write(data)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["freeze", "restore"])
    p.add_argument("folder", type=Path)
    p.add_argument("manifest", type=Path)
    args = p.parse_args()
    args.folder.mkdir()
    (freeze if args.action == "freeze" else restore)(args.folder, args.manifest)
