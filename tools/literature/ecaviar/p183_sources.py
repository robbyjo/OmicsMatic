"""Verify the published brain QTL method, Figure S6 and the accompanying workbook."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import sys
from urllib.request import urlopen

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12824624.1/"
DOI = "10.1016/j.ajhg.2025.11.012"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/ecaviar/P183-brain-v1/"
FILES = {
    "mmc1.pdf": (5812966, "7813b19d4b23a038f598fabf35c45eb9044f12695a5d34c0922f746e447fc72e"),
    "mmc2.xlsx": (952108, "eaf581e1bedb4e451610a9d96a235564b80e2b92d73e47f98589b06a9d033e70"),
}
REVISION = "532bb9334753e4c753ca92c5d8afb34ec6215a97"


def inspect_originals(directory, archive):
    def check(name):
        path = directory / name
        expected_size, expected_sha = FILES[name]
        if path.exists():
            data = path.read_bytes()
        else:
            with urlopen(BASE + name, timeout=90) as source:
                data = source.read()
        if (len(data), hashlib.sha256(data).hexdigest()) != (expected_size, expected_sha):
            raise ValueError("Public supplemental source differs: " + name)
        if not path.exists():
            with path.open("xb") as stream:
                stream.write(data)
        row = dict(file=name, source=BASE+name, bytes=expected_size, sha256=expected_sha)
        if archive:
            sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
            from pinned_reference import mirror_original
            return mirror_original(path, name, row, PREFIX)
        return row
    return list(ThreadPoolExecutor(2).map(check, FILES))


def author_code():
    repo = "LiChen1990/lncRNA_circRNA_eQTL"
    url = f"https://api.github.com/repos/{repo}/git/trees/{REVISION}?recursive=1"
    with urlopen(url, timeout=45) as response:
        tree = json.load(response)
    if tree["sha"] != REVISION or tree.get("truncated"):
        raise ValueError("Incomplete author repository tree")

    def inspect(entry):
        path = entry["path"]
        url = f"https://raw.githubusercontent.com/{repo}/{REVISION}/{path}"
        with urlopen(url, timeout=45) as source:
            data = source.read()
        git_blob = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        if len(data) != entry["size"] or git_blob != entry["sha"]:
            raise ValueError("Author file differs: " + path)
        return dict(file=path, git_blob=git_blob, sha256=hashlib.sha256(data).hexdigest(),
                    ecaviar_or_clpp_lines=[n for n, line in enumerate(data.splitlines(), 1)
                                           if re.search(rb"ecaviar|\bclpp\b", line, re.I)])
    files = [row for row in tree["tree"] if row["type"] == "blob" and Path(row["path"]).suffix.lower() in (".r", ".txt", ".md")]
    return list(ThreadPoolExecutor(4).map(inspect, files))


def study(directory, objects):
    from pypdf import PdfReader
    from openpyxl import load_workbook

    report = PdfReader(directory / "mmc1.pdf")
    method = " ".join(report.pages[21].extract_text().split())
    for term in ("default K = 2", "±1 Mb; 2 Mb total", "hg19", "effect alleles aligned",
                 "fewer than 10", "10,000 unrelated European-ancestry", "UK Biobank",
                 "intersection of the two credible sets", "per-locus maximum CLPP"):
        if term not in method:
            raise ValueError("Missing supplemental method anchor: " + term)
    picture = report.pages[10]["/Resources"]["/XObject"]["/X1"]
    if (picture["/Width"], picture["/Height"]) != (4928, 7435):
        raise ValueError("Figure S6 image differs")
    # Values transcribed from the category labels in the rendered, SHA-pinned figure.
    populations = [
        ("D", "lncRNA eQTL", "PCG eQTL", 151092, 75951, 783),
        ("E", "lncRNA eQTL", "PCG sQTL", 15886, 7943, 97),
        ("G", "circRNA eQTL", "PCG eQTL", 5324, 2662, 356),
        ("H", "circRNA eQTL", "PCG sQTL", 6850, 3425, 512),
    ]
    panels = [dict(panel=p, first_trait=a, second_trait=b, all=n, max=m, overlap=k)
              for p, a, b, n, m, k in populations]
    workbook = load_workbook(directory / "mmc2.xlsx", read_only=True, data_only=True)
    sheets = {}
    try:
        for sheet in workbook:
            matches = []
            for row in sheet.iter_rows():
                matches.extend(cell.coordinate for cell in row if isinstance(cell.value, str) and
                               re.search(r"eCAVIAR|\bCLPP\b", cell.value, re.I))
            sheets[sheet.title] = dict(rows=sheet.max_row, ecaviar_or_clpp_cells=matches)
    finally:
        workbook.close()
    scripts = author_code()
    return dict(paper="P183", doi=DOI, originals=objects, supplement_methods_pdf_page=22,
                figure_pdf_page=11, caption_continues_on_pdf_page=12,
                genome_build="hg19", minimum_intersecting_variants=10, maximum_causal_variants=2,
                window_bp_each_side=1000000, ld_reference="10,000 unrelated European-ancestry UK Biobank participants",
                figure_s6_category_counts=panels, counts_provenance="Visual transcription of the printed axis labels.",
                workbook=sheets, author_code_revision=REVISION, author_public_text_files=scripts,
                historical_replay="Requires per-pair signed statistics and the original matching LD matrices. The published panel counts are descriptive targets.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--archive-only", action="store_true", help="Archive only the two verified public source objects.")
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error("Select a new receipt path")
    args.directory.mkdir(parents=True, exist_ok=True)
    originals = inspect_originals(args.directory, args.archive_only)
    data = dict(paper="P183", doi=DOI, objects=originals) if args.archive_only else study(args.directory, originals)
    with args.receipt.open("x", encoding="utf-8", newline="\n") as output:
        json.dump(data, output, indent=2)
        output.write("\n")
