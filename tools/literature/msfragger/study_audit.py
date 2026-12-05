"""Audit public MSFragger study outputs and the deposited protein-search database without running a search."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET

import openpyxl

from study_inputs import SUPPLEMENTS


ROOT = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/08/PXD066297/"
REPORT = ("combined_protein.tsv", "494c490166b3f0ef884a9214ea481f99f7a5d387b6dcb2e037ac6089ea93dfbe")
DATABASE = ("2023-04-10-decoys-uniprot_hum_proteome.fasta", "237d5c0d23923b5ee8e57b1a2528d82f203be63f1b628b7d802bb1c8a1c50034")
PAPERS = {"P027": "PMC12779559", "P038": "PMC13581589", "P133": "PMC12695660"}


def downloaded(url, expected):
    with urlopen(Request(url, headers={"Accept-Encoding": "identity"}), timeout=120) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("Original release bytes changed: " + url)
    return data


def paper_roles(xml_root):
    roles = {}
    for paper, pmc in PAPERS.items():
        original = gzip.decompress((xml_root / (pmc + ".xml.gz")).read_bytes())
        document = ET.fromstring(original)
        methods = []
        for section in document.iter("sec"):
            title = section.findtext("title") or ""
            for p in section.findall("p"):
                t = " ".join("".join(p.itertext()).split())
                if "MSFragger" in t or paper == "P038" and "three phosphopeptides" in t:
                    methods.append(dict(section=title, paragraph_sha256=hashlib.sha256(t.encode()).hexdigest(),
                                        program="MSFragger" if "MSFragger" in t else "Sequest within Proteome Discoverer"))
        roles[paper] = dict(pmc=pmc, original_xml_sha256=hashlib.sha256(original).hexdigest(), methods=methods)
    if [len(roles[k]["methods"]) for k in PAPERS] != [1, 2, 1]:
        raise ValueError("Changed source-method population.")
    return roles


def p027():
    url, sha = SUPPLEMENTS["P027"]
    book = openpyxl.load_workbook(io.BytesIO(downloaded(url, sha)), read_only=True, data_only=True)
    sheet = book["CAAP1 IP-MS"]
    title, header, *values = sheet.values
    if "Supplementary Table 4" not in title[0] or header[-2:] != ("Control", "3xHA-CAAP1"):
        raise ValueError("Unexpected CAAP1 release table.")
    rows = [dict(zip(header, row)) for row in values]
    genes = {"AKAP17A": "AKAP17A", "ZC3H14": "MSUT2", "RTCB": "RTCB"}
    hits = {}
    for r in rows:
        for col in ("Control", "3xHA-CAAP1"):
            if not isinstance(r[col], int) or r[col] < 0:
                raise ValueError("Invalid published peptide count.")
        if r["Gene"] in genes:
            gene = r["Gene"]
            if gene in hits:
                raise ValueError("Ambiguous candidate gene.")
            hits[gene] = dict(paper_label=genes[gene], accession=r["Protein ID"], control=r["Control"], caap1=r["3xHA-CAAP1"])
    if set(hits) != set(genes):
        raise ValueError("Missing candidate in the public CAAP1 table.")
    return dict(source_url=url, sha256=sha, protein_rows=len(rows), distinct_accessions=len({r["Protein ID"] for r in rows}),
                nonzero_control=sum(r["Control"] > 0 for r in rows), nonzero_caap1=sum(r["3xHA-CAAP1"] > 0 for r in rows),
                candidates=hits, scope="Protein-level peptide-count table following the MSFragger search and PeptideProphet filtering.")


def p038():
    url, sha = SUPPLEMENTS["P038"]
    workbook = openpyxl.load_workbook(io.BytesIO(downloaded(url, sha)), read_only=True, data_only=True)
    guide = " ".join(str(c) for r in workbook["Guide"].values for c in r if c is not None)
    if "Panels g, j, k, l are blots or the phospho-site model." not in guide:
        raise ValueError("Figure 2 source guide changed.")
    return dict(source_url=url, sha256=sha, released_sheets=workbook.sheetnames,
                gel_search="All acquired gel CID spectra were searched against human SwissProt by MSFragger.",
                other_search="The three reported phosphopeptides belong to the on-bead Sequest/Proteome Discoverer workflow.",
                endpoint="The Figure 2 source workbook classifies panel j as a model. It supplies no gel spectra or gel peptide-spectrum-match table.")


def raw_signature(meta):
    name = meta["fileName"]
    with urlopen(Request(ROOT + name, headers={"Range": "bytes=0-127", "Accept-Encoding": "identity"}), timeout=90) as r:
        if r.status != 206 or r.headers.get("Content-Range") != f'bytes 0-127/{meta["fileSizeBytes"]}':
            raise ValueError("Unexpected raw range or file size: " + name)
        data = r.read(129)
    if len(data) != 128 or not data.startswith(b"\x01\xa1" + "Finnigan".encode("utf-16le")):
        raise ValueError("Thermo raw signature missing: " + name)
    return dict(name=name, bytes=meta["fileSizeBytes"], url=ROOT+name, first_128_sha256=hashlib.sha256(data).hexdigest())


def p133(pride):
    rows = pride["records"]
    if pride["path"] != "projects/PXD066297/files" or pride["truncated"] or len(rows) != 8:
        raise ValueError("Expected the complete eight-file PXD066297 public inventory.")
    by_name = {r["fileName"]:r for r in rows}
    names = [f"P20230726-{i:02}.raw" for i in range(7, 13)]
    if set(by_name) != set(names + [REPORT[0], DATABASE[0]]):
        raise ValueError("PXD066297 deposit changed.")
    with ThreadPoolExecutor(4) as pool:
        raw = list(pool.map(raw_signature, [by_name[n] for n in names]))
    manifest = downloaded(ROOT + DATABASE[0], DATABASE[1]).decode("utf-8").splitlines()
    record_types = Counter(line.split("\t", 1)[0] for line in manifest if line)
    if any(line.startswith(">") for line in manifest) or not {"MTD", "FMH", "FME"} <= record_types.keys():
        raise ValueError("The deposited database differs from the observed non-FASTA submission manifest.")
    report = list(csv.DictReader(io.StringIO(downloaded(ROOT + REPORT[0], REPORT[1]).decode()), delimiter="\t"))
    counts = {}
    for metric in ("Spectral Count", "Unique Spectral Count", "Total Spectral Count"):
        different = 0
        sample_totals = [0] * 6
        for r in report:
            observed = [int(r[f"{i} {metric}"]) for i in range(7, 13)]
            if min(observed) < 0:
                raise ValueError("Negative reported spectrum count.")
            different += sum(observed) != int(r["Combined "+metric])
            sample_totals = [x+y for x,y in zip(sample_totals,observed)]
        counts[metric] = dict(rows_disagreeing_with_published_combined_count=different, sample_order=names,
                              sample_totals=sample_totals)
    return dict(accession="PXD066297", inventory_files=len(rows), raw_file_signatures=raw,
                raw_total_bytes=sum(r["bytes"] for r in raw), raw_scope="Verified headers and reported sizes. No spectra were searched.",
                submitted_database=dict(file=DATABASE[0], sha256=DATABASE[1], bytes=by_name[DATABASE[0]]["fileSizeBytes"],
                    lines=len(manifest), fasta_headers=0, record_types=record_types, usable_for_search=False,
                    finding="PRIDE submission metadata from a different named study. This file contains no reference sequence."),
                report=dict(file=REPORT[0], sha256=REPORT[1], protein_groups=len(report), sample_count_checks=counts,
                    proteins_with_indistinguishable_accessions=sum(bool(r["Indistinguishable Proteins"].strip()) for r in report),
                    scope="Arithmetic consistency of the deposited report; protein groups and spectral counts originate downstream of the database search."))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jats_directory", type=Path)
    parser.add_argument("pride_files", type=Path, help="Complete file-inventory JSON returned by the PRIDE Archive skill.")
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error("Choose a fresh receipt.")
    record = dict(source_roles=paper_roles(args.jats_directory), P027=p027(), P038=p038(),
                  P133=p133(json.loads(args.pride_files.read_bytes())))
    with args.receipt.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(record,f,indent=2)
        f.write("\n")
