"""Verify the P027 IP–MS table and the P133 FragPipe report, sample annotations and figure workbook."""
import argparse
from collections import Counter
import csv
import hashlib
from itertools import permutations
import json
import math
from pathlib import Path, PureWindowsPath
import statistics
from urllib.request import urlopen
import xml.etree.ElementTree as ET

import openpyxl


ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "docs/literature"
PRIDE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/08/PXD066297/"
ANNOTATION = "PXD066297_community_annotated.sdrf.tsv"
SUBMISSION = "submission.px_1"
DATABASE = "2023-04-10-decoys-uniprot_hum_proteome.fasta"


def read_json(path):
    return json.loads(path.read_bytes())


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sources():
    ma = read_json(DATA / "metaboanalyst-proteomics/REFERENCE-GCS.json")
    refs = {name: (ma[name]["upstream"], ma[name]["sha256"]) for name in ("p133.xlsx", "combined_protein.tsv")}
    caap = next(q for q in read_json(DATA / "msfragger/REFERENCE-GCS.json")["objects"] if q["study"] == "P027")
    refs["p027.xlsx"] = (caap["source_url"], caap["sha256"])
    for name, sha in ((ANNOTATION, "728058755d8499c5a35d40a68b59434063cd43ee89c5a6647b57ad40f44ec61a"),
                      (SUBMISSION, "0229bbb501b49960ad5b599122e9b89b8bc39344663f343d4de4df308e460bf7"),
                      (DATABASE, "237d5c0d23923b5ee8e57b1a2528d82f203be63f1b628b7d802bb1c8a1c50034")):
        refs[name] = (PRIDE + name, sha)
    for paper in read_json(DATA / "omics-2023-2026/papers.json"):
        if paper["paper_id"] in {"P027", "P133"}:
            refs[paper["paper_id"] + ".xml"] = (paper["xml_url"], paper["xml_sha256"])
    return refs


def verify_sources(directory, fetch):
    if fetch:
        directory.mkdir(parents=True, exist_ok=True)
    verified = {}
    for name, (url, expected) in sources().items():
        path = directory / name
        if path.exists():
            data = path.read_bytes()
        elif fetch:
            with urlopen(url, timeout=120) as response:
                data = response.read()
            if digest(data) != expected:
                raise ValueError("Source changed: " + url)
            with path.open("xb") as output:
                output.write(data)
        else:
            raise FileNotFoundError("Restore this source or pass --fetch: " + str(path))
        if digest(data) != expected:
            raise ValueError("Unexpected contents: " + str(path))
        verified[name] = dict(source=url, sha256=expected, bytes=len(data))
    return verified


def methods(directory):
    catalog = read_json(DATA / "omics-2023-2026/papers.json")
    results = {}
    for paper in (p for p in catalog if p["paper_id"] in {"P027", "P133"}):
        use, = [q for q in paper["tools"] if q["tool_id"] == "fragpipe"]
        tree = ET.parse(directory / (paper["paper_id"] + ".xml"))
        matched = []
        for section in tree.iter("sec"):
            for p in section.findall("p"):
                text = " ".join("".join(p.itertext()).split())
                if "fragpipe" in text.lower():
                    matched.append((section.findtext("title"), digest(text.encode("utf-8"))))
        section, sha = matched[0]
        if len(matched) != 1 or sha != use["evidence_paragraph_sha256"] or not use["evidence_section"].endswith(section):
            raise ValueError("Unexpected FragPipe source paragraph for " + paper["paper_id"])
        results[paper["paper_id"]] = dict(doi=paper["doi"], version=use["version_reported_near_name"],
                                         section=section, paragraph_sha256=sha, xml_sha256=paper["xml_sha256"])
    return results


def p027(directory):
    book = openpyxl.load_workbook(directory / "p027.xlsx", read_only=True, data_only=True)
    try:
        title, header, *values = book["CAAP1 IP-MS"].values
    finally:
        book.close()
    if "Supplementary Table 4" not in title[0] or header[-2:] != ("Control", "3xHA-CAAP1"):
        raise ValueError("Unexpected P027 supplement")
    rows = [dict(zip(header, x)) for x in values]
    counts = ("Control", "3xHA-CAAP1")
    if any(type(r[c]) is not int or r[c] < 0 for r in rows for c in counts):
        raise ValueError("Invalid published count")
    return {"protein_rows": len(rows), "accessions": len({r["Protein ID"] for r in rows}),
            "with_nonzero_counts": {c: sum(r[c] > 0 for r in rows) for c in counts},
            "both_nonzero": sum(all(r[c] > 0 for c in counts) for r in rows),
            "selected_counts": {r["Gene"]: {"accession": r["Protein ID"], **{c: r[c] for c in counts}}
                                for r in rows if r["Gene"] in {"AKAP17A", "ZC3H14", "RTCB"}}}


MEASURES = {"intensity": "Intensity", "maxlfq": "MaxLFQ Intensity", "spectral-count": "Spectral Count",
            "unique-spectral-count": "Unique Spectral Count", "total-spectral-count": "Total Spectral Count"}
SAMPLES = ["10", "11", "12", "7", "8", "9"]


def encode_rows(rows):
    return "".join("\t".join(row) + "\n" for row in rows).encode("utf-8")


def projection_result(expected, actual=None):
    if actual is not None and actual.read_bytes() != expected:
        raise ValueError("Packaged output disagrees with projection: " + str(actual))
    return {"sha256": digest(expected), "bytes": len(expected)}


def project(rows, check):
    results = {}
    for measure, suffix in MEASURES.items():
        cols = [f"{sample} {suffix}" for sample in SAMPLES]
        if [c for c in rows[0] if c in cols] != cols:
            raise ValueError("Unexpected P133 experiment columns or order for " + suffix)
        values = [[row[c] for c in cols] for row in rows]
        matrix = encode_rows([["Protein", *SAMPLES]] + [[row["Protein"], *v] for row, v in zip(rows, values)])
        result = projection_result(matrix, check / measure / "matrix.tsv" if check else None)
        result["cells"] = sum(map(len, values))
        result["zero_cells"] = sum(float(x) == 0 for v in values for x in v)
        if suffix.endswith("Count"):
            result["combined_count_mismatches"] = sum(
                sum(map(int, v)) != int(row["Combined " + suffix]) for row, v in zip(rows, values))
            if check:
                discrepancy = check / measure / "count-discrepancies.tsv"
                if discrepancy.read_text(encoding="utf-8").splitlines() != [
                        "input_row\tProtein\tcombined_reported\tsample_sum\treason"]:
                    raise ValueError("Unexpected discrepancies for " + measure)
        results[measure] = result
    cols = ["Protein", "Protein ID", "Gene", "Indistinguishable Proteins"]
    groups = encode_rows([["input_row", *cols]] + [[str(i), *[row[c] for c in cols]] for i, row in enumerate(rows, 1)])
    for measure in MEASURES:
        projection_result(groups, check / measure / "protein-groups.tsv" if check else None)
    return {"groups": len(rows), "distinct_protein_keys": len({r["Protein"] for r in rows}),
            "indistinguishable_protein_groups": sum(bool(r[cols[-1]]) for r in rows),
            "sample_column_order": SAMPLES, "annotations": projection_result(groups), "measures": results}


def standardized(values):
    mean = statistics.mean(values)
    centered = [v - mean for v in values]
    norm = math.sqrt(sum(x*x for x in centered))
    return [x/norm for x in centered] if norm else None


def compare_columns(report, norm_rows, suffix, community):
    counts = Counter(r["Gene"] for r in report)
    figure_counts = Counter(r[0] for r in norm_rows)
    figure = {r[0]: list(map(float, r[1:7])) for r in norm_rows if len(r) == 7 and figure_counts[r[0]] == 1}
    sample_names = sorted(SAMPLES, key=int)
    covariance = [[0.0]*6 for _ in sample_names]
    used = 0
    for row in report:
        gene = row["Gene"]
        if not gene or gene not in figure or counts[gene] != 1:
            continue
        values = [float(row[s + " " + suffix]) for s in sample_names]
        if min(values) <= 0:
            continue
        a = standardized([math.log2(x) for x in values])
        b = standardized(figure[gene])
        if a is None or b is None:
            continue
        used += 1
        for i in range(6):
            for j in range(6):
                covariance[i][j] += a[i]*b[j]

    # Each row contributes one Pearson correlation, irrespective of its protein's abundance.
    ranked = sorted([(sum(covariance[i][j] for i, j in enumerate(order))/used, order)
                     for order in permutations(range(6))], reverse=True)

    def describe(item):
        score, order = item
        return {"mean_within_gene_pearson": score,
                "workbook_column_to_pride_run": [sample_names[order.index(i)] for i in range(6)]}
    assignments = [describe(item) for item in ranked]
    community_rank = next(i for i, a in enumerate(assignments, 1) if a["workbook_column_to_pride_run"] == community)
    return {"genes": used, "source_gene_labels_shared_unique": len(set(figure) & {g for g, n in counts.items() if g and n == 1}),
            "permutations": len(ranked), "best": assignments[0], "second": assignments[1],
            "community_sdrf": dict(rank=community_rank, **assignments[community_rank - 1])}


def inventory(directory):
    submission = (directory / SUBMISSION).read_text(encoding="utf-8").splitlines()
    records = [line.split("\t") for line in submission if line.startswith("FME\t")]
    names = {PureWindowsPath(fields[3]).name: fields[2] for fields in records}
    api = read_json(DATA / "msfragger/PRIDE-FILES.json")
    if set(names) != {r["fileName"] for r in api["records"]}:
        raise ValueError("PRIDE archived API files and submission manifest disagree")
    raw = sorted(n for n in names if names[n] == "RAW")
    wrong = (directory / DATABASE).read_text(encoding="utf-8").splitlines()
    with (directory / ANNOTATION).open(encoding="utf-8", newline="") as f:
        sdrf = list(csv.DictReader(f, delimiter="\t"))
    sample_info = []
    for r in sdrf:
        file = r["comment[data file]"]
        run = str(int(Path(file).stem.split("-")[-1]))
        sample_info.append(dict(file=file, run=run, treatment=r["characteristics[treatment]"],
                                biological_replicate=int(r["characteristics[biological replicate]"])))
    if sorted(r["file"] for r in sample_info) != raw:
        raise ValueError("SDRF and deposited RAW filenames disagree")
    by_group = sorted(sample_info, key=lambda r: (r["treatment"], r["biological_replicate"]))
    if [r["treatment"] for r in by_group] != ["sgCTRL"] * 3 + ["sgPTGES3"] * 3:
        raise ValueError("Unexpected treatment labels")
    return {"submission_type": next(l.split("\t")[2] for l in submission if l.startswith("MTD\tsubmission_type\t")),
            "original_files": names, "community_sdrf_version": sdrf[0]["comment[sdrf version]"],
            "community_sdrf_annotator": sdrf[0]["comment[sdrf annotation tool]"], "community_sample_assignment": by_group,
            "database_contents": {"fasta_headers": sum(l.startswith(">") for l in wrong),
                                  "project_title": next(l.split("\t")[2] for l in wrong if l.startswith("MTD\tproject_title\t"))}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sources", type=Path)
    parser.add_argument("result", type=Path, help="New output JSON")
    parser.add_argument("--fetch", action="store_true", help="Recover missing public files from checksum-pinned sources")
    parser.add_argument("--compare", type=Path, help="Parent of protein-matrix output directories named by measure")
    args = parser.parse_args()
    files = verify_sources(args.sources, args.fetch)
    records = inventory(args.sources)
    with (args.sources / "combined_protein.tsv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    book = openpyxl.load_workbook(args.sources / "p133.xlsx", read_only=True, data_only=True)
    try:
        norm_header, treatments, *normalized = book["Proteomics data normalized"].values
        _, *fig = book["Fig.3A"].values
    finally:
        book.close()
    if list(treatments[1:]) != ["Control"]*3 + ["PTGES3_KD"]*3:
        raise ValueError("Unexpected author treatment labels")
    assigned = [s["run"] for s in records["community_sample_assignment"]]
    figures = {"normalized_rows": len(normalized), "figure3a_rows": len(fig),
               "normalized_column_headers": list(norm_header[1:]), "author_treatment_labels": list(treatments[1:]),
               "absent_from_figure3a": sorted({r[0] for r in normalized} - {r[0] for r in fig}),
               "sample_permutations": {suffix:compare_columns(rows, normalized, suffix, assigned)
                                       for suffix in ("Intensity", "MaxLFQ Intensity")}}
    result = {"methods": methods(args.sources), "inputs": files, "P027": p027(args.sources),
              "P133": {"deposit": records, "report": project(rows, args.compare), "figure": figures},
              "upstream_search": "skipped; licensed MSFragger unavailable and the deposited FASTA is a different study's metadata",
              "java_products_compared": args.compare is not None}
    with args.result.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(result, f, ensure_ascii=False, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
