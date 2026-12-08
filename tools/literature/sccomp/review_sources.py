"""Reconstruct the measured GSE120575 composition and check primary Table S1."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

SOURCES = {
    "S1.xlsx": "https://ars.els-cdn.com/content/image/1-s2.0-S0092867418313941-mmc1.xlsx",
    "patient.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE120nnn/GSE120575/suppl/GSE120575_patient_ID_single_cells.txt.gz",
    "method.R": "https://raw.githubusercontent.com/MangiolaLaboratory/sccomp/84d9689d30927c151c00892b7c42816c9c60a0f9/dev/data_integration/estimate_datasets_and_save.R",
}
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def sheet(book, shared, n):
    tree = ET.fromstring(book.read(f"xl/worksheets/sheet{n}.xml"))
    rows = []
    for row in tree.iter(NS + "row"):
        values = {}
        for cell in row.iter(NS + "c"):
            raw = cell.find(NS + "v")
            if raw is not None:
                col = re.match("[A-Z]+", cell.attrib["r"])[0]
                values[col] = shared[int(raw.text)] if cell.get("t") == "s" else raw.text
        if values:
            rows.append(values)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    refs, out = args.root / "refs", args.root / "derived"
    for path in (refs, out):
        path.mkdir(exist_ok=True, parents=True)
    for name, url in SOURCES.items():
        path = refs / name
        if not path.exists():
            with urllib.request.urlopen(url, timeout=90) as response:
                path.write_bytes(response.read())
    script = (refs / "method.R").read_text()
    assert "GSE120575_melanoma" in script and "formula = ~ time" in script
    with gzip.open(refs / "patient.txt.gz", "rt", encoding="latin-1", newline="") as handle:
        meta = {}
        for fields in csv.reader(handle, delimiter="\t"):
            if fields and re.fullmatch(r"Sample \d+", fields[0].strip()):
                cell, visit = fields[1], fields[4]
                assert cell not in meta
                meta[cell] = visit
    with zipfile.ZipFile(refs / "S1.xlsx") as book:
        shared = ["".join(x.text or "" for x in e.iter(NS + "t"))
                  for e in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        patients = sheet(book, shared, 3)
        mapping = {row["B"].strip(): row["A"].strip() for row in patients[1:]}
        clusters = sheet(book, shared, 5)
        assert clusters[0] == {"A":"Cell Name", "B":"Cluster number"}
        assignments = {row["A"]: "G" + row["B"] for row in clusters[1:]}
        assert len(assignments) == len(clusters) - 1
        ref = sheet(book, shared, 6)
    # The deposits suffix 991 cells differently. Match only unequivocal specimen identities.
    # A repeated well/plate/library prefix can label more than one cell from the same specimen.
    base = lambda s: tuple(s.split("_")[:3])
    sample_prefix = collections.defaultdict(set)
    for cell, sample in meta.items():
        sample_prefix[base(cell)].add(sample)
    assert collections.Counter(map(base,assignments)) == collections.Counter(map(base,meta))
    suffix_differences = 0
    all_counts = collections.Counter()
    counts = collections.Counter()
    enriched = {cell for cell in meta if cell.lower().endswith("_enriched")}
    # All exact-name misses are the enrichment-sorted population in the GEO deposit.
    assert meta.keys() - assignments.keys() == enriched
    for cell, group in assignments.items():
        if cell in meta:
            sample = meta[cell]
        else:
            matches = sample_prefix[base(cell)]
            assert len(matches) == 1, (cell,matches)
            sample = next(iter(matches))
            suffix_differences += 1
        all_counts[sample,group] += 1
        if cell in meta:
            counts[sample,group] += 1
    groups = sorted(set(assignments.values()), key=lambda name: int(name[1:]))
    full_samples = sorted(set(meta.values()))
    encoded = collections.Counter(sample for cell,sample in meta.items() if cell not in enriched)
    assert set(mapping) == set(full_samples)
    ref_samples = {col: value.strip() for col, value in ref[0].items() if col != "A"}
    assert set(ref_samples.values()) == set(full_samples)
    deltas, all_deltas = [], []
    all_totals = collections.Counter(meta.values())
    for row in ref[1:]:
        if row.get("A") not in groups:
            continue
        for col, sample in ref_samples.items():
            p = 100 * counts[sample,row["A"]] / encoded[sample]
            deltas.append(abs(float(row[col]) - p))
            all_deltas.append(abs(float(row[col]) - 100*all_counts[sample,row["A"]] / all_totals[sample]))
    assert len(deltas) == len(full_samples) * len(groups)
    assert max(deltas) < 1e-11, max(deltas)
    for filename, panel in [("input-counts.tsv", counts), ("all-cells.tsv", all_counts)]:
        with (out / filename).open("w") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample","cell_group","count","time","donor"])
            for sample in full_samples:
                time = sample.split("_")[0]
                assert time in {"Pre","Post"}
                for group in groups:
                    writer.writerow([sample,group,panel[sample,group],time,mapping[sample]])
    visits = collections.Counter(s.split("_")[0] for s in full_samples)
    people = {v: {mapping[s] for s in full_samples if s.startswith(v+"_")} for v in visits}
    data = dict(status="PASS",source_paper="10.1016/j.cell.2018.10.038", method_paper="10.1073/pnas.2203828120",
        original_design="~ time", deposited_cells=len(assignments), primary_unenriched_cells=sum(counts.values()), enrichment_sorted_cells=len(enriched), enriched_included_sensitivity_equal_percentages=sum(d<1e-10 for d in all_deltas), enriched_included_sensitivity_max_difference_pp=max(all_deltas), samples=len(full_samples), cell_suffix_differences_resolved_to_unique_specimen=suffix_differences, donors=len(set(mapping.values())),
        sample_visits=visits,donors_measured_both_visits=len(set.intersection(*people.values())),
        measured_groups=len(groups),matched_published_percentages=len(deltas),maximum_percentage_point_delta=max(deltas),
        explicit_zero_counts=sum(counts[s,g]==0 for s in full_samples for g in groups),
        checks={name:dict(url=url,bytes=(refs/name).stat().st_size,sha256=hashlib.sha256((refs/name).read_bytes()).hexdigest()) for name,url in SOURCES.items()},
        scope="Measured cluster assignments and specimen annotations from the original melanoma study. The sccomp methods analysis labels time as the contrast. A new sccomp 2.0.0 fit is an independent reanalysis.")
    (args.root / "REVIEW-PUBLISHED.json").write_text(json.dumps(data,indent=2)+"\n")
    print(json.dumps({k:v for k,v in data.items() if k!="checks"}))


if __name__ == "__main__":
    main()
