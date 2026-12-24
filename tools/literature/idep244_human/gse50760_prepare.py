"""Prepare the paired GSE50760 design from public GEO metadata and NCBI integer counts."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re

COUNTS = "GSE50760_raw_counts_GRCh38.p13_NCBI.tsv.gz"
MATRIX = "GSE50760_series_matrix.txt.gz"
SOFT = "GSE50760_family.soft.gz"
SHA = {COUNTS: "ffa68762e84954bd038fda10c408b0eecc0ba725f181dd15c8dbcbbfc44ebeb1",
       MATRIX: "80dfa9ffa22713197af8151aefe21ce95b4ad2380ea13bc43d594b634128c741",
       SOFT: "2e8207a7820d2fffb0f9209e5da9cf2e4ccb8d48dc34e6d18da9a87fd08aeb68"}
TISSUE = {"normal colon": ("Normal", "2"), "primary colorectal cancer": ("Primary", "1"),
          "metastasized cancer": ("Metastasis", "3")}


def generate(inputs, out):
    for name, expected in SHA.items():
        with (inputs / name).open("rb") as f:
            assert hashlib.file_digest(f, "sha256").hexdigest() == expected, name
    with gzip.open(inputs / MATRIX, "rt") as f:
        records = {row[0]: row[1:] for row in csv.reader(f, delimiter="\t")
                   if len(row) > 1 and row[0].startswith("!Sample_")}
    # Check the independent GEO family record before deriving patient and tissue labels.
    family = {}
    current = None
    with gzip.open(inputs / SOFT, "rt") as f:
        for line in f:
            key, sep, value = line.rstrip("\r\n").partition(" = ")
            if not sep:
                continue
            if key == "^SAMPLE":
                current = family[value] = {}
            if current is not None and key in {"!Sample_title", "!Sample_source_name_ch1"}:
                current[key] = value
    columns = []
    for gsm, name, source in zip(records["!Sample_geo_accession"], records["!Sample_title"],
                                 records["!Sample_source_name_ch1"], strict=True):
        assert family[gsm] == {"!Sample_title": name, "!Sample_source_name_ch1": source}
        tissue, suffix = TISSUE[source]
        match = re.fullmatch(re.escape(source) + r" AMC_(\d+)-(\d+)", name)
        assert match and match[2] == suffix, name
        patient = "P" + match[1].zfill(2)
        columns.append((gsm, f"{tissue}_Rep{match[1]}", tissue, patient, name))
    assert len(columns) == len(family) == 54
    patients = sorted({p for _, _, _, p, _ in columns})
    assert len(patients) == 18
    assert {(t, p) for _, _, t, p, _ in columns} == {(t, p) for t, _ in TISSUE.values() for p in patients}
    out.mkdir(exist_ok=False)
    with (out / "samples.tsv").open("w", newline="", encoding="utf8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["GSM", "sample", "Tissue", "Patient", "GEO_title"])
        w.writerows(columns)
    samples = [s for _, s, _, _, _ in columns]
    for name, block in [("paired", True), ("tissue-only", False)]:
        with (out / (name + ".csv")).open("w", newline="", encoding="utf8") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["Factor", *samples])
            w.writerow(["Tissue", *(t for _, _, t, _, _ in columns)])
            if block:
                w.writerow(["Patient", *(p for _, _, _, p, _ in columns)])
        request = {
            "schema": 2, "profile": "original-idep244-shiny-r461-windows",
            "operation": "counts-differential-expression",
            "expression": str((out/"counts.csv").resolve()), "design": str((out/(name+".csv")).resolve()),
            "load": {"max_group_name_length": 30}, "mapping": {"mode":"disabled","multiple_map":"max_sd"},
            "preprocess": {"missing_value":"geneMedian","min_counts":0.5,"n_min_samples_count":1,
                           "counts_transform":1,"counts_log_start":4},
            "analysis": {"fdr":0.05,"min_fold_change":2,"factors":["Tissue"],
                         "comparisons":["Tissue: PRIMARY vs. NORMAL","Tissue: METASTASIS vs. NORMAL",
                                        "Tissue: METASTASIS vs. PRIMARY"],
                         "interactions":None,"block_factors":["Patient"] if block else None,
                         "reference_levels":["Tissue:NORMAL"],"threshold_wald_test":False,"independent_filtering":True},
            "rng":{"kind":["Mersenne-Twister","Inversion","Rejection"],"seed":24405},
            "locale":"English_United States.utf8",
            "limits":{"input_bytes":134217728,"bundle_bytes":4294967296,"files":20000,
                      "wall_seconds":2400,"vector_heap_mib":6000}}
        (out/(name+"-request.json")).write_text(json.dumps(request,indent=2)+"\n",encoding="utf8")
    sums = [0] * len(columns)
    seen = set()
    zero = 0
    with gzip.open(inputs / COUNTS, "rt") as f, (out / "counts.csv").open("w", newline="") as g:
        reader = csv.reader(f, delimiter="\t")
        assert next(reader) == ["GeneID", *(gsm for gsm, _, _, _, _ in columns)]
        writer = csv.writer(g, lineterminator="\n")
        writer.writerow(["GeneID", *samples])
        for gene, *raw in reader:
            assert gene.isdecimal() and gene not in seen and len(raw) == len(columns)
            assert all(v.isdecimal() for v in raw)
            values = list(map(int, raw))
            zero += max(values) == 0
            seen.add(gene)
            sums = [a + b for a, b in zip(sums, values)]
            writer.writerow([gene, *raw])
    assert len(seen) == 39376 and min(sums) > 0
    data = dict(geo="GSE50760", genes=len(seen), all_zero_genes=zero, samples=len(samples),
                patients=len(patients), library_sums=dict(zip(samples, sums)), source_sha256=SHA,
                count_source="NCBI-generated GRCh38.p13 integer counts; author supplements contain FPKM.")
    (out / "design.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("inputs", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    generate(args.inputs, args.out)
