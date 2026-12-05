"""Recalculate P153 human GWAS benchmark aggregates from four pinned public files."""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

STUDY = ("https://raw.githubusercontent.com/anderssonlab/scE2G_analysis/"
         "8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/3.Benchmarking/GWAS/fine_grained_analysis/")
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/sce2g/P153-GWAS-benchmark-v1/"
OVERLAP = "Blood_matched.variantOverlap.tsv"
LINKING = "Blood_matched.geneLinking.tsv"
CURVES = "Blood_matched.values.tsv.gz"
WORKBOOK = "41588_2026_2695_MOESM3_ESM.xlsx"
SOURCES = {
    OVERLAP: (STUDY + "thresholdedPerformanceComparison/" + OVERLAP, 3352,
              "927fcfe1f0e30ef96dbc35731bf562ec5bf1f135da1ac8f4bb78b5d730a3319b"),
    LINKING: (STUDY + "thresholdedPerformanceComparison/" + LINKING, 5882,
              "5a730136658328587b7f02c2a8824ad42f2b48d7018926a41bea8012f87884bf"),
    CURVES: (STUDY + "enrichmentRecallCurves/" + CURVES, 357332,
             "a00e92d05d1b075f85d79205a67ec27e4d705dd02a3a3db628ab3a2fbb2e651f"),
    WORKBOOK: ("https://pmc-oa-opendata.s3.amazonaws.com/PMC13447104.1/" + WORKBOOK, 1179679,
               "95cffd0f74d8e3f2ae431879b34b5c623fa31de73e4fac54f6a0094a89c199d2")}
COUNTS = ("nVariantsTotal", "nVariantsOverlappingEnhancers", "nCommonVariantsTotal", "nCommonVariantsOverlappingEnhancers")
MODELS = {"scE2G_multiome": 0.177, "scE2G_ATAC": 0.174}


def tables(blob, compressed=False):
    text = gzip.decompress(blob) if compressed else blob
    return list(csv.DictReader(io.StringIO(text.decode()), delimiter="\t"))


def workbook_counts(blob):
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with ZipFile(io.BytesIO(blob)) as z:
        strings = ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet5.xml"))
    groups, overlap, linking, cells, traits = 0, 0, 0, set(), set()
    for row in sheet.findall("m:sheetData/m:row", ns):
        fields = [strings[int(value.text)] if c.get("t") == "s" else value.text
                  for c in row for value in c.findall("m:v", ns) if value.text is not None]
        if len(fields) == 6 and fields[5] == "fine_grained":
            groups += 1
            overlap += int(fields[3])
            linking += int(fields[4])
            cells.update(w.strip() for w in fields[1].split(","))
            traits.update(w.strip() for w in fields[2].split(","))
    if (groups, overlap, linking, len(cells), len(traits)) != (10, 9, 5, 23, 11):
        raise ValueError("Unexpected S5 operating groups, labels or traits")
    return dict(fine_grained_rows=groups, variant_overlap_rows=overlap, gene_linking_rows=linking,
                distinct_cell_type_ids=len(cells), distinct_trait_ids=len(traits))


def verify(files):
    overlap = tables(files[OVERLAP])
    linking = tables(files[LINKING])
    curves = tables(files[CURVES], compressed=True)
    if (len(overlap), len(linking), len(curves)) != (12, 26, 5510):
        raise ValueError("Unexpected archive dimensions")
    result = {"study": "P153", "doi": "10.1038/s41588-026-02695-8", "table_S5": workbook_counts(files[WORKBOOK]),
              "paper_text": {"fine_mapped_variants": 15648, "cell_types": 28, "traits": 11,
                             "multiome_recall_percent": {"without_PoPS": 24.2, "with_PoPS": 12.9}},
              "archived_rows": {"overlap": len(overlap), "linking": len(linking), "curve": len(curves)},
              "models": {}}
    for row in overlap:
        total, hits, bg_total, bg_hits = (int(row[k]) for k in COUNTS)
        recall = hits / total
        enrichment = recall / (bg_hits / bg_total)
        if not all(math.isclose(observed, float(row[key]), rel_tol=1e-13)
                   for key, observed in (("recall", recall), ("enrichment", enrichment))):
            raise ValueError("Rounding tolerance exceeded for " + row["method"])
        if row["method"] in MODELS:
            result["models"][row["method"]] = {"thresholded_counts": dict(zip(COUNTS, (total, hits, bg_total, bg_hits))),
                                                "recomputed_recall": recall, "recomputed_enrichment": enrichment, "gene_linking": {}}
    for row in linking:
        total = int(row["nCredibleSetsTotal"])
        recall, precision = float(row["recall"]), float(row["precision"])
        correct = round(total * recall)
        predicted = round(correct / precision)
        if not (math.isclose(correct / total, recall, rel_tol=1e-13) and
                math.isclose(correct / predicted, precision, rel_tol=1e-13)):
            raise ValueError("Inconsistent integer reconstruction for " + row["method"])
        if row["method"] in MODELS:
            key = {"FALSE": "without_PoPS", "TRUE": "with_PoPS"}[row["intersectPoPS"]]
            result["models"][row["method"]]["gene_linking"][key] = dict(
                evaluated=total, implied_correct=correct, implied_predicted=predicted,
                reconstructed_recall=correct / total, reconstructed_precision=correct / predicted)
    for model, threshold in MODELS.items():
        at_threshold = [r for r in curves if r["method"] == model and float(r["threshold"]) == threshold]
        groups = defaultdict(list)
        for row in at_threshold:
            if float(row["score_threshold"]) != threshold:
                raise ValueError("Unexpected study operating point")
            groups[row["key"]].append(tuple(int(row[k]) for k in COUNTS))
        combined, = groups.pop("all_matched.all_matched")
        if len(groups) != 9 or any(len(set(r)) != 1 for r in groups.values()):
            raise ValueError("Inconsistent duplicate stratum records")
        pooled = [sum(group[0][i] for group in groups.values()) for i in range(4)]
        summary = result["models"][model]
        summary["score_threshold"] = threshold
        summary["distinct_strata"] = len(groups)
        summary["per_stratum_rows_including_duplicates"] = sum(len(group) for group in groups.values())
        summary["distinct_strata_sum"] = dict(zip(COUNTS, pooled))
        summary["curve_sum_minus_thresholded_table"] = {k: count - summary["thresholded_counts"][k] for k, count in zip(COUNTS, pooled)}
        summary["saved_all_matched_curve_row"] = dict(zip(COUNTS, combined))
        repeated = tuple(sum(row[i] for group in groups.values() for row in group) for i in range(4))
        summary["all_matched_curve_equals_sum_including_repeated_rows"] = combined == repeated
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, help="Directory of restored public inputs. Default downloads into memory.")
    parser.add_argument("--archive", action="store_true", help="Create or verify the four published inputs in the project GCS prefix.")
    args = parser.parse_args()
    files, references = {}, {}
    for name, (url, size, sha) in SOURCES.items():
        if args.inputs:
            data = (args.inputs / name).read_bytes()
        else:
            with urlopen(url, timeout=60) as response:
                data = response.read()
        if len(data) != size or hashlib.sha256(data).hexdigest() != sha:
            raise ValueError("Public source changed: " + name)
        files[name] = data
        references[name] = dict(source=url, bytes=size, sha256=sha)
    result = verify(files)
    if args.archive:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
        with TemporaryDirectory(prefix="sce2g-p153-reference-") as tmp:
            for name, data in files.items():
                path = Path(tmp) / name
                path.write_bytes(data)
                references[name] = mirror_original(path, name, references[name], PREFIX)
    result["references"] = references
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
