"""Verify two published human oncology workbooks. Source records and CLI inputs stay local."""
import argparse
import csv
import hashlib
import json
import math
import re
import statistics
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

ORIGIN = "https://pmc-oa-opendata.s3.amazonaws.com/"
FILES = {
    "41588_2025_2371_MOESM3_ESM.xlsx": ("PMC12597819.1", "47e9a7f59f86c223f35a7d19b73dadc45a8898d0dff17d23671d520b7cddfcd6"),
    "PMC12597819.1.xml": ("PMC12597819.1", "c29583a678f574231e1e73076ee794f91ad798934d14b12cf6146f2ecd014d80"),
    "Table_1.xlsx": ("PMC13271982.1", "f923ddf011309cf3db8b85301012fb2ccbe2b81a9fce0357e4d335ab74834135"),
    "PMC13271982.1.xml": ("PMC13271982.1", "e4115647f7030c12197913feacb509e8cc2d0291b75af55331b60971b3b07ddc"),
}
LABEL = "ONCOGENIC (OncoKB)"
KEYS = ["Gene", "Genomic coordinates", "Ref", "Alt"]
KEEP = {"Likely Oncogenic", "Oncogenic"}


def complete_key(row):
    return all(row[k].strip().upper() not in {"", ".", "NA", "N/A", "NULL"} for k in KEYS)


def sheet(path, index):
    with ZipFile(path) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        tree = ET.fromstring(z.read(f"xl/worksheets/sheet{index}.xml"))
    rows = {}
    for raw in tree.findall(".//{*}sheetData/{*}row"):
        cells = {}
        for c in raw.findall("{*}c"):
            v = c.findtext("{*}v")
            if v is not None:
                col = re.sub(r"\d+$", "", c.attrib["r"])
                cells[col] = strings[int(v)] if c.get("t") == "s" else v
        if cells:
            rows[int(raw.get("r"))] = cells
    return rows, [x.attrib["ref"] for x in tree.findall(".//{*}mergeCell")]


def table_rows(rows, start):
    header = rows[start]
    return [{k: row.get(col, "") for col, k in header.items()} for i, row in rows.items() if i > start]


def write_tsv(path, keys, rows):
    with path.open("w", newline="", encoding="utf-8") as out:
        w = csv.DictWriter(out, keys, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def error_summary(pairs):
    errors = [abs(a - b) for a, b in pairs]
    return {"rows": len(errors), "max_abs": max(errors), "median_abs": statistics.median(errors)}


def bh(p):
    q = [0.] * len(p)
    order = sorted(range(len(p)), key=p.__getitem__)
    bound = 1.
    for rank in range(len(p), 0, -1):
        index = order[rank - 1]
        bound = min(bound, p[index] * len(p) / rank)
        q[index] = bound
    return q


def r012(path):
    s1 = table_rows(sheet(path, 2)[0], 2)
    s3 = table_rows(sheet(path, 5)[0], 2)
    sheet2, _ = sheet(path, 3)
    header2 = next(i for i, r in sheet2.items() if "Alteration type" in r.values())
    s2 = table_rows(sheet2, header2)
    key_fields = ["gene", "ancestry_cancer", "cancer type", "alteration_type"]
    key_counts = Counter(tuple(r[k] for k in key_fields) for r in s1)
    assert all(all(v) for v in key_counts)
    results = {}
    for study, rows in (("alterations", s1), ("burden", s3)):
        estimates, p_values = [], []
        sign_matches = 0
        for r in rows:
            w, v = float(r["msk_fraction"]), float(r["fmi_fraction"])
            a, b = float(r["msk_coef"]), float(r["fmi_coef"])
            se1, se2 = float(r["msk_se"]), float(r["fmi_se"])
            estimate = (w * a + v * b) / (w + v)
            se = math.hypot(w * se1, v * se2) / (w + v)
            estimates.append((estimate, float(r["meta_coef"])))
            p_values.append((math.erfc(abs(estimate / se) / math.sqrt(2)), float(r["meta_p"])))
            same_sign = a * b > 0
            sign_matches += same_sign == r["meta.status"].startswith("consistent")
        q_values = list(zip(bh([b for _, b in p_values]), [float(r["meta_FDR"]) for r in rows]))
        partitions = ["ancestry_cancer", "alteration_type"] if study == "alterations" else ["cancer_type"]
        tests = defaultdict(list)
        for r in rows:
            tests[tuple(r[k] for k in partitions)].append(r)
        grouped = [(q, float(r["meta_FDR"])) for g in tests.values()
                   for r, q in zip(g, bh([float(t["meta_p"]) for t in g]))]
        results[study] = {
            "bh_partition_reconstructed_from_values": partitions, "bh_partitions": len(tests),
            "partitioned_bh": error_summary(grouped),
            "cohort_weighted_effect": error_summary(estimates), "independent_normal_two_sided_p": error_summary(p_values),
            "table_wide_bh": error_summary(q_values), "cohort_sign_label_matches": sign_matches,
            "status_counts": dict(Counter(r["meta.status"] for r in rows))
        }
    return {"gene_rows": len(s1), "gene_symbols": len({r["gene"] for r in s1}),
            "gene_class_pairs": len({(r["gene"], r["alteration_type"]) for r in s1}),
            "cancer_labels": len({r["cancer type"] for r in s1}),
            "ancestry_cancer_labels": len({r["ancestry_cancer"] for r in s1}),
            "key": key_fields, "unique_keys": len(key_counts),
            "key_multiplicities": dict(Counter(key_counts.values())),
            "distinct_full_rows": len({tuple(r.values()) for r in s1}),
            "alteration_classes": dict(Counter(r["alteration_type"] for r in s1)),
            "highlighted_associations_table2": sum(bool(r["Gene"] and r["Alteration type"]) for r in s2),
            "burden_models": len(s3), "cohort_comparisons": results}


def printed_calls(xml):
    root = ET.parse(xml)
    table = next(t for t in root.findall(".//table-wrap") if t.findtext("label") == "Table 2")
    header = ["".join(c.itertext()).strip() for c in table.find(".//thead/tr")]
    rows, spans = [], {}
    for raw in table.findall(".//tbody/tr"):
        fields, index = {}, 0
        for col in range(len(header)):
            if col in spans:
                text, n = spans[col]
                if n == 1:
                    del spans[col]
                else:
                    spans[col] = (text, n - 1)
            else:
                c = raw[index]
                index += 1
                assert int(c.get("colspan", "1")) == 1
                text = " ".join("".join(c.itertext()).split())
                n = int(c.get("rowspan", "1"))
                if n > 1:
                    spans[col] = (text, n - 1)
            fields[header[col]] = text
        assert index == len(raw)
        rows.append(fields)
    assert not spans
    return rows


def independent(folder, export):
    body, merges = sheet(folder / "Table_1.xlsx", 1)
    source_header = list(body[2].values())
    for m in merges:
        sample = re.fullmatch(r"A(\d+):A(\d+)", m)
        if sample:
            i, j = map(int, sample.groups())
            for k in range(i + 1, j + 1):
                assert not body[k].get("A"), "unexpected nonblank merged cell"
                body[k]["A"] = body[i]["A"]
    rows = table_rows(body, 2)
    assert all(r["Sample"] for r in rows)
    keys = defaultdict(set)
    for r in rows:
        if complete_key(r):
            keys[tuple(r[k] for k in KEYS)].add(r[LABEL])
    profile = Counter(r[LABEL] or "(blank)" for r in rows)
    printed = printed_calls(folder / "PMC13271982.1.xml")
    grouped = defaultdict(set)
    for r in rows:
        grouped[(r["Sample"],r["Gene"],r["Genetic alteration"])].add(r[LABEL])
    printed_hits = [r["Oncogenic (OncoKB)"] in grouped[(r["Patient"],r["Gene"],r["Genetic alteration"])] for r in printed]
    linked = [r["Oncogenic (OncoKB)"] in grouped[(r["Patient"].rstrip(" *§†‡"), r["Gene"], r["Genetic alteration"])] for r in printed]
    pairs = sorted({(r["Gene"], r["Genetic alteration"]) for r in rows if r[LABEL] in KEEP and r["Genetic alteration"]})
    if export is not None:
        export.mkdir(mode=0o700)
        write_tsv(export / "reported.tsv", source_header, rows)
        stripped = [k for k in source_header if k != LABEL]
        write_tsv(export / "events.tsv", stripped, [{k:r[k] for k in stripped} for r in rows])
        lookup = [dict(zip(KEYS, key), **{LABEL:label}) for key in keys for label in sorted(keys[key])]
        write_tsv(export / "lookup.tsv", [*KEYS,LABEL], lookup)
        write_tsv(export / "cup-positive-protein.tsv", ["gene","protein_change"],
                  ({"gene":gene,"protein_change":change} for gene, change in pairs))
    return {"data_rows": len(rows), "merged_sample_ranges": sum(bool(re.fullmatch(r"A\d+:A\d+", m)) for m in merges),
            "distinct_source_sample_labels": len({r["Sample"] for r in rows}), "source_classes":dict(profile),
            "source_kept":sum(profile[k] for k in KEEP), "retained_gene_protein_pairs":len(pairs),
            "retained_genes_with_reported_protein":len({g for g,_ in pairs}), "rows_with_complete_molecular_key":sum(map(complete_key,rows)),
            "placeholder_rows_without_molecular_key":sum(not complete_key(r) for r in rows),
            "molecular_key":KEYS,"distinct_molecular_keys":len(keys), "conflicting_molecular_keys":sum(len(v)>1 for v in keys.values()),
            "unmapped_protein_field":sum(not r["Genetic alteration"] for r in rows),
            "main_table2_rows":len(printed),"main_table2_classes":dict(Counter(r["Oncogenic (OncoKB)"] for r in printed)),
            "main_table2_exact_sample_gene_protein_label_matches":sum(printed_hits),
            "main_table2_matches_removing_only_trailing_sample_footnote_symbols":sum(linked)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sources",type=Path)
    p.add_argument("--export-private",type=Path,help="New directory for the published label TSVs. Keep on the authorized host.")
    a = p.parse_args()
    for name, (_, expected) in FILES.items():
        if hashlib.sha256((a.sources/name).read_bytes()).hexdigest() != expected:
            p.error(f"Different source bytes for {name}")
    print(json.dumps({"R012":r012(a.sources/next(iter(FILES))), "independent_CUP":independent(a.sources,a.export_private)},indent=2))


if __name__ == "__main__":
    main()
