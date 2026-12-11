"""Compare every imported P120 source row and locus rollup against independently read OOXML cells."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
INPUT_SHA = "4a7f5045747e35b26b223ad3dc6de93d0453967ce109409948ee5200549e5008"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def cells(zipfile, sheet):
    book = ET.fromstring(zipfile.read("xl/workbook.xml"))
    ids = {entry.get("name"): entry.get(REL) for entry in book.findall(".//s:sheet", NS)}
    rels = {r.get("Id"): r.get("Target") for r in ET.fromstring(zipfile.read("xl/_rels/workbook.xml.rels"))}
    dest = rels[ids[sheet]]
    dest = dest.lstrip("/") if dest.startswith("/") else "xl/" + dest
    shared = ["".join(t.text or "" for t in s.iterfind(".//s:t", NS))
              for s in ET.fromstring(zipfile.read("xl/sharedStrings.xml"))]
    table = {}
    for row in ET.fromstring(zipfile.read(dest)).findall(".//s:row", NS):
        values = {}
        for item in row.findall("s:c", NS):
            value = item.findtext("s:v", "", NS)
            if item.get("t") == "s":
                value = shared[int(value)]
            if item.get("t") == "inlineStr":
                value = "".join(t.text or "" for t in item.iterfind(".//s:t", NS))
            if value:
                values["".join(c for c in item.get("r") if c.isalpha())] = value
        if values:
            table[int(row.get("r"))] = values
    return table


def tsv(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def assert_table(path, rows):
    actual = tsv(path)
    assert [list(row.values()) for row in actual] == rows, path.name
    return len(rows)


def verify(book, output, jar, comparison):
    assert sha(book) == INPUT_SHA
    with ZipFile(book) as archive:
        st7, st17 = cells(archive, "ST7"), cells(archive, "ST17")
    assert "GRCh38" in st7[355]["A"] and "GRCh37" in st17[260]["A"]
    leads = [[str(i), *(st7[i].get(c, "") for c in "ABCDEFGHIJKLMNOP")] for i in range(5, 355)]
    assert_table(output / "lead_variants.tsv", leads)
    evidence, flagged = [], []
    by_id, marked_by_id = defaultdict(list), defaultdict(list)
    flags = Counter()
    scores = Counter()
    for i in range(4, 260):
        row = st17[i]
        bits = [row.get(c, "") for c in "GHIJK"]
        assert set(bits) <= {"", "×"}
        present = [int(x == "×") for x in bits]
        score = sum(present)
        assert str(score) == row["L"]
        scores[score] += 1
        for name, bit in zip(("pops","v2g","coding","twas_coloc","mendelian"), present):
            flags[name] += bit
        result = [str(i), *(row[c] for c in "ABCDEF"), *(str(x) for x in present), row["L"], str(score)]
        evidence.append(result)
        by_id[row["A"]].append(row["D"])
        if present[-1]:
            marked_by_id[row["A"]].append(row["D"])
            flagged.append(result)
    assert_table(output / "prioritization.tsv", evidence)
    assert_table(output / "mendelian_pairs.tsv", flagged)
    rollup = []
    for row in leads:
        source, identity = row[1:3]
        genes, marked = list(dict.fromkeys(by_id.get(identity, []))), list(dict.fromkeys(marked_by_id.get(identity, [])))
        rollup.append([identity, source, str(len(genes)), str(len(marked)), "|".join(genes), "|".join(marked)])
    assert_table(output / "locus_rollup.tsv", rollup)
    summary = json.loads((output / "summary.json").read_bytes())
    assert [summary[k] for k in ("table7_leads","table7_hypo","table7_tsh","table17_rows","table17_genes","table17_loci",
                                "mendelian_flagged_rows","mendelian_flagged_genes","mendelian_flagged_loci")] == [350,319,31,256,256,202,107,107,84]
    assert summary["method_flag_counts"] == dict(flags) and summary["published_sum_disagreements"] == 0
    observed = {(r[1], r[4]) for r in flagged}
    all_pairs = {(r[1], r[4]) for r in evidence}
    compared = None
    if comparison:
        frequencies = Counter((r["ID"], r["gene_name"]) for r in tsv(comparison))
        result = tsv(output / "comparison.tsv")
        assert len(result) == len(observed | frequencies.keys())
        labels = Counter()
        seen = set()
        for row in result:
            pair = (row["ID"],row["gene_name"])
            assert pair not in seen
            seen.add(pair)
            label = "both" if pair in observed and pair in frequencies else ("published_only" if pair in observed else "comparison_only")
            assert (row["category"],row["comparison_rows"],row["published_mendelian_flag"],row["present_in_table17"]) == (
                label, str(frequencies[pair]), str(int(pair in observed)), str(int(pair in all_pairs)))
            labels[label] += 1
        assert seen == observed | frequencies.keys()
        compared = dict(source_sha256=sha(comparison), comparisons=len(seen), counts=dict(labels),
                        reference_rows=sum(frequencies.values()), reference_unique_pairs=len(frequencies))
    return dict(status="PASS", jar_sha256=sha(jar), verifier_sha256=sha(Path(__file__)), workbook_sha256=sha(book),
                public_doi="10.1038/s41588-025-02410-z", table7_build="GRCh38", table17_build="GRCh37",
                source_leads_checked=len(leads), source_lead_cells_checked=len(leads)*16,
                evidence_rows_checked=len(evidence), source_evidence_cells_checked=len(evidence)*12,
                flagged_rows_checked=len(flagged), table17_loci=len(by_id), table17_genes=len(all_pairs),
                mendelian_flagged_loci=len(marked_by_id), locus_rollups_checked=len(rollup), method_support=dict(flags),
                prioritization_score_counts=dict(sorted(scores.items())), reported_score_disagreements=0,
                article_all_mendelian_genes=278, article_mendelian_loci=168, article_loci_considered=350,
                article_multi_method_genes=259, article_multi_method_loci=205, comparison=compared,
                file_hashes={p.name:sha(p) for p in sorted(output.glob("*.tsv"))})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("workbook","study_results","jar","new_receipt"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--comparison",type=Path)
    args = parser.parse_args()
    record = verify(args.workbook,args.study_results,args.jar,args.comparison)
    with args.new_receipt.open("x",encoding="utf8") as result:
        json.dump(record,result,indent=2)
        result.write("\n")
    print(f"Verified {record['source_leads_checked']} lead rows, {record['evidence_rows_checked']} evidence rows and {record['locus_rollups_checked']} locus rollups")
