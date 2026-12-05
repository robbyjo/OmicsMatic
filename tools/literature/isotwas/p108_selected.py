"""Compare P108 S6/S8 with strict per-tissue isoTWAS calls from the published nominal statistics."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys
from urllib.request import urlopen
import xml.etree.ElementTree as ET
import zipfile

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10703692.1/41588_2023_1560_MOESM4_ESM.xlsx"
SHA = "f5214d4c3ca45d6a8b32a2dfc32aaf0c3290ec70d0d98ac56ea57168d67a5d55"
SIZE = 844168
NAME = "P108-SupplementaryTable1.xlsx"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
RID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
SHEETS = {"Adult": "Supplemental Table S6", "Developmental": "Supplemental Table S8"}
TRAITS = {"ADHD","ALZ","ASD","BP","BV","CortTH","ICV","MDD","NTSM","PANIC","SCZ","PTSD","OCD","AN","CDG"}

def get_reference(path, receipt):
    if not path.exists():
        with urlopen(URL, timeout=60) as source:
            data = source.read()
        if len(data) != SIZE or hashlib.sha256(data).hexdigest() != SHA:
            raise ValueError("Published selected workbook differs.")
        with path.open("xb") as file:
            file.write(data)
    if path.stat().st_size != SIZE or hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Local selected workbook differs.")
    if receipt:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
        row = mirror_original(path,NAME,dict(source=URL,bytes=SIZE,sha256=SHA),
                              "gs://fhs-data/joehanes/omicsmatic/references/isotwas/P108-v1/")
        receipt.write_text(json.dumps({"objects":[row]},indent=2)+"\n")

def published_rows(path, name):
    with zipfile.ZipFile(path) as z:
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheets = ET.fromstring(z.read("xl/workbook.xml")).iter(NS+"sheet")
        sheet, = [s for s in sheets if s.get("name") == name]
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        target, = [r.get("Target") for r in rels if r.get("Id") == sheet.get(RID)]
        rows = ET.fromstring(z.read("xl/"+target)).iter(NS+"row")
        def fields(row):
            result = {}
            for cell in row.findall(NS+"c"):
                key = re.match("[A-Z]+",cell.get("r")).group()
                value = cell.findtext(NS+"v","")
                result[key] = strings[int(value)] if cell.get("t") == "s" else value
            return result
        header = fields(next(rows))
        for row in rows:
            yield {header[col]:value for col,value in fields(row).items()}

def tsv(path):
    with path.open(newline="") as data:
        yield from csv.DictReader(data,delimiter="\t")

def compare(workbook, runs, families):
    comparison = {}
    unions = {"strict":set(), "after_export":set()}
    for tissue, sheet in SHEETS.items():
        papers = {}
        for row in published_rows(workbook,sheet):
            key = (row["Trait"],row["Gene"],row["Transcript"])
            if row["Dataset"] != tissue or key in papers or key[0] not in TRAITS:
                raise ValueError("Duplicate or inconsistent discovery key in "+sheet)
            papers[key] = row
        study_traits = Counter(key[0] for key in papers)
        counts = Counter()
        by_trait = {}
        metrics = {name:Counter() for name in ("Screening Adjusted P","Confirmation P","Permutation P")}
        worst_rel = dict.fromkeys(metrics,0.0)
        largest_abs = dict.fromkeys(metrics,0.0)
        transcript_export = Counter()
        for trait in sorted(TRAITS):
            root = runs/(tissue+"-"+trait)/"candidate"
            gene = {r["Gene"]:float(r["Screen.P.Adjusted"]) for r in tsv(root/"genes.tsv")}
            eligible = set()
            selected = set()
            stats = Counter()
            for r, raw in zip(tsv(root/"transcripts.tsv"),tsv(families/(tissue+"-"+trait+".tsv")),strict=True):
                if (raw["Gene"],raw["Transcript"]) != (r["Gene"],r["Transcript"]):
                    raise ValueError("Supplied input and packaged output row order differ")
                key = (trait,r["Gene"],r["Transcript"])
                if key in eligible: raise ValueError("Repeated key in eligible rows")
                eligible.add(key)
                if r["P108.Selected"] not in ("true","false"): raise ValueError("Missing strict decision")
                if r["P108.Selected"] == "true": selected.add(key)
                if key not in papers: continue
                values = (gene[key[1]],float(r["Confirmation.P"]),float(raw["permute.P"]))
                for (name,score) in zip(metrics,values):
                    original = float(papers[key][name])
                    if not (math.isfinite(score) and math.isfinite(original)):
                        raise ValueError("Nonfinite paper statistic")
                    difference = abs(score-original)
                    largest_abs[name] = max(largest_abs[name],difference)
                    if max(abs(score),abs(original)) > 0:
                        worst_rel[name] = max(worst_rel[name],difference/max(abs(score),abs(original)))
                    metrics[name]["compared"] += 1
                    metrics[name]["matched"] += int(math.isclose(score,original,rel_tol=1e-10,abs_tol=0.0))
            published = {key for key in papers if key[0] == trait}
            stats.update(published=len(published), recovered=len(published & selected),
                         published_only=len(published-selected), absent_from_eligible=len(published-eligible),
                         reconstructed_only=len(selected-published), selected=len(selected),
                         selected_genes=len({key[1] for key in selected}))
            unions["strict"].update(selected)
            if len(selected) > 1:
                unions["after_export"].update(selected)
                transcript_export.update(transcript_trait_associations=len(selected),
                                         gene_trait_associations=stats["selected_genes"])
            counts.update(stats)
            by_trait[trait] = dict(stats)
        comparison[tissue] = {"worksheet":sheet,"worksheet_traits":dict(sorted(study_traits.items())),
            "counts":dict(counts),"by_trait":by_trait,
            "after_manuscript_per_trait_export_guard":dict(transcript_export),"statistics_on_all_matched_eligible_published_rows":{
                k:dict(m,maximum_absolute_difference=largest_abs[k],maximum_symmetric_relative_difference=worst_rel[k])
                for k,m in metrics.items()}}
    combined = {
        mode: {"distinct_genes":len({gene for _,gene,_ in keys}),
               "distinct_gene_trait_pairs":len({(trait,gene) for trait,gene,_ in keys}),
               "distinct_transcripts":len({tx for _,_,tx in keys}),
               "distinct_transcript_trait_pairs":len({(trait,tx) for trait,_,tx in keys})}
        for mode,keys in unions.items()}
    return comparison,combined

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("workbook","runs","families","report"):
        p.add_argument(name,type=Path)
    p.add_argument("--reference-receipt",type=Path)
    a = p.parse_args()
    get_reference(a.workbook,a.reference_receipt)
    comparison,combined = compare(a.workbook,a.runs,a.families)
    result = {"source_url":URL,"source_bytes":SIZE,"source_sha256":SHA,
        "case_key":["Dataset","Trait","Gene","Transcript"],"numeric_relative_tolerance":1e-10,
        "scope":"Strict stage-wise selection from published raw worksheets versus the rows actually supplied in S6/S8.",
        "comparison":comparison,"combined_across_tissues":combined}
    a.report.write_text(json.dumps(result,indent=2)+"\n")
    print({k:v["counts"] for k,v in result["comparison"].items()})
