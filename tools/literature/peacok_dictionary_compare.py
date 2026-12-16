"""Compare original and native PEACOK data-coding dictionaries and the published R041 fields."""
import csv
import json
import collections
import hashlib
import sys
from pathlib import Path

def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))

def compare(base, products):
    result = {"stock_version":"1.0.7","discrepancies":{},"dictionaries":[],"unavailable":{}}
    for expected in read(base / "stock-status.tsv"):
        name = expected["file"]
        directory = products / name
        code = json.loads((directory / "analysis-status.json").read_text())["exit_code"]
        if code or expected["ok"] != "TRUE":
            result["unavailable"][name] = dict(native_exit=code, original=expected["ok"], original_diagnostic=expected["error"])
            continue
        native = read(directory / "codes.tsv")
        original = read(base / "stock" / name)
        if len(native) != len(original):
            raise ValueError((name,len(native),len(original)))
        differences = collections.Counter()
        examples = []
        for i,(left,right) in enumerate(zip(native,original)):
            if list(left) != list(right):
                raise ValueError((name,list(left),list(right)))
            for field in left:
                if left[field] != right[field]:
                    differences[field] += 1
                    if len(examples) < 3:
                        examples.append([i+1,field,left[field][:80],right[field][:80]])
        if differences:
            result["discrepancies"][name] = dict(fields=dict(differences), examples=examples)
        result["dictionaries"].append(dict(name=name,kind=expected["kind"],rows=len(native),
            cells=sum(len(row) for row in native),different=sum(differences.values())))
    result["compared_rows"] = sum(x["rows"] for x in result["dictionaries"])
    result["compared_cells"] = sum(x["cells"] for x in result["dictionaries"])
    result["different_cells"] = sum(x["different"] for x in result["dictionaries"])
    return result

def study(base, products):
    fields = {r["FieldID"]: r for r in read(base / "refs/outcome-info.tsv")}
    lookups, measured = {}, []
    for row in read(base / "R041-S1-public-definitions.tsv"):
        field, value = row["field_id"], row["coding_value"]
        dictionary = fields.get(field,{}).get("DATA_CODING","")
        if not dictionary or value in {"NA",".",""}:
            continue
        if dictionary not in lookups:
            p = products / ("datacode-" + dictionary + ".tsv") / "codes.tsv"
            codes = collections.defaultdict(list)
            if p.is_file():
                for item in read(p):
                    codes[item["coding"]].append(item)
            lookups[dictionary] = codes
        matches = lookups[dictionary].get(value,[])
        unique = matches[0] if len(matches) == 1 else {}
        root, meaning = unique.get("root",""), unique.get("meaning","")
        chapter = row["icd10_chapter"]
        clean = lambda s: " ".join(s.replace("|","").replace(",","").lower().split())
        measured.append(dict(field_id=field,dictionary=dictionary,coding_value=value,phenotype=row["phenotype"],
            matches=len(matches),root=root,paper_chapter=chapter,chapter_match=bool(root and clean(root)==clean(chapter)),
            meaning_match=bool(meaning and row["phenotype"].endswith("#"+meaning))))
    table = base / "R041-dictionary-comparison.tsv"
    with table.open("w",encoding="utf8",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(measured[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(measured)
    groups = collections.defaultdict(collections.Counter)
    for row in measured:
        group = groups[(row["field_id"],row["dictionary"])]
        group["rows"] += 1
        group["unique_matches"] += row["matches"] == 1
        group["chapter_matches"] += row["chapter_match"]
        group["literal_meaning_matches"] += row["meaning_match"]
    return dict(study_fields=[dict(field_id=k[0],dictionary=k[1],**v) for k,v in sorted(groups.items())],
                study_output_sha256=hashlib.sha256(table.read_bytes()).hexdigest())

if __name__ == "__main__":
    base = Path(sys.argv[1])
    result = compare(base,base/sys.argv[2])
    result.update(study(base,base/sys.argv[2]))
    (base/"dictionary-comparison.json").write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n")
    print(result["compared_rows"],result["compared_cells"],result["different_cells"],list(result["discrepancies"])[:12])
