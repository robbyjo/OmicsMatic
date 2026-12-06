"""Compare the published KIN tables and independent calls, preserving their denominators."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

FIELDS = ["Pair", "Relatedness", "Second Guess", "Log Likelihood Ratio", "Within Degree Second Guess",
          "Within Degree Log Likelihood Ratio", "k0", "k1", "k2", "IBD Length", "IBD Number"]
MISSING = {"", "-", "–", "—", "n/a", "na", "nan"}
NUM = set(FIELDS[3:]) - {"Within Degree Second Guess"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def text(value):
    return "" if value is None else str(value).strip()


def write(path, fields, rows):
    with path.open("x", newline="", encoding="utf-8") as dest:
        wr = csv.DictWriter(dest, fields, delimiter="\t", lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def tsv(file):
    with file.open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def p025(path, out):
    import openpyxl
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    result = {}
    for sheet, unit, subset in zip(book, ["individual", "individual", "specimen", "specimen"], ["all","deam"]*2):
        chunks = []
        for row in sheet.values:
            first = text(row[0]) if row else ""
            if not first:
                continue
            if first.lower() == "pair":
                assert [text(v).lower() for v in row[:10]] == ["pair","relatedness","second guess","loglik_ratio","within degree second guess",
                                                               "within degree loglik_ratio","k0","k1","k2","ibd length"]
            elif "_._" in first:
                chunks[-1]["rows"].append(dict(zip(FIELDS[:10], map(text,row[:10]))))
            else:
                chunks.append({"caption": first, "rows": []})
        assert len(chunks) == 2
        for i, chunk in enumerate(chunks):
            correction = "hapcon" if i else ("authentict" if subset == "all" else "zero")
            assert ("hapcon" in chunk["caption"].lower()) == (correction == "hapcon")
            label = "-".join((unit, subset, correction))
            file = out / (label+".tsv")
            write(file, FIELDS[:10], chunk["rows"])
            result[label] = {"file":file,"worksheet":sheet.title,"caption":chunk["caption"],"count":len(chunk["rows"]),"sha256":digest(file)}
    assert sum(r["count"] for r in result.values()) == 328
    return result


def p071(path, out):
    import openpyxl
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    source = iter(book["S3.Kin_indiv_new"].values)
    title = next(source)[0]
    header = next(source)
    assert header[:2] == ("Ind1","Ind2") and header[18:28] == ("Kin_Relatedness", "Second Guess","Log Likelihood Ratio",
            "Within Degree Second Guess","Within Degree Log Likelihood Ratio","k0","K1","K2","IBD Length","IBD Number")
    rows = [r for r in source if r[0] and r[1]]
    assert len(rows) == 104
    tables = {k: [] for k in ("kin", "read", "lcmlkin", "ancibd")}
    tested = set()
    for r in rows:
        pair = str(r[0]) + "_._" + str(r[1])
        tables["kin"].append(dict(zip(FIELDS, [pair, *[text(c) for c in r[18:28]]])))
        if text(r[18]).lower() not in MISSING:
            assert r[3] == r[4] == "Shimao_HCT"
            tested.update(r[:2])
        for k, column, name in (("read",5,"Pred kin_READ"),("lcmlkin",12,"LcMLkin_results"),("ancibd",28,"ancIBD_Relatedness")):
            assert header[column] == name
            tables[k].append({"Pair":pair,"Relatedness":text(r[column])})
    assert len(tested) == 17
    result = {}
    for k, records in tables.items():
        file = out / ("shimao-"+k+".tsv")
        write(file, FIELDS if k == "kin" else FIELDS[:2], records)
        result[k] = {"file":file,"count":len(records),"sha256":digest(file),"sheet_title":title}
    return result


def key(row):
    ids = row["Pair"].split("_._")
    assert len(ids) == 2 and ids[0] != ids[1]
    return tuple(sorted(ids))


def blank(s):
    return s.lower() in MISSING


def match_specimen_names(all_reads, deaminated, target):
    """Map the worksheet's terminal 'deam' annotation only after validating both complete specimen sets."""
    allowed = {s for r in tsv(all_reads) for s in key(r)}
    rows = tsv(deaminated)
    aliases = {}
    for row in rows:
        first, second = row["Pair"].split("_._")
        for sample in (first, second):
            if not sample.endswith("deam") or sample[:-4] not in allowed:
                raise ValueError("Unverified deaminated-read specimen alias: " + sample)
            aliases[sample] = sample[:-4]
        row["Pair"] = aliases[first] + "_._" + aliases[second]
    if set(aliases.values()) != allowed or len(aliases) != len(allowed):
        raise ValueError("Specimen identifiers do not match one to one across the two sheets")
    write(target, FIELDS[:10], rows)
    write(target.with_suffix(".aliases.tsv"), ["worksheet_identifier","all_read_identifier"],
          [{"worksheet_identifier":k,"all_read_identifier":v} for k,v in sorted(aliases.items())])
    return target


def degree(call):
    return {"Parent-Child":"first","Parent-offspring":"first","Siblings":"first","Full Siblings":"first","First Degree":"first",
            "Second Degree":"second","Third Degree":"third","Unrelated":"unrelated","Identical":"identical"}.get(call, "")


def compare(jar, out, name, expected, observed):
    target = out / name
    subprocess.run(["java","-jar",str(jar),"kin","compare","--expected",str(expected),"--observed",str(observed),"--out",str(target)],check=True)
    a, b = tsv(expected), tsv(observed)
    left, right = {key(r):r for r in a}, {key(r):r for r in b}
    assert len(left) == len(a) and len(right) == len(b)
    both, union = left.keys() & right.keys(), left.keys() | right.keys()
    relations = [(left[p]["Relatedness"],right[p]["Relatedness"]) for p in both]
    available = [(x,y) for x,y in relations if not blank(x) and not blank(y)]
    counts = Counter(available)
    exact = sum(x == y for x,y in available)
    known = [(degree(x),degree(y)) for x,y in available if degree(x) and degree(y)]
    observed_pairs = tsv(target / "pairs.tsv")
    assert len(observed_pairs) == len(union)
    for r in observed_pairs:
        k = key({"Pair":r["expected_pair"] or r["observed_pair"]})
        x = left.get(k,{}).get("Relatedness","")
        y = right.get(k,{}).get("Relatedness","")
        assert (r["expected_relationship"],r["observed_relationship"]) == (x,y)
        assert r["presence"] == ("both" if k in both else "expected-only" if k in left else "observed-only")
        assert r["same_relationship"] == (str(x == y).lower() if k in both and not blank(x) and not blank(y) else "")
        if degree(x) and degree(y):
            assert r["same_degree"] == str(degree(x)==degree(y)).lower()
    frequencies = {(r["expected_relationship"],r["observed_relationship"]):int(r["pairs"]) for r in tsv(target/"relationship-counts.tsv")}
    assert counts == frequencies
    differences = {}
    for k in both:
        for f in set(left[k]) & set(right[k]) - {"Pair"}:
            x,y = left[k][f],right[k][f]
            if x == y:
                continue
            delta = None
            if f in NUM and not blank(x) and not blank(y):
                xx, yy = float(x),float(y)
                if xx == yy:
                    continue
                if math.isfinite(xx) and math.isfinite(yy):
                    delta = yy - xx
            differences[k,f] = x,y,delta
    native = tsv(target/"field-differences.tsv")
    assert len(native) == len(differences)
    for r in native:
        x,y,d = differences.pop((key({"Pair":r["expected_pair"]}),r["field"]))
        assert (x, y) == (r["expected_value"],r["observed_value"])
        if d is not None:
            assert float(r["observed_minus_expected"]) == d
        else:
            assert r["observed_minus_expected"] == ""
    assert not differences
    return {"comparison":name,"matched_pairs":len(both),"expected_only":len(left)-len(both),"observed_only":len(right)-len(both),
            "both_relationships_available":len(available),"exact_relationship_matches":exact,"both_degrees_recognized":len(known),
            "matching_degree_bins":sum(x==y for x,y in known),"confusion":[[x,y,v] for (x,y),v in sorted(counts.items())],
            "differences_by_field":dict(sorted(Counter(v["field"] for v in native).items())),
            "all_emitted_records_independently_checked":True}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("references","jar","out"):
        p.add_argument("--"+name, required=True, type=Path)
    a = p.parse_args()
    a.out.mkdir()
    p25 = p025(a.references / "41586_2024_8420_MOESM4_ESM.xlsx", a.out)
    p71 = p071(a.references / "41586_2025_9799_MOESM3_ESM.xlsx", a.out)
    cases = []
    for unit in ("individual","specimen"):
        for x,y in (("all-authentict","deam-zero"),("all-hapcon","deam-hapcon"),("all-authentict","all-hapcon"),("deam-zero","deam-hapcon")):
            cases.append(compare(a.jar,a.out,unit+"-"+x+"-vs-"+y,p25[unit+"-"+x]["file"],p25[unit+"-"+y]["file"]))
    for first, last in (("all-authentict","deam-zero"),("all-hapcon","deam-hapcon")):
        left = p25["specimen-"+first]["file"]
        right = match_specimen_names(left, p25["specimen-"+last]["file"], a.out / ("mapped-specimen-"+last+".tsv"))
        cases.append(compare(a.jar,a.out,"matched-specimen-"+first+"-vs-"+last,left,right))
    for other in ("read","lcmlkin","ancibd"):
        cases.append(compare(a.jar,a.out,"shimao-kin-vs-"+other,p71["kin"]["file"],p71[other]["file"]))
    result = {"status":"PASS","jar_sha256":digest(a.jar),"P025":{"source_tables":{k:{kk:vv for kk,vv in v.items() if kk != "file"} for k,v in p25.items()},
              "case_count":10,"checks":cases[:10],"specimen_mapping":"Original specimen-level deaminated-read identifiers end in deam. Two additional contrasts remove that exact suffix after checking the entire matched vocabulary. Literal contrasts and original tables are retained."},"P071":{"distinct_kin_people":17,"candidate_pairs_in_published_table":104,
              "kin_usable_pairs":66,"checks":cases[10:]},"scope":"Across-method, contamination and read-subset contrasts are empirical comparisons, independently checked against the supplied source values."}
    (a.out / "STUDY-TABLES.json").write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
