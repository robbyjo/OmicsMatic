"""Reconstruct P014 Supplementary Tables 14b/c using the source workbook and unchanged scipy.stats."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile

SHA256 = "1b0846c6c80ffa50e353ab398ff25254c09638f7985905c0d73b80c6123f74b0"
GROUPS = ("Diet", "Fossil", "Modern", "Soil", "Soil Carbonate")
NS = {"s":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def read_sheets(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Expected the exact PMC12851940.1 Table 14 workbook")
    with zipfile.ZipFile(path) as z:
        strings = ["".join(row.itertext()) for row in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        result = []
        for number in (1,2,3):
            root = ET.fromstring(z.read(f"xl/worksheets/sheet{number}.xml"))
            rows = []
            for row in root.findall(".//s:sheetData/s:row",NS):
                values = {}
                for cell in row:
                    text = cell.findtext("s:v", "", NS)
                    if text:
                        values[cell.get("r").rstrip("0123456789")] = strings[int(text)] if cell.get("t")=="s" else text
                rows.append(values)
            result.append(rows)
    return result


def write_table(path, header, records):
    with path.open("x", encoding="utf8", newline="") as f:
        writer=csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def reconstruct(workbook, output):
    import scipy
    from scipy import stats
    rows, anova, kruskal = read_sheets(workbook)
    if rows[1].get("F")!="PMID Name" or rows[1].get("J")!="Area (Max.)" or rows[1].get("L")!="Group Name" or rows[1].get("M")!="Category":
        raise ValueError("Unexpected source workbook columns")
    sources = {}
    for name, table in [("f-oneway",anova),("kruskal",kruskal)]:
        sources[name] = {row["A"]:(float(row["B"]),float(row["C"])) for row in table[2:]}
    features = list(sources["f-oneway"])
    assert len(features)==100 and set(features)==set(sources["kruskal"])
    subjects = {}
    areas = {}
    for row in rows[2:]:
        subject, group = row["L"], row["M"]
        if subject in subjects and subjects[subject] != group:
            raise ValueError("A profile belongs to multiple source categories")
        subjects[subject] = group
        if row.get("F") in features:
            key = (row["F"],subject)
            if key in areas:
                raise ValueError("A selected metabolite has multiple source areas for the same profile")
            areas[key] = float(row["J"])
    assert set(subjects.values())==set(GROUPS)
    subjects = dict(sorted(subjects.items()))
    output.mkdir()
    records = []
    original = []
    for feature in features:
        measured = {group:[] for group in GROUPS}
        for sample, group in subjects.items():
            value=areas.get((feature,sample),0.0)
            measured[group].append(value)
            records.append((feature, group, sample, value))
        for name, fun in [("f-oneway",stats.f_oneway),("kruskal",stats.kruskal)]:
            result=fun(*(measured[group] for group in GROUPS))
            original.append((name,feature,float(result.statistic),float(result.pvalue),*sources[name][feature]))
    write_table(output/"measurements.tsv",["feature","group","sample","value"],records)
    write_table(output/"direct.tsv",["method","feature","statistic","p_value","published_statistic","published_p_value"],original)
    info={"scipy":scipy.__version__,"source_sha256":SHA256,"raw_peak_records":len(rows)-2,
          "selected_features":len(features),"sample_profiles":len(subjects),"categories":dict(Counter(subjects.values())),
          "observed_areas":len(areas),"zero_filled_unreported_feature_profiles":len(records)-len(areas),
          "rows":len(records), "observed_zeros":sum(value==0 for value in areas.values())}
    (output/"input.json").write_text(json.dumps(info,indent=2)+"\n",encoding="utf8")


def compare(reference, f_oneway, kruskal, output):
    def read(path):
        with path.open(newline="",encoding="utf8") as f:
            return list(csv.DictReader(f,delimiter="\t"))
    direct=read(reference/"direct.tsv")
    scores={}
    for name, where in [("f-oneway",f_oneway),("kruskal",kruskal)]:
        actual=read(where/"tests.tsv")
        expected={r["feature"]:r for r in direct if r["method"]==name}
        assert len(actual)==len(expected)==100 and set(r["feature"] for r in actual)==set(expected)
        differences={"statistic":[],"p_value":[]}
        direct_diffs={"statistic":[],"p_value":[]}
        significant=published_significant=0
        for record in actual:
            assert record["status"]=="ok"
            rhs=expected[record["feature"]]
            for field in differences:
                value=float(record[field]); orig=float(rhs[field]); paper=float(rhs["published_"+field])
                direct_diffs[field].append(abs(value-orig))
                differences[field].append(abs(value-paper)/abs(paper) if paper else abs(value-paper))
                if not math.isclose(value,paper,rel_tol=1e-8,abs_tol=1e-80):
                    raise ValueError(f"Published {name} {field} differs for {record['feature']}")
            significant+=float(record["p_value"])<0.01
            published_significant+=float(rhs["published_p_value"])<0.01
        assert all(max(v)==0 for v in direct_diffs.values()) and significant==published_significant
        scores[name]={"features":len(actual),"source_max_absolute_error":{k:max(v) for k,v in direct_diffs.items()},
                      "published_max_relative_error":{k:max(v) for k,v in differences.items()},
                      "p_less_than_0_01":significant,"published_p_less_than_0_01":published_significant}
    receipt={"status":"passed","input":json.loads((reference/"input.json").read_bytes()),"results":scores}
    output.write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n",encoding="utf8")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(dest="action",required=True)
    p=sub.add_parser("prepare")
    for name in ("workbook","output"):p.add_argument(name,type=Path)
    c=sub.add_parser("compare")
    for name in ("reference","f_oneway","kruskal","output"):c.add_argument(name,type=Path)
    args=cli.parse_args()
    if args.action=="prepare":reconstruct(args.workbook,args.output)
    else:compare(args.reference,args.f_oneway,args.kruskal,args.output)
