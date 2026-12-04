"""Recover the two studies' sample-by-subclass count tables from public annotations."""
import collections
import csv
import io
import json
import math
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path


def write(path, header, rows):
    with open(path, "w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def sheet(archive, table, number):
    name, = [n for n in archive.namelist() if "__MACOSX" not in n and n.endswith(f"Table_{table}.xlsx")]
    with zipfile.ZipFile(io.BytesIO(archive.read(name))) as workbook:
        strings = ["".join(s.itertext()) for s in ET.fromstring(workbook.read("xl/sharedStrings.xml"))]
        rows = ET.fromstring(workbook.read(f"xl/worksheets/sheet{number}.xml")).findall(".//{*}row")
        values = []
        for row in rows:
            vals = {}
            for cell in row:
                column = "".join(c for c in cell.get("r", "") if c.isalpha())
                v = cell.findtext("{*}v", "")
                vals[column] = strings[int(v)] if v and cell.get("t")=="s" else v
            values.append(vals)
        header = values[1]
        return [{name: r.get(col, "") for col, name in header.items()} for r in values[2:] if r.get("A")]


def main():
    counts = collections.defaultdict(dict)
    for r in csv.DictReader(open("aggregate/counts-long.tsv"),delimiter="\t"):
        d = counts[r["sample"]]
        assert r["subclass"] not in d
        d[r["subclass"]] = int(r["nuclei"])
    annotations = list(csv.DictReader(open("aggregate/donors.tsv"),delimiter="\t"))
    donors = {r["sample"]:r for r in annotations}
    assert len(donors)==len(annotations)==1494
    with zipfile.ZipFile("cortical-tables.zip") as z:
        def read_csv(suffix):
            n, = [n for n in z.namelist() if "__MACOSX" not in n and n.endswith(suffix)]
            return list(csv.DictReader(io.TextIOWrapper(z.open(n),encoding="utf-8-sig")))
        clinical = {r["DonorID"]:r for r in read_csv("Table1.csv")}
        published = read_csv("Table3.csv")
    assert clinical.keys()==donors.keys()==counts.keys()
    populations=sorted(set.union(*(set(v) for v in counts.values())))
    assert len(populations)==27
    for donor, r in donors.items():
        assert clinical[donor]["Cohort"]+"_Cohort"==r["cohort"]
        assert clinical[donor]["Sex"].lower()==r["Sex"][:1].lower()
    output=Path(sys.argv[1])
    output.mkdir()

    def export(prefix, ids, labels):
        write(output/(prefix+"-counts.tsv"),["sample",*labels],([s]+[counts[s].get(k,0) for k in labels] for s in ids))
        write(output/(prefix+"-metadata.tsv"),["sample","Age","Sex","Source","PMI","diagnosis"],
              ([s,donors[s]["Age"],donors[s]["Sex"],clinical[s]["Cohort"],clinical[s]["PMI"],clinical[s]["Tier1_crossDis_dx"]] for s in ids))

    with zipfile.ZipFile("atlas-tables.zip") as z:
        atlas=sheet(z,1,2)
        ids=[r["anonymID"] for r in atlas]
        assert len(set(ids))==len(ids)==284
        for r in atlas:
            s=r["anonymID"]
            assert clinical[s]["Cohort"]==r["Brain_bank"] and donors[s]["Sex"].lower()==r["Sex"].lower()
        total=sum(sum(counts[s].values()) for s in ids)
        assert total==1307674
        kept=[p for p in populations if sum(counts[s].get(p,0) for s in ids)>=500]
        assert len(kept)==26 and set(populations)-set(kept)=={"EN_L5_ET"}
        export("lifespan",ids,kept)
        def period(s):
            age=float(donors[s]["Age"])
            return "development" if age<20 else "young" if age<40 else "middle" if age<60 else "late"
        for idx,group in enumerate(["all","development","young","middle","late"],2):
            rows=sheet(z,3,idx)
            write(output/("published-"+group+".tsv"),list(rows[0]),([r[k] for k in rows[0]] for r in rows))
            if group!="all":
                export("lifespan-"+group,[s for s in ids if period(s)==group],kept)
    tier=[s for s in donors if clinical[s]["Tier1_crossDis"]=="Y"]
    assert len(tier)==1160
    export("disorder",tier,populations)
    write(output/"published-disorders.tsv",list(published[0]),([r[k] for k in published[0]] for r in published if r["AnnoLevel"]=="subclass"))
    print(json.dumps(dict(all_donors=len(donors),total_nuclei=sum(sum(v.values()) for v in counts.values()),
        lifespan_donors=len(ids),lifespan_nuclei=total,age_groups=dict(collections.Counter(period(s) for s in ids)),
        excluded_rare_subclass_nuclei=sum(counts[s].get("EN_L5_ET",0) for s in ids),disorder_tier1=len(tier))))


if __name__=="__main__":
    main()
