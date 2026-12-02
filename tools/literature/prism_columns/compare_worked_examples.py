"""Run the packaged Java normality tests against Babraham's published Prism worked examples."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from statistics import mean
import subprocess
import urllib.request
import zipfile

import openpyxl

ARCHIVE = "https://www.bioinformatics.babraham.ac.uk/training/GraphPadPrism/GraphPad_course_datasets.zip"
ARCHIVE_SHA = "2f69925a4e7d17e69ff40592152530cae17b1ab481e90a3c18868ea85f077f2e"
ANSWERS = "https://www.bioinformatics.babraham.ac.uk/training/GraphPadPrism/GraphPad%20Prism%20Exercises%20Worked%20Answers.pdf"
# Printed statistics and probabilities retain the precision of each Prism table.
CASES = {
    "working_memory": (8, {"dagostino":("0.1823","0.9129"),"anderson":("0.1569","0.9395"),
                           "shapiro":("0.9773","0.9474"),"lilliefors":("0.1035",">0.1")}),
    "coffee_species": (10, {"dagostino":("0.2451","0.8846"),"anderson":("0.5179","0.1763"),
                            "shapiro":("0.9655","0.3163"),"lilliefors":("0.09749",">0.1")}),
    "coffee_country": (34, {"dagostino":("29.47","<0.0001"),"anderson":("1.473","0.0008"),
                            "shapiro":("0.9368","<0.0001"),"lilliefors":("0.1053","0.0060")}),
}


def within_printed_precision(value, text):
    if text.startswith("<"): return value < float(text[1:])
    return abs(value-float(text)) <= 0.5 * 10**-len(text.split(".")[1]) + 1e-14


def prepare():
    with urllib.request.urlopen(ARCHIVE,timeout=60) as response: raw=response.read()
    if hashlib.sha256(raw).hexdigest()!=ARCHIVE_SHA: raise ValueError("Babraham input archive changed")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        files={name:z.read(name) for name in ["coffee.xlsx","Working memory.xlsx"]}
    with io.BytesIO(files["coffee.xlsx"]) as data:
        book=openpyxl.load_workbook(data,read_only=True,data_only=True)
        groups={}
        for case,tab,col in [("coffee_species","bean.species",1),("coffee_country","country",0)]:
            rows=list(book[tab].values)[1:]
            means={key:mean(r[2] for r in rows if r[col]==key) for key in {r[col] for r in rows}}
            groups[case]=[r[2]-means[r[col]] for r in rows]
        book.close()
    with io.BytesIO(files["Working memory.xlsx"]) as data:
        book=openpyxl.load_workbook(data,read_only=True,data_only=True)
        groups["working_memory"]=[test-control for control,test in list(book.active.values)[1:]]
        book.close()
    return groups,{n:{"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()} for n,b in files.items()}


def compare(java,jar,work):
    work.mkdir()
    groups,files=prepare()
    with (work/"cases.tsv").open("w",encoding="utf8",newline="") as f:
        writer=csv.writer(f,delimiter="\t")
        writer.writerow(["example","residual"])
        for name,observations in groups.items():
            writer.writerows((name,format(x,".17g")) for x in observations)
    out=work/"results"
    subprocess.run([str(java),"-jar",str(jar),"column-normality","--input",str(work/"cases.tsv"),"--value","residual",
                    "--group","example","--out",str(out),"--no-config"],check=True)
    with (out/"results.tsv").open(encoding="utf8",newline="") as f: rows=list(csv.DictReader(f,delimiter="\t"))
    assert len(rows)==12 and len({(r["group"],r["test"]) for r in rows})==12
    proof=[]
    for row in rows:
        case,test=row["group"],row["test"]
        page,printed=CASES[case]
        stat,p=printed[test]
        prob=float(row["p_value"])
        bounded=p.startswith(">")
        ok= row["status"]=="OK" and int(row["n"])==len(groups[case]) and within_printed_precision(float(row["statistic"]),stat)
        ok=ok and ((row["p_relation"]==">" and prob==float(p[1:])) if bounded else
                   (row["p_relation"]=="=" and within_printed_precision(prob,p)))
        proof.append(dict(case=case,test=test,n=int(row["n"]),answer_page=page,printed_statistic=stat,printed_p="0.1000" if bounded else p,
                          interpreted_p=p,
                          native_statistic=float(row["statistic"]),native_relation=row["p_relation"],native_p=prob,match=ok))
    result=dict(archive=ARCHIVE,archive_sha256=ARCHIVE_SHA,files=files,answer_tables=ANSWERS,
                examples=proof,jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest())
    (work/"comparison.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    for row in proof: print(row)
    if not all(r["match"] for r in proof):raise ValueError("Inspect differences from published Prism outputs")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ["java","jar","new_work"]:p.add_argument(name,type=Path)
    a=p.parse_args();compare(a.java.resolve(),a.jar.resolve(),a.new_work.resolve())
