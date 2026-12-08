"""Compare READv2 classification with the 4,371 deposited Rivollat pairs and retain only aggregates publicly."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

WORKBOOK = "13059_2024_3350_MOESM2_ESM.xlsx"
SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11318251.1/" + WORKBOOK
GURGY_SHA = "853bf96080d1e4042d789eed3ba2cc7a51351dec663105421204c56dbfc1eba1"
TAG = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load(root):
    workbook = root/WORKBOOK
    if not workbook.is_file():
        with urllib.request.urlopen(SOURCE, timeout=60) as source:
            workbook.write_bytes(source.read())
    assert sha(workbook) == GURGY_SHA
    with zipfile.ZipFile(workbook) as book:
        strings = ["".join(cell.itertext()) for cell in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
        rows = []
        for row in sheet.iter(TAG+"row"):
            values = {}
            for cell in row:
                value = cell.findtext(TAG+"v")
                if value is not None:
                    values[cell.get("r").rstrip("0123456789")] = strings[int(value)] if cell.get("t")=="s" else value
            rows.append(values)
    header = rows.pop(0)
    assert [header[chr(65+j)] for j in range(13)] == ["PairIndividuals","Rel","Zup","Zdown","P0_mean",
       "Nonnormalized_P0","Nonnormalized_P0_serr","1st_Type","Perc_Win_1stdeg_P0","OverlapNSNPs","NSNPsXNorm",
       "KinshipCoefficient","KinshipCoefficient_95percCI[min,max]"]
    assert len(rows)==4371 and len({r["A"] for r in rows})==4371
    return rows


def evaluate(root, jar, harness):
    rows = load(root)
    subjects = {i for r in rows for i in r["A"].split(",")}
    assert len(subjects)==94 and len(rows)==math.comb(len(subjects),2)
    inputs=root/"measured-summary.tsv"
    with inputs.open("w") as stream:
        stream.write("row\tnormalized_p0\tnormalized_se\teffective\toutside\n")
        for n,r in enumerate(rows,1):
            norm=float(r["K"])/float(r["J"])
            se=float(r["G"])/norm
            stream.write(f'{n}\t{r["E"]}\t{se!r}\t{r["K"]}\t{r["I"]}\n')
    classes=root/"harness-classes"
    classes.mkdir(exist_ok=True)
    subprocess.run(["javac","-cp",str(jar),"-d",str(classes),str(harness)],check=True)
    outputs=root/"classifier-output.tsv"
    subprocess.run(["java","-cp",str(classes)+":"+str(jar),"org.jlinalg.cli.Readv2PublishedResults",str(inputs),str(outputs)],check=True)
    pair_calls=Counter()
    sub_calls=Counter()
    degree_matches=subtype_matches=kinship_matches=ci_matches=transformed_matches=0
    z_num=Counter()
    z_matches=Counter()
    z_errors={}
    unassigned=Counter()
    with outputs.open() as stream:
        for n,(r,call) in enumerate(zip(rows,csv.DictReader(stream,delimiter="\t"),strict=True),1):
            assert int(call["row"])==n
            pair_calls[r["B"]]+=1
            if r["B"]=="First Degree":
                sub_calls[r["H"]]+=1
                if r["H"]=="N/A":
                    unassigned["effective_below_10000" if float(r["K"])<10000 else "intermediate_window_fraction"]+=1
            degree_matches+=call["relationship"]==r["B"]
            subtype_matches+=call["subtype"]==r["H"]
            for field,column in [("zUp","C"),("zDown","D")]:
                if r[column]=="NA":
                    assert call[field]=="NA"
                    continue
                difference=abs(float(call[field])-float(r[column]))
                z_errors[field]=max(difference,z_errors.get(field,0))
                z_matches[field]+=difference<=1e-9
                z_num[field]+=1
            kinship_matches+=abs(float(call["kinship"])-float(r["L"]))<=1e-12
            a,b=map(float,call["interval"].split(","))
            c,d=map(float,r["M"].split(","))
            ci_matches+=max(abs(a-c),abs(b-d))<=1e-10
            transformed_matches+=max(abs(1-b-c),abs(1-a-d))<=1e-10
    assert degree_matches==subtype_matches==kinship_matches==len(rows)
    assert sum(sub_calls.values())==87 and unassigned=={"effective_below_10000":4,"intermediate_window_fraction":1}
    assert z_matches==z_num=={"zUp":426,"zDown":4371}
    assert ci_matches==0 and transformed_matches==len(rows)
    data=dict(status="PASS_WITH_PUBLISHED_INTERVAL_CONVENTION_DIFFERENCE",method_paper="10.1186/s13059-024-03350-3",
              cohort="Rivollat et al., Gurgy les Noisats",supplement="Additional file 2",url=SOURCE,
              workbook_sha256=GURGY_SHA,workbook_bytes=(root/WORKBOOK).stat().st_size,
              package_sha256=sha(jar),harness_sha256=sha(harness),individuals=len(subjects),all_pairs=len(rows),
              published_relationships=dict(pair_calls),published_first_degree_subtypes=dict(sub_calls),
              published_first_degree_unassigned=dict(unassigned),degree_agreement=degree_matches,
              all_subtype_agreement=subtype_matches,kinship_agreement_1e_12=kinship_matches,
              z_numeric_compared=dict(z_num),z_agreement_at_1e_9=dict(z_matches),z_max_absolute_error=z_errors,
              literal_published_interval_agreement=ci_matches,one_minus_reversed_intervals_matching=transformed_matches,
              tolerance_interval=1e-10,scope="Classification of deposited summary statistics. The study release provides window-tail fractions and genome-wide summaries. This compares every row without rerunning the original Gurgy genotype calls.",
              interval_warning="The 2.1.1 source centers its labelled interval on normalized P0. The deposited table centers it on kinship. Subtract the source upper and lower bounds from 1, reversing their order, to obtain the published kinship convention.")
    (root/"SUBTYPE-PUBLICATION.json").write_text(json.dumps(data,indent=2)+"\n")
    print(json.dumps(data,sort_keys=True))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("jar",type=Path)
    parser.add_argument("harness",type=Path)
    args=parser.parse_args()
    evaluate(args.root.resolve(),args.jar.resolve(),args.harness.resolve())
