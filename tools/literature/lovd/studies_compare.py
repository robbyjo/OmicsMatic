"""Compare packaged retrospective reports with every published APC and JAG1 source record."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def worksheet(file, name, header_start):
    """Read the original sparse OOXML cells using physical row and column addresses."""
    with zipfile.ZipFile(file) as z:
        names = ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")
        sheet = next(el for el in names if el.attrib["name"] == name)
        ident = next(v for k,v in sheet.attrib.items() if k.endswith("}id"))
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        target = next(el.get("Target") for el in rels if el.get("Id") == ident)
        xml_path = target.lstrip("/") if target.startswith("/") else "xl/"+target
        strings = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")):
                strings.append("".join(t.text or "" for t in si.iterfind(".//{*}t")))
        header = None
        with z.open(xml_path) as stream:
            for _,el in ET.iterparse(stream,events=("end",)):
                if el.tag.rsplit("}",1)[-1] != "row":
                    continue
                values = {}
                for c in el.findall("{*}c"):
                    col = re.match("[A-Z]+",c.attrib["r"]).group()
                    v = c.findtext("{*}v", "")
                    if c.get("t")=="s":
                        v = strings[int(v)]
                    elif c.get("t")=="inlineStr":
                        v = "".join(t.text or "" for t in c.iterfind(".//{*}t"))
                    values[col] = v
                if header is None:
                    if values.get("A")==header_start:
                        header = values
                elif any(v.strip() for v in values.values()):
                    yield int(el.attrib["r"]), {key:values.get(col,"") for col,key in header.items()}
                el.clear()
        assert header is not None, name


def published_group(label):
    name = label.partition(":")[0].strip().lower()
    classes = {"likely benign":"B/LB","benign":"B/LB","likely pathogenic":"P/LP",
               "pathogenic":"P/LP","uncertain significance":"VUS","uncertain signifiance":"VUS"}
    return classes.get(name,"unknown")


def escape(value):
    return str(value).replace("\\","\\\\").replace("\t","\\t").replace("\n","\\n").replace("\r","\\r")


def output(path):
    with path.open(encoding="utf-8",newline="") as stream:
        return list(csv.reader(stream,delimiter="\t",quoting=csv.QUOTE_NONE))[1:]


def prefix(ident):
    if ident.isdecimal():
        return "numeric"
    return ident.partition("_")[0]+"_" if "_" in ident else "other"


def apc(refs, directory):
    records, stage, moves = [],defaultdict(Counter),defaultdict(Counter)
    origins, id_types, overrides, sheets = Counter(),defaultdict(Counter),Counter(),Counter()
    for sheet in ["a_structural","b_non-structural"]:
        for row,d in worksheet(refs/"P206-apc.xlsx",sheet,"HGVSc"):
            sheets[sheet]+=1
            initial_field = "Final_classification" if sheet=="a_structural" else "Classification (based on algorithm and pilot study)"
            override=d.get("Final_classification (based on clinical request and targeted literature search)","")
            prior,initial,source=d["Prior_classification"],d[initial_field],d["Database"]
            a,b,c=map(published_group,[prior,initial,override or initial])
            basis="reported_override" if override else "carry_algorithm"
            overrides[basis]+=1
            origins[source]+=1
            id_types[source][prefix(d["Database_ID"])]+=1
            for scope in ["union"]+[s.strip() for s in source.split(",")]:
                for checkpoint,label in [("prior",a),("algorithm",b),("followup",c)]:
                    stage[(scope,checkpoint)][label]+=1
                for key,old,new in [("prior_to_algorithm",a,b),("prior_to_followup",a,c),("algorithm_to_followup",b,c)]:
                    moves[(scope,key)][(old,new)]+=1
            records.append([escape(x) for x in [sheet,row,d["HGVSc"],d["HGVSp"],source,d["Database_ID"],prior,a,
                initial,b,override,c,basis,d["Combining_criteria"]]])
    assert records==output(directory/"apc-variants.tsv")
    expected_moves={(s,k,a,b):v for (s,k),values in moves.items() for (a,b),v in values.items()}
    observed=output(directory/"apc-transitions.tsv")
    assert len(observed)==len(expected_moves) and {tuple(r[:-1]):int(r[-1]) for r in observed}==expected_moves
    assert dict(origins)=={k:int(v) for k,v in output(directory/"apc-sources.tsv")}
    assert len(records)==10228 and overrides["reported_override"]==40
    counts={s:{k:stage[s,k] for k in ["prior","algorithm","followup"]} for s in ["union","ClinVar","InSiGHT LOVD"]}
    assert counts["union"]["prior"]=={"VUS":6142,"B/LB":1819,"P/LP":2267}
    assert counts["union"]["algorithm"]=={"VUS":3866,"B/LB":4175,"P/LP":2187}
    return dict(source_rows=len(records),worksheets=sheets,source_counts=origins,source_id_types=id_types,
                stage_counts=counts,override_rows=overrides["reported_override"],
                transitions=[dict(scope=s,comparison=k,prior=a,revised=b,rows=v) for (s,k,a,b),v in sorted(expected_moves.items())],
                supplement_S1_lovd_unique=1877,main_text_and_workbook_lovd_rows=1887,
                native_variant_fields_checked=len(records)*len(records[0]),all_native_fields_equal=True)


def jag1(refs,directory):
    assays=defaultdict(list)
    functions={"0":"normal","-1":"likely_abnormal","-2":"abnormal"}
    complete_types=Counter()
    for _,a in worksheet(refs/"P232-assay.xlsx","Membrane Expression Scores","variant"):
        assays[(a["Chr"],a["pos"],a["Ref_Allele"],a["Alt_Allele"])].append(a)
        complete_types[functions.get(a["Function Consequence"],"unknown")]+=1
    records,counts = [],Counter()
    functions_lovd,sources,misses = defaultdict(Counter),defaultdict(Counter),Counter()
    for label in ["Benign","Pathogenic"]:
        coordinate,protein=("chr20_pos","Protein variant") if label=="Benign" else ("chr20 pos","Protein Variant")
        sheet=label+" Variant Truth Set"
        for n,t in worksheet(refs/"P232-truth.xlsx",sheet,coordinate):
            key=("chr20",t[coordinate],t["ref_allele"],t["alt_allele"])
            assert len(assays.get(key,[]))<=1
            found=assays.get(key,[])
            a=found[0] if found else {}
            status="matched" if found else "unmatched"
            code=functions.get(a.get("Function Consequence"),"unknown")
            counts[(label,t["Source"],status,code)]+=1
            sources[label][t["Source"]]+=1
            if not found:
                misses[label]+=1
            if t["Source"]=="LOVD":
                functions_lovd[label][code]+=1
            records.append([escape(v) for v in [sheet,n,label,t["Source"],*key,t[protein],t["Type"],t["Note"],status,
                *[a.get(k,"") for k in ("variant","meanAcrossReps","stdAcrossReps","lowerConfidenceInterval","upperConfidenceInterval",
                                       "Category","Function Consequence")],code]])
    assert records==output(directory/"jag1-truth.tsv")
    native=output(directory/"jag1-sources.tsv")
    assert len(native)==len(counts) and {tuple(row[:-1]):int(row[-1]) for row in native}==dict(counts)
    assert sum(complete_types.values())==2832 and len(records)==181 and sum(misses.values())==6
    assert sum(sum(values.values()) for values in functions_lovd.values())==8
    by_label={label:Counter() for label in ["Benign","Pathogenic"]}
    for (label,source,status,category),count in counts.items():
        if status=="matched":
            by_label[label][category]+=count
    odds={}
    for key,categories,reported in [("abnormal",["abnormal"],24.6),
                                    ("at_least_likely_abnormal",["likely_abnormal","abnormal"],11.5)]:
        benign=sum(by_label["Benign"][c] for c in categories)
        pathogenic=sum(by_label["Pathogenic"][c] for c in categories)
        measured=(pathogenic/sum(by_label["Pathogenic"].values()))/(benign/sum(by_label["Benign"].values()))
        assert round(measured,1)==reported
        odds[key]=dict(benign=benign,pathogenic=pathogenic,ratio=measured,article=reported)
    return dict(truth_rows=len(records),assay_rows=sum(complete_types.values()),
                matched_rows=len(records)-sum(misses.values()),missing_rows=sum(misses.values()),
                missing_by_truth=misses,source_counts=sources,lovd_rows=8,lovd_function_counts=functions_lovd,
                all_source_assay_functions=complete_types,
                matched_assay_counts_by_truth=by_label,reported_OddsPath=odds,
                all_truth_assay_classes=[dict(truth=t,source=s,status=p,assay=f,rows=v) for (t,s,p,f),v in counts.items()],
                native_truth_fields_checked=len(records)*len(records[0]),all_native_fields_equal=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("refs","jar","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--existing",action="store_true",help="Compare a completed pair of packaged operations")
    args=parser.parse_args()
    refs,jar,out=map(Path.resolve,(args.refs,args.jar,args.out))
    out.mkdir(parents=True,exist_ok=True)
    commands=[("apc",["study-apc","--workbook",refs/"P206-apc.xlsx"]),
              ("jag1",["study-jag1","--truth",refs/"P232-truth.xlsx","--assay",refs/"P232-assay.xlsx"])]
    statuses={}
    for name,options in commands:
        if not args.existing:
            subprocess.run(["java","-jar",str(jar),"lovd",*options,"--out",str(out/name)],check=True)
        statuses[name]=json.loads((out/name/"analysis-status.json").read_bytes())
        assert statuses[name]["exit_code"]==0
    result=dict(status="PASS",jar_sha256=digest(jar),package_status=statuses,P206=apc(refs,out/"apc"),
                P232=jag1(refs,out/"jag1"))
    (out/"comparison.json").write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")

if __name__=="__main__":
    main()
