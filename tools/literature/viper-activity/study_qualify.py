"""Qualify packaged aREA and VIPER on P134 against the released data, independent ranks and historical R."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess

from study_signatures import checksum


def scores(path, column=None):
    with path.open() as f:
        reader=csv.DictReader(f,delimiter="\t")
        name=reader.fieldnames[0]
        value=column or reader.fieldnames[1]
        result={}
        for row in reader:
            label=row[name]
            if label in result:
                raise ValueError("Repeated regulator in "+str(path)+": "+label)
            result[label]=float(row[value])
    return result


def compare(observed, expected, tolerance=2e-9):
    if set(observed)!=set(expected):
        raise ValueError(f"Different regulators: {len(observed)} observed versus {len(expected)} expected")
    error=max(abs(observed[k]-v) for k,v in expected.items())
    if not math.isfinite(error) or error>tolerance:
        raise ValueError(f"Numeric difference {error} exceeds {tolerance}")
    return error


def run(args):
    args.out.mkdir()
    f=json.loads((args.study/"figure/figure-inputs.json").read_bytes())
    mapk=json.loads((args.study/"mapk/figure1g.json").read_bytes())
    profiles={}
    for name in ("figure","mapk","cpm","median-ratio"):
        src=args.study/name
        op="area" if name in ("figure","mapk") else "viper"
        expression=src/("bulk.tsv" if name=="figure" else "expression.tsv")
        regulon=src/("state-regulons.tsv" if name=="figure" else "regulon.tsv")
        if name=="figure":
            expected={k:{"es":v["independent_es"],"nes":v["independent_nes"]} for k,v in f["profiles"].items()}
        elif name=="mapk":
            expected={"MAPK":{"es":mapk["independent_es"],"nes":mapk["independent_nes"]}}
        else:
            path=src/"expected.tsv"
            with path.open() as stream:
                expected={r["regulator"]:{"es":float(r["es"]),"nes":float(r["nes"])} for r in csv.DictReader(stream,delimiter="\t")}
        minsize=20 if op=="area" else 25
        cols={"nes":"activity.tsv","es":"enrichment.tsv"} if op=="area" else {"nes":"activity.tsv"}
        reference=args.direct/name
        if (reference/"version.txt").read_text().strip()!="1.6.1":
            raise ValueError("Different upstream comparator")
        checks={}
        output={"direct":reference}
        if args.jar:
            for engine in ("java","original"):
                action=op if engine=="java" else op+"-original"
                dest=args.out/(name+"-"+engine)
                cmd=[args.java,"-Xmx1400m","-jar",args.jar,"viper-activity",action,"--expression",expression,
                     "--regulon",regulon,"--minsize",minsize,"--out",dest]
                if op=="viper":
                    cmd+=["--method","none","--eset-filter","false","--adaptive-size","false"]
                if engine=="original":
                    cmd+=["--library",args.library,"--release","1.6.1"]
                with (args.out/(name+"-"+engine+".log")).open("xb") as log:
                    subprocess.run([str(s) for s in cmd],stdout=log,stderr=subprocess.STDOUT,check=True,timeout=900)
                output[engine]=dest
        for engine,dest in output.items():
            record={}
            for code,filename in cols.items():
                result=scores(dest/filename)
                values={k:v[code] for k,v in expected.items()}
                record[code]={"rows":len(result),"max_abs_error_from_independent":compare(result,values),
                              "max_abs_error_from_direct":compare(result,scores(reference/filename)),
                              "sha256":checksum(dest/filename)}
            checks[engine]=record
        profiles[name]={"op":op,"minimum_targets":minsize,"expression_sha256":checksum(expression),
                        "regulon_sha256":checksum(regulon),"comparators":checks}
    return {"status":"PASS","paper":"P134","package_sha256":checksum(args.jar) if args.jar else None,
            "r_comparator_version":"1.6.1","r_comparator_commit":"c7b6b9ce68691f934fcfcef1a33fba4253263cc8",
            "profiles":profiles,"figure2g":f,"figure1g":mapk,
            "TCGA_PAAD":{k:json.loads((args.study/k/"paad-inputs.json").read_bytes()) for k in ("cpm","median-ratio")},
            "scripts":{k:checksum(Path(__file__).with_name(k)) for k in
                       ("study_signatures.py","study_mapk.py","study_paad.R","study_network.py","study_original.R","study_qualify.py")},
            "historical_replay":{"complete_five_network_inputs_available":False,
                "unavailable":["authors' three exact bulk regulatory networks","authors' exact single-cell regulatory network",
                               "cohort-specific full original analysis invocation"],
                "scope":"TCGA pancreatic network from the cited release scored the nine unperturbed cell-line profiles. The patient benchmarks reuse author-published protein activity tables."}}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("study","out","direct","report"):
        parser.add_argument("--"+name,type=lambda s:Path(s).resolve(),required=True)
    parser.add_argument("--jar",type=lambda s:Path(s).resolve())
    parser.add_argument("--library",type=lambda s:Path(s).resolve())
    parser.add_argument("--java",default="java")
    args=parser.parse_args()
    if args.jar and not args.library:
        parser.error("--jar requires the historical R --library")
    result=run(args)
    with args.report.open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
