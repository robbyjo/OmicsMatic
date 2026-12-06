"""Assemble aggregate evidence from actual complete original and packaged human controls."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

from original_modes import compare
from original_historical import compare as historical_comparison


def data(p):
    return json.loads(p.read_text())


def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def fingerprint(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def verify_observer(work,full):
    prefixes=sorted((work/"models").glob("flow-*-original.tsv"))
    assert prefixes
    totals={"models":0,"edges":0,"balance_terms":0,"edge_estimates":0}
    for f in prefixes:
        tag=f.name[:-len("-original.tsv")]
        for suffix,cols,key in (("edges",("edge","c","observed"),"edges"),
                                ("balance",("constraint","edge","coefficient"),"balance_terms"),
                                ("copies",("edge","copy_number"),"edge_estimates")):
            x=rows(work/"models"/(tag+"-"+("original" if suffix=="copies" else suffix)+".tsv"))
            y=rows(full/(tag+"-"+suffix+".tsv"))
            assert len(x)==len(y)>0 and tuple(x[0])==tuple(y[0])==cols
            for a,b in zip(x,y):
                for k in cols:
                    if k in ("edge","constraint"):
                        assert a[k]==b[k]
                    else:
                        assert float(a[k])==float(b[k])
            totals[key]+=len(x)
        totals["models"]+=1
    return totals


def reduced(cases,keep_objective):
    clean=[]
    for m in cases:
        record={k:m[k] for k in ("name","sequence_edges","junction_edges","constraints")}
        for op in ("fit-flow","fit-flow-original"):
            row=m[op]
            record[op]={k:v for k,v in row.items() if keep_objective or k not in ("source_objective","objective")}
            assert row["exit"]==0 and row["copies_checked"]==m["sequence_edges"]+m["junction_edges"]
            assert row["relative_objective_difference"]<2e-5 and row["maximum_scaled_copy_difference"]<0.003
        clean.append(record)
    return clean


def main():
    p=argparse.ArgumentParser(__doc__)
    for k in ("jar","work","modes","direct-modes","official-fits","biological-fits","legacy-skip","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    if a.out.exists():raise FileExistsError(a.out)
    w=a.work
    jar_sha=fingerprint(a.jar)
    mode_receipt=data(a.modes/"modes.json")
    of=data(a.official_fits/"comparison.json");bf=data(a.biological_fits/"comparison.json")
    assert all(x["jar_sha256"]==jar_sha and x["status"]=="PASS" for x in (mode_receipt,of,bf))
    assert set(mode_receipt["modes"])=={"FULL","CYCLES","BPGRAPH","SVVIEW"}
    for name,result in mode_receipt["modes"].items():
        source=w/"plain" if name=="FULL" else a.direct_modes/name/"direct"
        assert result==compare(source,a.modes/name/"pack",name,result["extend"])
    assert len(of["models"])==3
    legacy_status=data(a.legacy_skip/"analysis-status.json")
    assert legacy_status["exit_code"]==3 and "MOSEK 8" in (a.legacy_skip/"WARNINGS.md").read_text()
    aln=data(w/"alignment/alignment.json")
    original=data(w/"official-models/cases.json")
    nfit=mode_receipt["modes"]["FULL"]["source_optimizer_fits"]
    exact=verify_observer(w,a.modes/"FULL/pack")
    assert exact["models"]==nfit==len(bf["models"])
    earlier=historical_comparison(w/"published/GBM39_FF-8/GRCh38/GBM39_FF-8_GRCh38_AA_results",w/"plain")
    literal=compare(w/"plain",w/"direct","FULL","EXPLORE",nfit)
    literal.pop("packaged_exit")
    result={"status":"PASS","jar_sha256":jar_sha,"original_release":"1.6.r2","original_commit":"c3350be450bd24bbd34891428be1dce1c78a059b",
        "alignment":aln,"modes":mode_receipt["modes"],"full_original_observer":exact,"literal_full_original":literal,
        "official_models":reduced(of["models"],True),"official_model_names":[m["name"] for m in original],
        "biological_models":reduced(bf["models"],False),"historical_release_control":earlier,
        "historical_1_2_exit":3,"historical_1_2_action":"Supply a compatible Python 2.7 environment and already-authorized MOSEK 8 runtime and license before original historical reconstruction."}
    if (w/"modes/CYCLES/pack/runtime.log").is_file():
        log=(w/"modes/CYCLES/pack/runtime.log").read_text()
        if "AttributeError: 'str' object has no attribute 'open'" in log:
            result["superseded_attempt"]={"jar_sha256":"733cb28ed378d6201afba43ba35b6961b9f57c161462042d049e34ea8bbea654",
                "observed_exit":data(w/"modes/CYCLES/pack/analysis-status.json")["exit_code"],
                "stage":"Post-run input hashing failed after original reconstruction. Fixed producer rechecked all original files."}
    a.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
