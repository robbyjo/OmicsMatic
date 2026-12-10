"""Qualify every matrix cell against original R tximport 1.14.2 and independently audit retained IDs and counts."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import sqlite3

IDS=["GSM6053295","GSM6053301","GSM6053305"]
MODES=["gene-exact","transcript-exact","gene-length-exact","gene-stable","gene-length-stable"]

def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def matrix(file):
    with file.open() as f:
        data=csv.reader(f,delimiter="\t");head=next(data);assert head[1:]==IDS
        out={}
        for row in data:
            if row[0] in out:raise ValueError("Duplicate matrix key")
            out[row[0]]=tuple(map(float,row[1:]))
    return out

def audit(refs,database):
    with sqlite3.connect(database.resolve().as_uri()+"?mode=ro",uri=True) as db:
        pairs=db.execute("select tx_id_version,tx_id,gene_id from tx").fetchall()
    maps=[{r[k]:r[2] for r in pairs} for k in (0,1)]
    qcs={};expected={};sample_sets={}
    for i,s in enumerate(IDS):
        records={}
        with gzip.open(refs/(s+".quant.sf.gz"),"rt") as f:
            for r in csv.DictReader(f,delimiter="\t"):
                if r["Name"] in records:raise ValueError("Duplicate transcript")
                records[r["Name"]]=float(r["NumReads"])
        stable={n.split(".")[0] for n in records};assert len(stable)==len(records)
        qcs[s]={}
        for j,mode in enumerate(["exact","stable"]):
            match={n:maps[j].get(n if j==0 else n.split(".")[0]) for n in records}
            retained={k:v for k,v in match.items() if v is not None}
            dropped=set(match)-set(retained)
            qcs[s][mode]=dict(input_transcripts=len(match),matched=len(retained),unmapped=len(dropped),mapped_genes=len(set(retained.values())),
               dropped_estimated_counts=math.fsum(records[k] for k in dropped),dropped_percent_of_library=100*math.fsum(records[k] for k in dropped)/sum(records.values()))
            sums={}
            for k,g in retained.items():sums[g]=sums.get(g,0.)+records[k]
            expected[s,mode]=sums
            sample_sets[s,mode]=set(retained)
    assert all(sample_sets[IDS[0],m]==sample_sets[s,m] for s in IDS for m in ("exact","stable"))
    return qcs,expected

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("refs","ensdb","direct","package","jar","out"):p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--superseded-map-run",type=Path)
    a=p.parse_args();qcs,expected=audit(a.refs,a.ensdb);cases={}
    assert digest(a.direct/"literal-map.tsv")==digest(a.package/"map/author-tx2gene.tsv")
    stable_sha=digest(a.direct/"stable-map.tsv")
    if stable_sha!=digest(a.package/"stable-map/tx2gene.tsv") or stable_sha!=digest(a.package/"map/stable-tx2gene.tsv"):
        raise ValueError("Native stable-ID export or stripped-map comparator diverged from original")
    failure=(a.direct/"mismatch.txt").read_text()
    if "None of the transcripts in the quantification files are present" not in failure:raise ValueError("Original mismatch control failed")
    for mode in MODES:
        result={}
        for field,new in [("counts","results"),("abundance","abundance"),("length","length")]:
            ref=matrix(a.direct/mode/(field+".tsv"));native=matrix(a.package/mode/(new+".tsv"))
            if ref.keys()!=native.keys():raise ValueError((mode,field,"row-set mismatch"))
            biggest=rel=agg=0.
            for k,rv in ref.items():
                for i,(x,y) in enumerate(zip(rv,native[k])):
                    if not math.isfinite(x) or not math.isfinite(y):raise ValueError("Nonfinite value")
                    biggest=max(biggest,abs(x-y));rel=max(rel,abs(x-y)/max(1.,abs(x)))
                    if field=="counts" and mode in ("gene-exact","gene-stable"):
                        agg=max(agg,abs(x-expected[IDS[i],mode.split("-")[-1]][k])/max(1.,abs(x)))
            if rel>1e-9 or agg>1e-9:raise ValueError((mode,field,rel,agg))
            result[field]=dict(rows=len(ref),sample_columns=len(IDS),cells=len(ref)*len(IDS),same_order=list(ref)==list(native),
                max_abs=biggest,max_scaled=rel,independent_count_sum_max_scaled=agg if field=="counts" and mode in ("gene-exact","gene-stable") else None)
        cases[mode]=result
    output=dict(status="PASS",jar_sha256=digest(a.jar),ensdb_sha256=digest(a.ensdb),historical_versions=(a.direct/"versions.txt").read_text().splitlines(),
                literal_map_sha256=digest(a.direct/"literal-map.tsv"),stable_map_sha256=stable_sha,case_count=len(cases),cases=cases,quantifications=qcs,
                matrix_cells=sum(t["cells"] for v in cases.values() for t in v.values()),relative_tolerance=1e-9,
                unversioned_map_with_exact_input_error=failure.strip().split("Example IDs")[0].strip())
    if a.superseded_map_run:
        failed=json.loads((a.superseded_map_run/"analysis-status.json").read_bytes())
        warning=(a.superseded_map_run/"WARNINGS.md").read_text()
        if failed!={"status":"failed","exit_code":2} or "No suitable driver found for jdbc:sqlite:" not in warning:
            raise ValueError("Unrecognized prior failure")
        output["superseded_attempt"]=dict(jar_sha256="7c698123309cdd03b47aace4457b05d0cb1e50ace74aa957e3136d505c0840ab",
            route="annotationhub tx2gene",status=failed["status"],exit_code=2,cause="Shaded JAR did not register SQLite JDBC; no mapping product was produced.")
    with a.out.open("x") as f:json.dump(output,f,indent=2);f.write("\n")

if __name__=="__main__":main()
