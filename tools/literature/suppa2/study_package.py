"""Compare the full P201 annotation and public measured PSI across direct, packaged original and Java runs."""
import argparse
from collections import Counter
import concurrent.futures
import json
import math
import os
from pathlib import Path
import subprocess

from events_compare import compare_table, compare_track
from study_measurements import SAMPLES, rows, read_product, sha

TYPES = ("SE", "A3", "A5", "MX", "RI", "AF", "AL")
PROFILES = ("exact", "ensembl-stable")


def run(jar, op, opts, target):
    command = ["java", "-Xmx7g", "-jar", str(jar), "suppa2", op, *map(str, opts), "--out", str(target)]
    with target.with_suffix(".log").open("w") as log:
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT, env=dict(os.environ, PYTHONHASHSEED="0"))


def execute(base, out, jar):
    opts = ["--gtf",base/"Homo_sapiens.GRCh38.110.gtf","--format","ioe","--events","SE,SS,MX,RI,FL"]
    def events(upstream):
        if upstream:
            run(jar, "original-events", [*opts,"--release","2.3"], out/"pack-full")
        else:
            run(jar, "generate-events", opts, out/"native-full")
    def psi(profile):
        run(jar, "salmon-matrix", ["--samples",base/"measured/manifest.tsv","--transcript-ids",profile],out/("matrix-"+profile))
        sources=["--ioe",base/"measured/five-classes.ioe","--expression",out/("matrix-"+profile)/"expression.tsv","--save-tpm","true"]
        run(jar, "psi",sources,out/("native-"+profile))
        run(jar, "original-psi",[*sources,"--release","2.3"],out/("pack-"+profile))
    with concurrent.futures.ThreadPoolExecutor(4) as ex:
        jobs = [ex.submit(events, i) for i in (True,False)] + [ex.submit(psi,p) for p in PROFILES]
        for job in jobs:
            job.result()


def expression(path):
    lines=rows(path)
    assert next(lines)==list(SAMPLES)
    table={}
    for name,*values in lines:
        assert name not in table
        table[name]=tuple(map(float,values))
    return table


def compare_numbers(direct, actual):
    r, v = read_product(direct),read_product(actual)
    assert r.keys()==v.keys()
    finite=0
    missing=0
    absolute=0
    scaled=0
    for key in r:
        for x,y in zip(r[key],v[key]):
            assert math.isnan(x)==math.isnan(y),key
            if math.isnan(x):
                missing+=1
            else:
                finite+=1
                assert math.isfinite(x) and math.isfinite(y),key
                absolute=max(absolute,abs(x-y))
                scaled=max(scaled,abs(x-y)/max(abs(x),1))
    assert scaled<=1e-12
    return dict(events=len(r),finite=finite,missing=missing,maximum_absolute_error=absolute,maximum_scaled_error=scaled,
                direct_sha256=sha(direct),compared_sha256=sha(actual),byte_identical=sha(direct)==sha(actual))


def check(base,out,jar):
    receipts=[]
    for kind in TYPES:
        direct=base/"original-full"/("events_"+kind+"_strict.ioe")
        row=dict(event_class=kind)
        for label,sub in [("native","native-full"),("packaged_original","pack-full/original")]:
            target=out/sub/direct.name
            m=compare_table(direct,target)
            track=compare_track(direct.with_suffix(".gtf"),target.with_suffix(".gtf"))
            assert m["missing"]+m["extra"]+m["positive_mismatches"]+m["denominator_mismatches"]==0 and track["missing"]+track["extra"]==0,(kind,label)
            row[label]=dict(events=m["original_rows"],inclusion_memberships=m["original_positive_memberships"],
                            denominator_memberships=m["original_denominator_memberships"],ordered_inclusion_differences=m["positive_order_mismatches"],
                            original_ioe_sha256=m["original_sha256"],compared_ioe_sha256=m["java_sha256"],track=track)
        receipts.append(row)
    controls={}
    for profile in PROFILES:
        expr = expression(base/"measured"/(profile+".tsv"))
        generated = expression(out/("matrix-"+profile)/"expression.tsv")
        assert expr==generated
        comparisons={"matrix_rows":len(expr),"matched_tpm_cells":len(expr)*2}
        for label,sub in [("native","native-"+profile),("packaged_original","pack-"+profile+"/original")]:
            comparisons[label]={key:compare_numbers(base/"measured"/("direct-"+profile)/("events."+key),out/sub/("events."+key)) for key in ("psi","tpm")}
        controls[profile]=comparisons
    return dict(status="PASS",release="2.3",jar_sha256=sha(jar),annotation_sha256=sha(base/"Homo_sapiens.GRCh38.110.gtf.gz"),
                total_annotation_events=sum(r["native"]["events"] for r in receipts),five_downstream_classes=sum(r["native"]["events"] for r in receipts[:5]),
                visualization_exons=sum(r["native"]["track"]["annotation_lines"] for r in receipts),whole_reference=receipts,public_measurements=controls)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("jar",type=Path)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--check-existing", action="store_true")
    args=p.parse_args()
    root,out,jar = (x.resolve() for x in [args.root,args.out,args.jar])
    if not args.check_existing:
        out.mkdir(parents=True)
        execute(root,out,jar)
    report=check(root,out,jar)
    (out/"STUDY-NATIVE.json").write_text(json.dumps(report,indent=2)+"\n")
