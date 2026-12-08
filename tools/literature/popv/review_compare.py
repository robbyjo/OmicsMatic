"""Verify packaged popV relationship labels, fine distances and summaries on held-out mouse cells."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
from collections import Counter


def rows(path):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rt",newline="") as f:return list(csv.DictReader(f,delimiter="\t"))


def qualify(root,jar,expected,pilot,release=False):
    with jar.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==expected
    source=rows(root/"oracle.tsv.gz"); pack=root/("qualified" if release else "pilot" if pilot else "packaged");pack.mkdir(exist_ok=True)
    known=[r for r in source if r["status"] not in ("UNKNOWN","DISCONNECTED")]
    with (root/"labels-known.tsv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=["cell_id","predicted","truth"],delimiter="\t",lineterminator="\n",extrasaction="ignore");w.writeheader();w.writerows(known)
    profiles={}
    columns=["cell_id","predicted","truth","absolute","relationship","fine_distance","status"]
    for name,inputs,policy,answer in [("all","labels.tsv","report",source),("source-domain","labels-known.tsv","error",known),("strict-unknown","labels.tsv","error",None)]:
        target=pack/name
        run=subprocess.run(["java","-jar",str(jar),"popv","evaluate-ontology","--labels",str(root/inputs),"--ontology",str(root/"refs/cl.obo"),
                            "--out",str(target),"--unknown",policy],capture_output=True,text=True)
        if answer is None:
            assert run.returncode==2 and "Unknown Cell Ontology name" in run.stdout+run.stderr and not (target/"relationships.tsv").exists(),(run.returncode,run.stderr)
            profiles[name]=dict(exit=2,actionable_unknown_diagnostic=True,partial_tables=False);continue
        assert run.returncode==0,run.stderr
        x=rows(target/"relationships.tsv")
        assert len(x)==len(answer)
        for o,r in zip(x,answer,strict=True):
            for c in columns:assert o[c]==r[c],(o['cell_id'],c,o[c],r[c])
        summary={r["metric"]:int(r["count"]) for r in rows(target/"summary.tsv")}
        rel=Counter(r["relationship"] for r in answer)
        assert summary['cells']==len(x) and summary['absolute_matches']==sum(int(r['absolute']) for r in answer)
        for k in ("exact","parent","child","sibling","no match","NA"):assert summary['relationship_'+k.replace(' ','_')]==rel[k]
        assert summary['flagged_rows']==sum(r['status']!="OK" for r in answer)
        profiles[name]=dict(exit=0,records=len(x),source_measurements_per_record=3,all_three_measurements_equal=True,
                            all_row_ids_labels_status_and_summaries_equal=True)
    report=json.loads((root/"source-summary.json").read_bytes())
    report.update(jar_sha256=expected,profiles=profiles,source_scope="All measured query cells from open popV 0.6.0 mouse releases, evaluated by the three unmodified 0.2.2 accuracy functions and native Java. Equal labels outside historical ontology follow the original equality shortcut. Unequal unknowns produce a strict failure and a separate opt-in report.")
    if release:
        prior=json.loads((root/"REVIEW-COMPARISON.json").read_bytes())
        assert prior["profiles"]==profiles and prior["jar_sha256"]!=expected
        tables=sorted(pack.glob("*/*.tsv"))
        assert len(tables)==4
        def digest(path):
            with path.open("rb") as reader:return hashlib.file_digest(reader,"sha256").hexdigest()
        assert all(digest(path)==digest(root/"packaged"/path.relative_to(pack)) for path in tables)
        report.update(previous_jar_sha256=prior["jar_sha256"],identical_scientific_tables=len(tables))
    name="REVIEW-RELEASE.json" if release else "REVIEW-PILOT.json" if pilot else "REVIEW-COMPARISON.json"
    (root/name).write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha256");phase=p.add_mutually_exclusive_group();phase.add_argument("--pilot",action="store_true");phase.add_argument("--release",action="store_true");a=p.parse_args()
    qualify(a.root.resolve(),a.jar.resolve(),a.sha256,a.pilot,a.release)
