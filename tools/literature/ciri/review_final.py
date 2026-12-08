"""Replay all 10 measured native controls after a change to original runtime argument handling."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main(root, jar):
    original_jar = json.loads((root/"REVIEW-MATRIX.json").read_bytes())["jar_sha256"]
    assert json.loads((root/"REVIEW-COHORT.json").read_bytes())["jar_sha256"] == original_jar
    assert json.loads((root/"REVIEW-HEART-PUBLISHED.json").read_bytes())["jar_sha256"] == original_jar
    final_jar = digest(jar)
    dest = root/"final-science"
    dest.mkdir(exist_ok=True)
    data=root/"data"
    profiles={}
    for tag,frac,rule in [("any",".05","ge"),("twenty-inclusive",".2","ge"),("twenty-strict",".2","gt"),
                          ("half-strict",".5","gt"),("all","1","ge"),("published-five-reads",".5","ge")]:
        reported=tag=="published-five-reads"
        opts=["cohort-overlap","--samples",str(data/("heart-one-cohort.tsv" if reported else "heart-samples.tsv")),
              "--detections",str(data/("heart-five-reads.tsv" if reported else "heart-detections.tsv")),
              "--prevalence",frac,"--prevalence-rule",rule]
        if not reported: opts+=["--cohorts","Control"]
        profiles[tag]=(opts, root/"native-heart"/tag, ["intersections.tsv","cohort-totals.tsv","recurrence.tsv","summary.tsv"])
    for tag in ("native-order","reverse-order","paired-layout","single-library"):
        profiles[tag]=(["matrix","--samples",str(data/("matrix-"+tag+".txt"))],root/"direct-matrix"/tag,
                       ["library.csv","circ.csv","bsj.csv","ratio.csv"])
    out={}
    for tag,(opts,baseline,products) in profiles.items():
        target=dest/tag
        subprocess.run(["java","-Xmx2g","-jar",str(jar),"ciri",*opts,"--out",str(target)],check=True)
        for member in products:
            assert digest(target/member)==digest(baseline/member),(tag,member)
        out[tag]=dict(operation=opts[0],identical_files=products)
    receipt=dict(status="PASS",jar_sha256=final_jar,previous_jar_sha256=original_jar,profiles=out,
                 complete_scientific_products=sum(len(x["identical_files"]) for x in out.values()),
                 direct_original_matrix_products=16,independently_verified_recurrence_products=24)
    (root/"REVIEW-FINAL.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("jar",type=Path)
    args=p.parse_args()
    main(args.root.resolve(),args.jar.resolve())
