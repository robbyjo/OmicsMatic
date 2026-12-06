"""Compare the verified public source outputs and published facts using exact study identifiers."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def rows(path,keys):
    output={}
    with path.open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            key=tuple(row[k] for k in keys)
            if key in output:raise ValueError("Duplicated scientific input key")
            output[key]=row
    return output


def compare(original,packaged):
    if original.keys()!=packaged.keys():raise ValueError("Incomplete model/variant/RBP keys")
    errors=[abs(float(v[c])-float(packaged[k][c])) for k,v in original.items() for c in ("ref_score","alt_score","delta")]
    if not errors or max(errors)>1e-6:raise ValueError("Original versus packaged scores exceed numerical tolerance.")
    return {"rows":len(original),"raw_probabilities":2*len(original),"signed_differences":len(original),
            "all_keys_match":True,"max_direct_packaged_abs_difference":max(errors),
            "fields_exceeding_1e_6":sum(x>1e-6 for x in errors)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","notebook","direct-study","mbnl1","p238","selection","ids","table","out"):
        p.add_argument("--"+k,required=True,type=Path)
    a=p.parse_args()
    direct=rows(a.notebook/"source.tsv",["id"])
    mn=rows(a.mbnl1/"predictions.tsv",["id"])
    direct_metrics=compare(direct,mn)
    direct_metrics.update(json.loads((a.notebook/"status.json").read_text()))
    keyed=rows(a.direct_study/"scores.tsv",["id","model","RBP"])
    eligible={k:v for k,v in keyed.items() if v["comparison"]=="observed_alternate"}
    new=rows(a.p238/"predictions.tsv",["id","model","RBP"])
    study=compare(eligible,new)
    observed=json.loads((a.direct_study/"aggregate.json").read_text())
    stored={(v["cohort"]+"|"+v["study_variant"],v["model"],v["RBP"]):v for v in
            csv.DictReader(a.table.open(),delimiter="\t")}
    errs=[abs(float(v[c])-float(stored[k][sc])) for k,v in new.items() for c,sc in
          (("ref_score","Ref_score"),("alt_score","Alt_Score"))]
    if any(x>1e-5 for x in errs):raise ValueError("Packaged predictions differ from the published study.")
    study.update({"variant_cases":len({k[0] for k in new}),"original_models":len({k[1] for k in new}),
                  "released_raw_probabilities":len(errs),"max_absolute_published_probability_difference":max(errs),"above_1e_5":0})
    selected_ids=[v["id"] for v in csv.DictReader(a.ids.open(),delimiter="\t")]
    selection=rows(a.selection/"predictions.tsv",["id","model","RBP"])
    subset=compare({k:v for k,v in new.items() if k[0] in selected_ids},selection)
    subset["selected_ids"]=len(selected_ids)
    cases={"original_mbnl1":direct_metrics,"p238_observed":study,
           "p238_unchanged_source":dict(observed["outcomes"]["unchanged"],variant_cases=83),
           "selected_ids":subset}
    with a.jar.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    report={"status":"PASS","jar_sha256":sha,"source_commit":"278402c27f74f57bdc82c4b57d8e6d49ede647e1",
            "cases":cases,"all_source_variant_cases":438,"published_rows_read":len(stored),
            "outside_reported_genomic_allele_pair_excluded":observed["source_variant_cases"]["outside_observed_pair"]}
    a.out.write_text(json.dumps(report,indent=2)+"\n")
