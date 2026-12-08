"""Write a publication-safe validation summary and reference recovery metadata. Individual outcomes stay private."""
import argparse
import json
from original_reference import ROOT

def save(name,data):
    with (ROOT/name).open("x") as out:
        json.dump(data,out,indent=2);out.write("\n")

def outcomes():
    private=json.loads((ROOT/"ORIGINAL-COMPARISON.json").read_bytes())
    jack=json.loads((ROOT/"ORIGINAL-JACKKNIFE.json").read_bytes())
    assert private["status"]==jack["status"]=="PASS"
    checks=list(private["profiles"].values())
    assert len(checks)==6 and all(len(p["source_rows"])==len(p["packaged_rows"])==4 for p in checks)
    assert all("count_bytes_sha256" in p for p in checks if p["from_bam"])
    # Only check counts and cross-profile test outcomes leave the private stage.
    report=dict(status="PASS",package_sha256=private["package_sha256"],versions=sorted({p["revision"] for p in checks}),
        profiles=len(checks),estimator_rows=sum(len(p["source_rows"]) for p in checks),
        byte_matched_count_vectors=sum(p["from_bam"] for p in checks),byte_matched_debug_exports=len(checks),
        threaded_ml_profiles=sum(p["threads"]>1 for p in checks),
        checked_fields=["MoM", "SE(MoM)", "ML", "SE(ML) for the threaded jackknife"],
        source_observations=["The unmodified single-thread ML jackknife returned different standard errors from the threaded branch.",
           "Seeded Method 2 and both likelihood versions were compared, including an expressly constructed measured-read mixture.",
           "All four rows were retained in the unreportable control, and the truncated count input unit test rejects malformed records.",
           "The skip-ML switch returned its original Method 1 sentinel and still produced Method 2 ML."])
    save("PUBLIC-COMPARISON.json",report)

def references():
    refs=json.loads((ROOT/"ORIGINAL-REFERENCE.json").read_bytes())
    assert refs["status"]=="PASS"
    objects={}
    for name,entry in refs["objects"].items():
        pruned={k:entry[k] for k in ("bytes","sha256","generation","full_readback")}
        source=entry["source"]
        if isinstance(source,str): pruned["source"]=source
        else: pruned["source"]={k:source[k] for k in ("source_bam","source_index","source_metadata","source_index_sha256","region","panel","extraction")}
        objects[name]=pruned
    save("PUBLIC-REFERENCE.json",dict(status="PASS",objects=objects,restore=refs["restore"]))
if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase",choices=["outcomes","references","all"])
    phase=parser.parse_args().phase
    if phase in ("outcomes","all"): outcomes()
    if phase in ("references","all"): references()
