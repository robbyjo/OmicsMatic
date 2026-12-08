"""Read every byte of the three existing Shimao supplement generations and compare private source copies."""
import argparse
import importlib.util
import json
from pathlib import Path

PINNED = {
    "table.xlsx":("41586_2025_9799_MOESM3_ESM.xlsx","ancibd/P071-public-inputs-v1","1796444428864485",
                  "f5914343662b0ff7b17605b3c3deb64f26072c45f0cfe8cb7b0abeb423c0fc37"),
    "supplement.pdf":("41586_2025_9799_MOESM1_ESM.pdf","kin/published-supplements-v1","1796545239932083",
                      "6ccbae504a63eee17c5a305f40951484f04fcd2ea548abf801dc1a9d7d3c94bf"),
    "reporting-summary.pdf":("41586_2025_9799_MOESM2_ESM.pdf","ancibd/P071-public-inputs-v1","1796445712933358",
                             "be6598e5d455e83554d0b1c951e5d4faa0459a901a4fe2a1d1b656a166375d58")}
def check(root,helper):
    spec=importlib.util.spec_from_file_location("gcs",helper);gcs=importlib.util.module_from_spec(spec);spec.loader.exec_module(gcs)
    result=[]
    for local,(file,prefix,generation,expected_sha) in PINNED.items():
        uri=f"gs://fhs-data/joehanes/omicsmatic/references/{prefix}/{file}"
        source="https://pmc-oa-opendata.s3.amazonaws.com/PMC12711557.1/"+file
        r=gcs.pin(gcs.session(),root,uri,local,source,"Chen et al., Nature, DOI 10.1038/s41586-025-09799-x; unmodified publisher supplement.",generation)
        assert r["sha256"]==expected_sha and r["generation"]==generation
        result.append(r)
    return dict(status="PASS",objects=result,
        genotype_custody="The complete, unmodified 207-person public OMIX007494 study deposit remains on the authorized host in ~/.local/share/omicsmatic/studies/admixtools/P071-OMIX007494/. The three source hashes are in STUDY-PANELS.json. Restore from https://ngdc.cncb.ac.cn/omix/release/OMIX007494 using tools/literature/admixtools/shimao_sources.py.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    p.add_argument("--gcs-helper",type=Path,default=Path(__file__).resolve().parent.parent/"ciri/study_references.py")
    a=p.parse_args()
    result=check(a.root,a.gcs_helper)
    with a.out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")
