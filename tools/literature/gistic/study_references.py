"""Archive only published, cohort-level GISTIC references with complete, generation-bound readback."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/gistic/paper-results-v1/"
RELEASE="0c2acf16705d189007f140e2b210c2b900994892"
GIT="https://raw.githubusercontent.com/ForceField17/WatchDHL/"+RELEASE+"/CNV_calling/CNVkit/GISTIC/"
ARTICLES={
    "P042-main.pdf":("PMC12851938.1","03e7ac21091bd18621cc0c3efef8eb4b85787fc9a3b8ed9f9cc1b3b8a3540d3b"),
    "P089-main.pdf":("PMC10703697.1","7e6c0cdd4fc60d362dd4cf184af72692290b8869644f34414e8b49113d322325")}
SELECTION=("scores.gistic","amp_genes.conf_99.txt","del_genes.conf_99.txt","regions_track.conf_99.bed")


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("study",type=Path);p.add_argument("out",type=Path);a=p.parse_args()
    files=[]
    for name,(pmc,expected) in ARTICLES.items():
        path=a.study/"public-supplements"/name
        files.append((name,path,{"source":"https://pmc-oa-opendata.s3.amazonaws.com/"+pmc+"/"+pmc+".pdf","sha256":expected}))
    original={r["path"]:r for r in json.loads((a.study/"P089-verified-inputs.json").read_text())}
    for group,folder,figure in (("FL","Gistic_FL9","Fig3a"),("DHL","Gistic_DHL8","Fig3b")):
        for k in [*(folder+"/"+v for v in SELECTION),"plot_GISTIC/"+group+"_gistic_table.tsv",
                  "plot_GISTIC/"+figure+"_Standard_GisticPlot_"+group+".pdf"]:
            r=original[k];assert r["source"]==GIT+k
            files.append((k,a.study/"P089-original-reports"/k,{"source":r["source"],"sha256":r["sha256"],"git_blob":r["git_blob"]}))
    def save(item):
        key,path,row=item;assert hashlib.sha256(path.read_bytes()).hexdigest()==row["sha256"]
        row=dict(row,relative_name=key,bytes=path.stat().st_size)
        return mirror_original(path,key,row,PREFIX)
    with ThreadPoolExecutor(max_workers=4) as ex:refs=list(ex.map(save,files))
    assert len(refs)==14 and all(r["full_generation_readback_verified"] for r in refs)
    rec={"status":"PASS","new_objects":refs,"objects":len(refs),"total_bytes":sum(r["bytes"] for r in refs),
         "scope":"Original publisher PDFs and historical cohort-level score intervals, genes, region tracks, source tables and figures. Keep sample-level reports and segment inputs in an authorized study workspace."}
    a.out.write_text(json.dumps(rec,indent=2)+"\n")


if __name__=="__main__":
    main()
