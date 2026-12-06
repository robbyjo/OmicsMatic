"""Restore the public originals for the P042/P089 study tests into a caller-owned private directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path

import requests

BREAST="ff4d27a3d5f78dae7ffa6587943a315dce12d6fe"
LYMPH="0c2acf16705d189007f140e2b210c2b900994892"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/"
GIT="https://raw.githubusercontent.com/"
FILES={
    "P042-main.pdf":(PMC+"PMC12851938.1/PMC12851938.1.pdf","03e7ac21091bd18621cc0c3efef8eb4b85787fc9a3b8ed9f9cc1b3b8a3540d3b"),
    "P089-main.pdf":(PMC+"PMC10703697.1/PMC10703697.1.pdf","7e6c0cdd4fc60d362dd4cf184af72692290b8869644f34414e8b49113d322325"),
    "P089-source.xlsx":(PMC+"PMC10703697.1/41588_2023_1561_MOESM4_ESM.xlsx","d35e4987561728a7f01e23bcc42eb9320d6e261d97c82a9edc590ce26471d91f"),
    "P089-tables.xlsx":(PMC+"PMC10703697.1/41588_2023_1561_MOESM3_ESM.xlsx","e04bca4e3380712b3b900dcb1c51df3d85c39b5d48179078b7a0e6d69cd169f5"),
    "df_gistic.tsv":(GIT+"RyulKim-Inocras/breast_cancer/"+BREAST+"/Example_data/df_gistic.tsv","756fa43b322f99dc14a61ff012374e710ceadb7f196393050108aa31d63d94c1"),
    "structural_variation_and_copy_number_variation_landscape.R":(GIT+"RyulKim-Inocras/breast_cancer/"+BREAST+"/Figure_3/structural_variation_and_copy_number_variation_landscape.R","aa40cec6d65c767b7fb53eb5d3aa828dd924dca3bdaf45e98569b78ef394820b")}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("output",type=Path);a=p.parse_args()
    out=a.output;out.mkdir(mode=0o700)
    sd=out/"public-supplements";sd.mkdir(mode=0o700)
    def reviewed(url,sha,path):
        resp=requests.get(url,timeout=90);resp.raise_for_status();data=resp.content
        if hashlib.sha256(data).hexdigest()!=sha:raise ValueError("Source digest differs: "+path.name)
        path.write_bytes(data)
    with ThreadPoolExecutor(max_workers=4) as ex:
        list(ex.map(lambda item:reviewed(*item[1],sd/item[0]),FILES.items()))
    def repo(owner,commit):
        u="https://api.github.com/repos/"+owner+"/git/trees/"+commit+"?recursive=1"
        r=requests.get(u,timeout=45);r.raise_for_status();j=r.json()
        if j["truncated"] or j.get("sha") is None:raise ValueError("Incomplete pinned repository tree")
        return {v["path"]:v for v in j["tree"] if v["type"]=="blob"}
    def blob(owner,commit,name,meta,dest):
        u=GIT+owner+"/"+commit+"/"+name
        r=requests.get(u,timeout=50);r.raise_for_status();data=r.content
        git_hash=hashlib.sha1(("blob %d\0"%len(data)).encode()+data).hexdigest()
        if len(data)!=meta["size"] or git_hash!=meta["sha"]:raise ValueError("Content differs from original git blob: "+name)
        dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(data)
        return {"source":u,"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest(),"git_blob":git_hash}
    breast=repo("RyulKim-Inocras/breast_cancer",BREAST);path="Figure_5/timing_analysis.R"
    blob("RyulKim-Inocras/breast_cancer",BREAST,path,breast[path],sd/"timing_analysis.R")
    owner="ForceField17/WatchDHL";lymph=repo(owner,LYMPH);prefix="CNV_calling/CNVkit/GISTIC/"
    names=["DHL_8samples.seg","FL_9samples.seg","run_gistic.sh","plot_GISTIC/gistic_2_dataframe_for_plotting.pl",
           "plot_GISTIC/plot_gistic_table.r","plot_GISTIC/sub.sh"]
    for g,figure in (("FL","Fig3a"),("DHL","Fig3b")):
        folder="Gistic_FL9/" if g=="FL" else "Gistic_DHL8/"
        names.extend(folder+n for n in ("all_lesions.conf_99.txt","amp_genes.conf_99.txt","del_genes.conf_99.txt",
                     "scores.gistic","regions_track.conf_99.bed","sample_cutoffs.txt","sample_seg_counts.txt","gistic_inputs.mat"))
        names.extend(("plot_GISTIC/"+g+"_gistic_table.tsv","plot_GISTIC/"+figure+"_Standard_GisticPlot_"+g+".pdf"))
    def data(name):
        r=blob(owner,LYMPH,prefix+name,lymph[prefix+name],out/"P089-original-reports"/name)
        return dict(path=name,**r)
    with ThreadPoolExecutor(max_workers=4) as ex:records=list(ex.map(data,names))
    (out/"P089-verified-inputs.json").write_text(json.dumps(records,indent=2)+"\n")


if __name__=="__main__":
    main()
