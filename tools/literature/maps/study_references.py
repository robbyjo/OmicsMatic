"""Archive only publicly accessible original study/annotation sources and verify each complete GCS generation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
import tarfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/maps/study-v1/"
P003="https://raw.githubusercontent.com/XiaoTaoWang/4DN-joint-analysis/673397e05f3fbd9e5d70d3bbb80b9de430681d1f/"
P046="https://raw.githubusercontent.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/353b9a93ec420b20c7cf2e2f3949e36759a3af04/"
HU="https://raw.githubusercontent.com/HuMingLab/MAPS/0dfac91b74f465f49b130ef3007de1857d62ba66/"
PAIR="https://4dn-open-data-public.s3.amazonaws.com/fourfront-webprod/wfoutput/a65934cf-e7da-4da6-b2d6-2e91f1b3838e/4DNFI5NBOQL6.pairs.gz"
NEBAG="https://data.nemoarchive.org/publication_release/Weill_Neurohub_Shen_3D_Epigenome_Human_Cortex-bag-2026-06-02.tgz"
SESSION="https://shen-ijones.s3.us-west-1.amazonaws.com/NH_Final_Brower/eg-session-w0V39y_qR-fedd6750-1956-11f0-b3b4-fffa1c45cca7.json"


def sources(path):
    refs={
        "P003-github.json":"https://api.github.com/repos/XiaoTaoWang/4DN-joint-analysis/git/trees/673397e05f3fbd9e5d70d3bbb80b9de430681d1f?recursive=1",
        "P003-combine.py":P003+"benchmark-of-loop-detection/Combine-loop-predictions/calculate-union-loops.py",
        "P003-HFFexperiment.json":"https://data.4dnucleome.org/experiment-set-replicates/4DNESIF5UIQE/?format=json",
        "P003-HFFc6-pairs.json":"https://data.4dnucleome.org/files-processed/4DNFI5NBOQL6/?format=json",
        "P003-joint-H1.json":"https://data.4dnucleome.org/files-processed/4DNFIX6VZKOA/?format=json",
        "P003-joint-HFF.json":"https://data.4dnucleome.org/files-processed/4DNFI32J1C6W/?format=json",
        "P003-HFF.px2":PAIR+".px2", "P003-chr21-source.bgzf":PAIR,
        "P003-HFF-H3K4me3.json":"https://www.encodeproject.org/experiments/ENCSR639PCR/?format=json",
        "P003-HFF-H3K4me3.bed.gz":"https://www.encodeproject.org/files/ENCFF546HBF/@@download/ENCFF546HBF.bed.gz",
        "P003-MboI10kb.txt":HU+"MAPS_data_files/hg38/genomic_features/F_GC_M_MboI_10Kb_el.GRCh38.txt",
        "P003-supp.pdf":"https://pmc-oa-opendata.s3.amazonaws.com/PMC12804090.1/41586_2025_9890_MOESM1_ESM.pdf",
        "P046-browser.json":SESSION,"P046-bag.tgz":NEBAG,
        "P046-merged.sh":P046+"DataProcessing/PLAC-seq/vRG_hg38_deep_Arima-MAPS_v2.0.sh",
        "P046-replicate.sh":P046+"DataProcessing/PLAC-seq/IJ351_hg38_Arima-MAPS_v2.0.sh",
        "P046-annotation.R":P046+"Fig2/CorPlacRNA.R",
        "P046-canonical-arima.sh":HU+"Arima_Genomics/Arima-MAPS_v2.0.sh",
        "P046-arcformat.R":HU+"bin/utils/bedpe2tabix.R",
        "P046-Hu-regression.r":HU+"bin/MAPS/MAPS_regression_and_peak_caller.r",
        "P046-ijuric-regression.r":"https://raw.githubusercontent.com/ijuric/MAPS/21222de72b30457365af378a84e27a9b05f86e36/bin/MAPS/MAPS_regression_and_peak_caller.r"}
    with tarfile.open(path/"P046-bag.tgz") as bag:
        member, = [n for n in bag.getnames() if n.endswith("/fetch.txt")]
        url, = [line.decode().split("\t")[0] for line in bag.extractfile(member)
                if b"Analysis_PLAC-seq.tgz" in line]
        refs["P046-processed-bag.tgz"]=url
    for item in json.loads((path/"P003-github.json").read_text())["tree"]:
        n=item["path"]
        if "/Combine-loop-predictions/" in n and n.endswith(".bedpe"):
            name=Path(n).name
            b=(path/name).read_bytes()
            assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==item["sha"]
            refs[name]=P003+n
    for label in ["H1","HFF"]:
        j=json.loads((path/f"P003-joint-{label}.json").read_text())
        f=path/f"P003-{label}-released-union.bedpe.gz"
        assert hashlib.md5(f.read_bytes()).hexdigest()==j["md5sum"]
        refs[f.name]=j["open_data_url"]
    for tr in json.loads((path/"P046-browser.json").read_text())["tracks"]:
        if tr.get("name")=="Anchor":
            refs["P046-anchors.bb"]=tr["url"]
        elif tr.get("type")=="longrange" and tr["name"].endswith("_PLAC"):
            refs[tr["name"]+".arcplot.gz"]=tr["url"]
    assert len([v for v in refs if v.endswith(".arcplot.gz")])==4
    return refs


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["sources","range-receipt","out"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    r=json.loads(a.range_receipt.read_text())
    refs=sources(a.sources)
    def store(name):
        f=a.sources/name
        row=dict(name=name,source=refs[name],bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest())
        if name=="P003-chr21-source.bgzf":
            assert row["bytes"]==r["bytes"] and row["sha256"]==r["sha256"]
            row["source_range_header"]=f"bytes={r['source_range_start']}-{r['source_range_end']}"
            row["parent_accession"]="4DNFI5NBOQL6"
        return mirror_original(f,name,row,PREFIX)
    with ThreadPoolExecutor(max_workers=6) as workers:
        objects=list(workers.map(store,sorted(refs)))
    with a.out.open("x") as out:
        json.dump(dict(schema_version=1,status="PASS",prefix=PREFIX,total_bytes=sum(x["bytes"] for x in objects),objects=objects),out,indent=2)
        out.write("\n")


if __name__=="__main__": main()
