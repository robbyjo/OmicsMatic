"""Restore measured SIRV releases and independent, published long-read quantifications."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import time
import requests

RECORDS={"7121404":("Lexogen.SIRV_Set4.reference.zip",),
         "7611877":("Lexogen.SIRVs.Set4.ONT_cDNA.R10.4.sorted.bam","Lexogen.SIRVs.Set4.ONT_cDNA.R10.4.sorted.bam.bai",
                    "Lexogen.SIRVs.Set4.ONT_cDNA.R9.4.Q12.sorted.bam","Lexogen.SIRVs.Set4.ONT_cDNA.R9.4.Q12.sorted.bam.bai"),
         "8180604":("report_data_sirv_analysis.tgz","report_data_sequin_analysis.tgz","report_data_pacbio_analysis.tgz")}

def digest(path,name):
    with path.open("rb") as stream:return hashlib.file_digest(stream,name).hexdigest()

def get(url,path,md5="",size=0):
    for attempt in range(7):
        if path.is_file() and (not size or path.stat().st_size==size) and (not md5 or digest(path,"md5")==md5):return
        try:
            temp=path.with_name(path.name+".partial")
            with requests.get(url,stream=True,timeout=(12,90)) as response:
                response.raise_for_status()
                with temp.open("wb") as out:
                    for data in response.iter_content(1<<20):out.write(data)
            if size and temp.stat().st_size!=size:raise ValueError("size mismatch: "+str(temp))
            if md5 and digest(temp,"md5")!=md5:raise ValueError("digest mismatch: "+str(temp))
            temp.replace(path);return
        except (requests.RequestException,ValueError):
            if attempt==6:raise
            time.sleep(3+attempt)

def collect(root):
    refs=root/"refs";refs.mkdir(exist_ok=True,parents=True)
    release={};tasks={}
    for rec,names in RECORDS.items():
        entry=refs/("record-"+rec+".json");get("https://zenodo.org/api/records/"+rec,entry)
        metadata=json.loads(entry.read_bytes())
        release[rec]={f["key"]:f for f in metadata["files"]}
        for name in names:
            f=release[rec][name];tasks[name]=(f["links"]["self"],refs/name,f["checksum"].split(":")[1],f["size"])
    early=release["7121404"]["Lexogen.SIRVs.Set4.ONT_cDNA.R10.4.HQ.sorted.bam"]
    newer=release["7611877"]["Lexogen.SIRVs.Set4.ONT_cDNA.R9.4.Q12.sorted.bam"]
    assert early["checksum"]==newer["checksum"] and early["size"]==newer["size"]
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        list(pool.map(lambda entry:get(*entry),tasks.values()))
    supplemental={}
    pmc="https://pmc-oa-opendata.s3.amazonaws.com/"
    for pid,files in [("PMC10344776.1",["PMC10344776.1.xml","41587_2022_1565_MOESM1_ESM.pdf","41587_2022_1565_MOESM4_ESM.xlsx"]),
                      ("PMC11345431.1",["PMC11345431.1.xml","41467_2024_51584_MOESM1_ESM.pdf","41467_2024_51584_MOESM7_ESM.zip"])]:
        for filename in files:supplemental[filename]=pmc+pid+"/"+filename
    repository="https://raw.githubusercontent.com/Genentech/Isosceles_paper/e91a408d7c9994241dc96040edb228ca8659028d/"
    for dataset in ["sirv","sequin","pacbio"]:
        for suffix in ["Rmd","html"]:
            name=dataset+"_benchmarks."+suffix
            supplemental["reports-"+name]=repository+"reports/"+name
    for dataset in ["sirv","sequin"]:
        supplemental[dataset+"_analysis-run.sh"]=repository+dataset+"_analysis/run.sh"
    name="gffcompare-0.12.6.Linux_x86_64.tar.gz"
    supplemental[name]="https://github.com/gpertea/gffcompare/releases/download/v0.12.6/"+name
    supplements=[]
    for name,url in supplemental.items():
        path=refs/name;get(url,path)
        supplements.append(dict(name=name,url=url,bytes=path.stat().st_size,sha256=digest(path,"sha256")))
    # Expand the actual downloaded inputs, with tarfile's data-only path checks.
    import tarfile
    import zipfile
    primary=root/"data/primary"; primary.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(refs/"Lexogen.SIRV_Set4.reference.zip") as ar:
        for member in ar.namelist():
            if Path(member).is_absolute() or ".." in Path(member).parts:raise ValueError(member)
        ar.extractall(primary)
    for ds in ("sirv","sequin","pacbio"):
        dst=root/"data"/ds; dst.mkdir(parents=True,exist_ok=True)
        with tarfile.open(refs/("report_data_"+ds+"_analysis.tgz")) as ar:ar.extractall(dst,filter="data")
    recs=[dict(name=n,url=t[0],bytes=t[3],md5=t[2],sha256=digest(t[1],"sha256")) for n,t in sorted(tasks.items())]
    (root/"source-files.json").write_text(json.dumps(dict(objects=recs,documentary_sources=supplements,misnamed_early_release=dict(original=early["key"],corrected=newer["key"],md5=newer["checksum"])),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);collect(p.parse_args().root)
