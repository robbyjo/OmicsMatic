"""Preserve and fully restore the unmodified public P107 study inputs by GCS generation."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13649558.1/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/snptest/P107-v1/"
FILES = {
    "41588_2026_2713_MOESM1_ESM.pdf": (PMC+"41588_2026_2713_MOESM1_ESM.pdf",7610630,"7f5086b82c8cb3562c88ddb192b4336a59cc010fdabadbefc7bd790be8bc88a7"),
    "41588_2026_2713_MOESM4_ESM.xlsx": (PMC+"41588_2026_2713_MOESM4_ESM.xlsx",508197,"7d398726e5627538ce89f4165de166114b6fda7073c10d294a5a3313fb32a1d3"),
    "APOEstratGWAS-v1.0.zip": ("https://zenodo.org/api/records/21358787/files/JesperQT/APOEstratGWAS-v.1.0.zip/content",3998,"cabc4b9078ef17d81249d02b3042226e1688389440e44859ce7846629c88bcad"),
}


def archive(folder):
    objects=[]
    for name,(url,size,digest) in FILES.items():
        p=folder/name
        if not p.exists():
            with urllib.request.urlopen(url,timeout=60) as f:
                b=f.read(size+1)
            if len(b)!=size or hashlib.sha256(b).hexdigest()!=digest:
                raise ValueError("Unexpected downloaded bytes for "+name)
            with p.open("xb") as f:
                f.write(b)
        raw=p.read_bytes()
        if len(raw)!=size or hashlib.sha256(raw).hexdigest()!=digest:
            raise ValueError("Unexpected source bytes for "+name)
        uri=PREFIX+name
        cmd=["gcloud","storage","objects","describe",uri,"--format=json"]
        stat=subprocess.run(cmd,capture_output=True)
        if stat.returncode:
            subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],check=True)
            stat=subprocess.run(cmd,capture_output=True,check=True)
        meta=json.loads(stat.stdout)
        gen=str(meta["generation"])
        version=uri+"#"+gen
        if subprocess.check_output(["gcloud","storage","cat",version])!=raw:
            raise ValueError("Full versioned restoration disagrees for "+name)
        row={"local_name":name,"source":url,"bytes":size,"sha256":digest,"uri":uri,"generation":gen,
             "gcs_crc32c":meta["crc32c_hash"],"full_generation_readback":True,
             "restore":["gcloud","storage","cp",version,name]}
        if name.endswith(".zip"):
            if hashlib.md5(raw).hexdigest()!="54a5ca69ab90d62701472fd0d11ae084":
                raise ValueError("Zenodo checksum mismatch")
            row.update(cited_concept_doi="10.5281/zenodo.21358786",version_doi="10.5281/zenodo.21358787",
                       archive_version="v.1.0",license="CC BY 4.0",creators=["JesperQT","nsandau"],
                       git_commit="1f733e5efbe8a31fa6b86e085c24989fe839775f")
        objects.append(row)
    return {"paper":"P107","objects":objects}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source_dir",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    args.source_dir.mkdir(exist_ok=True,parents=True)
    result=archive(args.source_dir)
    with args.output.open("x",encoding="utf-8",newline="\n") as out:
        json.dump(result,out,indent=2)
        out.write("\n")
