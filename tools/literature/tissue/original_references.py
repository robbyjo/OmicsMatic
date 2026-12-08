"""Restore and verify the authentic PyPI release, MIT publication snapshot and P009 upstream links."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import urllib.request as url
import zipfile
from original_qualify import sha,save

METHOD="ffc35998004ecf44eaf2aedf774c2f6a2292e7b9"
STUDY="6fc8c3fb245d52b0c5b7abcc06e9d781d950169c"
SOURCE="https://github.com/sunericd/TISSUE.git"

def fetch(urlstr,p):
    data=url.urlopen(urlstr,timeout=90).read();p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists():assert p.read_bytes()==data
    else:p.write_bytes(data)

def gs(path,link):
    obj="gs://fhs-data/joehanes/omicsmatic/references/tissue/"+path.name
    p=subprocess.run(["gcloud","storage","objects","describe",obj,"--format=value(generation)"],capture_output=True)
    if p.returncode:subprocess.run(["gcloud","storage","cp","--if-generation-match=0",path,obj],check=True)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",obj,"--format=json"]))
    key=obj+"#"+str(meta["generation"])
    with subprocess.Popen(["gcloud","storage","cat",key],stdout=subprocess.PIPE) as p:
        digest=hashlib.file_digest(p.stdout,"sha256").hexdigest();assert p.wait()==0 and digest==sha(path)
    assert int(meta["size"])==path.stat().st_size
    return dict(uri=obj,generation=str(meta["generation"]),sha256=digest,bytes=path.stat().st_size,crc32c=meta.get("crc32c_hash") or meta["crc32c"],
                fully_reread=True,source=link,restore=["gcloud","storage","cp",key,path.name])

def main(r):
    r.mkdir(parents=True,exist_ok=True);s=r/"source"
    if not s.exists():subprocess.run(["git","clone","--quiet",SOURCE,s],check=True)
    def git(*args):return subprocess.check_output(["git","-C",s,*args])
    license_text=git("show",METHOD+":LICENSE").decode()
    assert "Permission is hereby granted, free of charge" in license_text and "MIT License" in git("show",METHOD+":pyproject.toml").decode()
    archive=r/("TISSUE-"+METHOD+".tar.gz")
    if not archive.exists():subprocess.run(["git","-C",s,"archive","--format=tar.gz","-o",archive,METHOD],check=True)
    attrs=json.load(url.urlopen("https://pypi.org/pypi/tissue-sc/1.0.1/json"))
    ent=next(e for e in attrs["urls"] if e["filename"].endswith(".whl"))
    wheel=r/ent["filename"];fetch(ent["url"],wheel)
    assert sha(wheel)==ent["digests"]["sha256"]=="4721fdbdf2764e3d7fc3ace06227a2e5293b33ce0c30c83364dd8686edc0b37c"
    with zipfile.ZipFile(wheel) as z:
        for name in z.namelist():
            destination=(r/"wheel"/name).resolve()
            assert r.resolve()/"wheel" in destination.parents
        z.extractall(r/"wheel")
    base="https://raw.githubusercontent.com/sunericd/spatial_aging_clocks/"+STUDY+"/scripts/imputation/TISSUE/"
    paper={}
    for f in ["tissue/"+x for x in ["__init__.py","main.py","downstream.py","utils.py","experiments.py","SpaGE/__init__.py","SpaGE/main.py","SpaGE/principal_vectors.py","SpaGE/dimensionality_reduction.py"]]:
        path=r/"paper"/f;fetch(base+f,path);paper[f]=dict(url=base+f,sha256=sha(path))
    release={}
    for name in ["main.py","downstream.py","__init__.py"]:
        f="tissue/"+name
        assert git("show",METHOD+":"+f)==(r/"wheel"/f).read_bytes()
        release[f]=sha(r/"wheel"/f)
    tutorial={}
    for name in ["Locations.txt","Spatial_count.txt","scRNA_count.txt"]:
        f="tests/data/"+name
        assert git("show",METHOD+":"+f)==(s/f).read_bytes()
        tutorial[name]=sha(s/f)
    references=[gs(archive,"https://github.com/sunericd/TISSUE/tree/"+METHOD),gs(wheel,ent["url"])]
    save(r/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=references,tutorial_source_sha256=tutorial,
        p009_source_commit=STUDY,p009_public_restore_links=paper,pypi_release_sha256=release,method_commit=METHOD,
        scope="MIT publication snapshot including tutorial data and published PyPI wheel copied to GCS. Restore the study-specific source files directly from their immutable author links."))
if __name__=="__main__":main(Path(sys.argv[1]))
