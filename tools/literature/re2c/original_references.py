"""Pin the release, its numerical calibration and complete public reference object readbacks."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys
import tarfile
import urllib.request
from original_inputs import PIN,SOURCE,save,sha

def cloud(name,p,url):
    uri="gs://fhs-data/joehanes/omicsmatic/references/re2c/1.06/"+name
    prev=sp.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True,capture_output=True)
    if prev.returncode:sp.run(["gcloud","storage","cp","--if-generation-match=0",p,uri],check=True)
    meta=json.loads(sp.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    gen=uri+"#"+str(meta["generation"])
    with sp.Popen(["gcloud","storage","cat",gen],stdout=sp.PIPE) as command:
        h=hashlib.file_digest(command.stdout,"sha256").hexdigest();assert command.wait()==0 and h==sha(p)
    assert int(meta["size"])==p.stat().st_size
    return dict(source=url,object=uri,generation=str(meta["generation"]),bytes=int(meta["size"]),sha256=h,crc32c=meta.get("crc32c_hash") or meta.get("crc32c"),fully_reread=True,restore=["gcloud","storage","cp",gen,name])
def main(r):
    d=r/"refs";d.mkdir(exist_ok=True);url="https://codeload.github.com/cuelee/RE2C/tar.gz/"+PIN;tgz=d/("RE2C-"+PIN+".tar.gz")
    if not tgz.exists():urllib.request.urlretrieve(url,tgz)
    with tarfile.open(tgz) as archive:
        counts=0;root={}
        for m in archive:
            if not m.isfile():continue
            parts=Path(m.name).parts
            assert parts[0]=="RE2C-"+PIN and len(parts)>1 and ".." not in parts
            name=str(Path(*parts[1:]));raw=archive.extractfile(m).read();target=SOURCE/name
            target.parent.mkdir(parents=True,exist_ok=True)
            if not target.exists():target.write_bytes(raw);target.chmod(m.mode&0o755)
            assert target.read_bytes()==raw
            root[name]=hashlib.sha256(raw).hexdigest();counts+=1
    assert "1.06" in (SOURCE/"data/versioninfo").read_text()
    refs=[cloud(tgz.name,tgz,url),cloud("RE2C.RData",SOURCE/"data/RE2C.RData","https://raw.githubusercontent.com/cuelee/RE2C/"+PIN+"/data/RE2C.RData")]
    save(r/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=refs))
    s='load("data/RE2C.RData");cat(R.version.string,";",as.character(packageVersion("mvtnorm")),";",paste(dim(RE2C_table),collapse="x"),";",paste(dim(FEtlow_table),collapse="x"),";",length(RE2Cor.list),";",paste(dim(RE2Cor.list[[1]]),collapse="x"),sep="")'
    version,package,score,threshold,correction,grid=sp.check_output(["Rscript","--vanilla","-e",s],cwd=SOURCE,text=True).split(";")
    assert score==threshold=="49x1000" and correction=="6" and grid=="11x1000"
    save(r/"ORIGINAL-RUNTIME.json",dict(status="PASS",release="1.06",commit=PIN,version_date="2021-03-01",git_tags=[],license="GPL-3.0",source=url,source_files_verified=counts,install="$HOME/.local/opt/omicsmatic/re2c/1.06",R=version,mvtnorm=package,source_sha256={k:root[k] for k in ["LICENSE","RE2C.bash","R/runAnalysis.R","R/LS.R","R/RE2C.R","data/RE2C.RData","data/versioninfo","example/example_input.txt","example/example_cor.txt"]},calibrations=dict(study_count=[2,50],conditional_tail_dimensions=score,threshold_dimensions=threshold,correlation_tables=int(correction),correction_table_dimensions=grid)))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve())
