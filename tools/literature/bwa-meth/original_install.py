"""Restore the original P174 BWA-meth, BWA, Python, toolshed and SAMtools package closure."""
import concurrent.futures, hashlib, json, os, re, shutil, subprocess, sys, tarfile, urllib.error, urllib.request
from pathlib import Path

def sha(file,algorithm="sha256"):
    with Path(file).open("rb") as f:return hashlib.file_digest(f,algorithm).hexdigest()

def fetch(url, output):
    req=urllib.request.Request(url,headers={"User-Agent":"OmicsMatic scientific runtime validation"})
    with urllib.request.urlopen(req,timeout=45) as resp, output.open("wb") as out: shutil.copyfileobj(resp,out)
def main(work, prefix):
    refs=work/"refs"; build=work/"build"; refs.mkdir(exist_ok=True,parents=True);build.mkdir(exist_ok=True)
    lock=refs/"nf.yaml"; lock_url="https://raw.githubusercontent.com/StephanHolgerD/methylmappdedupmethyldackelsnakemake/bf4280b304215de76843e9d646c92d1e1fa6d106/envs/nf.yaml"
    if not lock.exists(): fetch(lock_url,lock)
    pins={m[1]:(m[2],m[3]) for m in re.finditer(r"^  - ([^= ]+)=([^= ]+)=([^\s]+)$",lock.read_text(),re.M)}
    closure={}; queue={"bwameth","samtools"}
    def resolve(name):
        version,build_id=pins[name];filename=f"{name}-{version}-{build_id}.tar.bz2";p=refs/filename
        bio=name in {"bwa","bwameth","samtools","toolshed","htslib"}
        dirs=["noarch","linux-64"] if name in {"bwameth","toolshed","ca-certificates"} else ["linux-64","noarch"]
        channels=["bioconda","conda-forge"] if bio else ["conda-forge","bioconda"]
        for channel in channels:
            for system in dirs:
                url=f"https://conda.anaconda.org/{channel}/{system}/{filename}"
                try:
                    with urllib.request.urlopen(urllib.request.Request(url,method="HEAD"),timeout=25) as resp: size=int(resp.headers.get("Content-Length") or 0)
                except urllib.error.HTTPError as e:
                    if e.code==404: continue
                    raise
                if not p.exists() or (size and p.stat().st_size!=size): fetch(url,p)
                with tarfile.open(p) as t: spec=json.loads(t.extractfile("info/index.json").read())
                assert (spec["name"],spec["version"],spec["build"])==(name,version,build_id)
                return {"name":name,"version":version,"build":build_id,"file":filename,"url":url,"sha256":sha(p),"md5":sha(p,"md5"),"bytes":p.stat().st_size,"dependencies":spec["depends"]}
        raise RuntimeError(f"No release package for {name} {version} {build_id}")
    while queue:
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
            for row in pool.map(resolve,sorted(queue)): closure[row["name"]]=row
        queue={d.split()[0] for row in closure.values() for d in row["dependencies"] if not d.startswith("__")}-set(closure)
    packages=[closure[k] for k in sorted(closure)]
    (work/"ORIGINAL-PACKAGES.json").write_text(json.dumps({"lock":lock_url,"lock_sha256":sha(lock),"packages":packages},indent=2)+"\n")
    linker=build/"mamba/bin/micromamba"
    if not linker.exists():
        mamba=refs/"micromamba-2.0.5.tar.bz2";fetch("https://micro.mamba.pm/api/micromamba/linux-64/2.0.5",mamba)
        with tarfile.open(mamba) as t:t.extract("bin/micromamba",build/"mamba",filter="data")
    explicit=build/"packages.txt";explicit.write_text("@EXPLICIT\n"+"".join((refs/r["file"]).as_uri()+"#"+r["md5"]+"\n" for r in packages))
    if not (prefix/"conda-meta/history").is_file():
        env={**os.environ,"MAMBA_ROOT_PREFIX":str(build/"mamba-cache")}
        subprocess.run([str(linker),"--no-rc","create","-y","--offline","--always-copy","--prefix",str(prefix),"--file",str(explicit)],env=env,check=True)
    for row in packages:
        installed=prefix/"conda-meta"/(row['file'][:-8]+'.json')
        assert installed.is_file(),installed
    exe=prefix/"bin";env={**os.environ,"PATH":str(exe)+":"+os.environ["PATH"],"PYTHONNOUSERSITE":"1"}
    def output(args):
        r=subprocess.run([str(a) for a in args],env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=False)
        return r.stdout.decode(errors="replace").splitlines()
    versions={"bwameth":output([exe/"bwameth.py","--version"]),"bwa":[r for r in output([exe/"bwa"]) if "Version:" in r],"samtools":output([exe/"samtools","--version"])[:2],"python":output([exe/"python","--version"]),"toolshed":closure["toolshed"]["version"]}
    assert any("0.2.2" in s for s in versions["bwameth"]) and "0.7.17" in str(versions["bwa"]) and "1.11" in str(versions["samtools"]) and "3.8.8" in str(versions["python"]),versions
    report={"status":"PASS","source_tag":"v0.2.2","source_commit":"eb91baf0ebccf7a5b1ef17b6aae3c560a5776829","license":"MIT","runtime":"$HOME/.local/opt/omicsmatic/bwa-meth/0.2.2","study_lock":lock_url,"versions":versions,"packages":len(packages),"executable_sha256":{n:sha(exe/n) for n in ("bwameth.py","bwa","samtools","python")}}
    (work/"ORIGINAL-RUNTIME.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
