"""Restore the exact recorded dependency artifacts and build the locked original R package on Ubuntu."""
import argparse,hashlib,json,os,subprocess,tarfile
from pathlib import Path
from urllib.request import Request,urlopen
from original_install import block,digest,requirements

def main(receipt,cache,library,check):
    record=json.loads(receipt.read_text())
    cache.mkdir(mode=0o700,parents=True,exist_ok=True)
    source=cache/"nichenetr-v2.2.0-official.tar.gz"
    def obtain(url,name,sha):
        if (cache/name).is_file() and digest(cache/name)==sha:return cache/name
        for item in (cache/("rspm-"+name),cache/"pkg-cache"/name,cache/"pkg-cache"/("rspm-"+name)):
            if item.is_file() and digest(item)==sha:return item
        req=Request(url,headers={"User-Agent":"R/4.6.2 R (4.6.2 x86_64-pc-linux-gnu x86_64 linux-gnu)"})
        with urlopen(req,timeout=180) as response:payload=response.read()
        if hashlib.sha256(payload).hexdigest()!=sha:raise ValueError("Published checksum mismatch for "+name)
        dst=cache/name
        if dst.exists():raise FileExistsError("A different archive already occupies "+str(dst))
        dst.write_bytes(payload);return dst
    source=obtain(record["source"],source.name,record["source_sha256"])
    archives={};info={}
    for item in record["installed_binary_dependencies"]:
        name=item["package"]
        path=obtain(item["url"],name+"_"+item["version"]+".tar.gz",item["sha256"])
        with tarfile.open(path) as t:
            assert (name+"/Meta/package.rds" in t.getnames())==item["binary"]
            info[name]=block(t.extractfile(name+"/DESCRIPTION").read().decode())
        assert info[name]["Version"]==item["version"] and info[name]["Package"]==name
        archives[name]=(path,item["binary"])
    if check:
        print("Verified official source and",len(archives),"locked dependency archives");return
    if not library:raise ValueError("Supply --library NEW_R_LIBRARY (empty) for a restore")
    library=library.resolve()
    if library.exists() and any(library.iterdir()):raise ValueError("Choose an empty --library for an isolated restore")
    library.mkdir(exist_ok=True,parents=True,mode=0o700)
    env=dict(os.environ,R_LIBS_USER=str(library),OPENBLAS_NUM_THREADS="1")
    def run(*args):return subprocess.run(args,env=env,check=True)
    check_r='stopifnot(identical(R.version.string,commandArgs(TRUE)[1]))'
    run("Rscript","--vanilla","-e",check_r,record["interpreter"])
    for name,(path,binary) in archives.items():
        if binary:
            with tarfile.open(path) as t:
                for member in t.getmembers():
                    assert member.name.split("/")[0]==name and (library/name) in ((library/member.name).resolve(),*(library/member.name).resolve().parents)
                t.extractall(library,filter="data")
    pending={name for name,(path,binary) in archives.items() if not binary}
    while pending:
        ready=[n for n in sorted(pending) if all(k not in pending for k,_,_ in requirements(info[n]))]
        if not ready:raise RuntimeError("Unresolved source dependencies "+str(sorted(pending)))
        for n in ready:run("R","CMD","INSTALL","-l",library,"--no-docs","--no-multiarch",archives[n][0]);pending.remove(n)
    run("R","CMD","INSTALL","-l",library,"--no-docs","--no-multiarch",source)
    code='loadNamespace("nichenetr");z<-sort(loadedNamespaces());cat(paste(z,vapply(z,function(x) as.character(packageVersion(x)),character(1)),sep="\\t"),sep="\\n")'
    loaded=subprocess.check_output(["Rscript","--vanilla","-e",code],env=env,text=True)
    actual=dict(s.split("\t") for s in loaded.splitlines() if "\t" in s)
    baseline=record["loaded_namespace_versions"]
    mismatch=sorted(k for k in baseline if actual.get(k)!=baseline[k])
    if mismatch:raise RuntimeError("Restore the system R-library versions specified in ORIGINAL-RUNTIME.json for "+", ".join(mismatch))
if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("runtime_receipt",type=Path);parser.add_argument("cache",type=Path)
    parser.add_argument("--library",type=Path);parser.add_argument("--check-only",action="store_true")
    a=parser.parse_args();main(a.runtime_receipt,a.cache,a.library,a.check_only)
