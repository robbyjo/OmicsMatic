"""Install the official GPL-3 NicheNet tag with compatible R-universe binary dependencies on Ubuntu."""
import argparse, concurrent.futures, gzip, hashlib, json, os, re, subprocess, tarfile
from pathlib import Path
from urllib.request import Request, urlopen

PIN="f9906f3a51ddc09405a04ece9de375688e03facb"
PREFIX=Path.home()/".local/opt/omicsmatic/nichenet/2.2.0"
REPOS=["https://cran.r-universe.dev/bin/linux/noble-x86_64/4.6/src/contrib",
       "https://bioc.r-universe.dev/bin/linux/noble-x86_64/4.6/src/contrib"]
SOURCE="https://codeload.github.com/saeyslab/nichenetr/tar.gz/"+PIN
def block(s):
    return dict(line.split(": ",1) for line in re.sub(r"\n[ \t]+"," ",s).splitlines() if ": " in line)
def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def get(u):
    with urlopen(Request(u,headers={"User-Agent":"OmicsMatic NicheNet research installer"}),timeout=180) as f:return f.read()
def save(p,x):p.write_text(json.dumps(x,indent=2)+"\n")
def version(v):return tuple(int(k) if k.isnumeric() else k for k in re.split(r"[.-]",v))
def requirements(meta):
    for key in ["Depends","Imports","LinkingTo"]:
        for word in meta.get(key,"").split(","):
            m=re.fullmatch(r"\s*([A-Za-z][\w.]*)\s*(?:\((>=|<=|>|<|==)\s*([^)]*)\))?\s*",word)
            if m and m.group(1)!="R":yield m.groups()
def main(root):
    os.umask(0o077);root.mkdir(parents=True,exist_ok=True)
    lib=PREFIX/"R-library";lib.mkdir(parents=True,exist_ok=True)
    cache=root/"pkg-cache";cache.mkdir(exist_ok=True)
    env=dict(os.environ,R_LIBS_USER=str(lib),OPENBLAS_NUM_THREADS="1")
    def R(code):return subprocess.check_output(["Rscript","--vanilla","-e",code],env=env,text=True)
    assert '4.6.' in R("cat(as.character(getRversion()))")
    src=root/"nichenetr-v2.2.0-official.tar.gz"
    if not src.exists():src.write_bytes(get(SOURCE))
    with tarfile.open(src) as t:
        key=next(m for m in t.getmembers() if re.fullmatch(r"[^/]+/DESCRIPTION",m.name))
        desc=block(t.extractfile(key).read().decode())
    assert desc["License"]=="GPL-3" and desc["Version"]=="2.2.0"
    index={}
    for base in REPOS:
        for text in gzip.decompress(get(base+"/PACKAGES.gz")).decode().strip().split("\n\n"):
            m=block(text)
            if m.get("Package"):index[m["Package"]]=(base,m)
    installed={k:v for k,v in [line.split("\t") for line in R('i<-installed.packages(lib.loc=setdiff(.libPaths(),Sys.getenv("R_LIBS_USER")));cat(paste(i[,"Package"],i[,"Version"],sep="\\t"),sep="\\n")').splitlines()]}
    selected={};seen=set()
    def add(meta):
        for name,op,minimum in requirements(meta):
            if (name,op,minimum) in seen:continue
            seen.add((name,op,minimum))
            v=installed.get(name)
            if v:
                if not op:continue
                a,b=version(v),version(minimum)
                if {"<=":a<=b,">=":a>=b,"<":a<b,">":a>b,"==":a==b}[op]:continue
            if name in selected:continue
            if name not in index:raise RuntimeError("Missing binary dependency "+name)
            url,n=index[name];selected[name]=(url,n);add(n)
    add(desc)
    def install(item):
        name,(base,m)=item;archive=cache/(name+"_"+m["Version"]+".tar.gz")
        if not archive.exists():
            payload=get(base+"/"+m["Path"])
            assert hashlib.sha256(payload).hexdigest()==m["SHA256"],name
            archive.write_bytes(payload)
        assert digest(archive)==m["SHA256"]
        resource=base+"/"+m["Path"]
        with tarfile.open(archive) as t:binary=name+"/Meta/package.rds" in t.getnames()
        if not binary:
            # R-universe supplies source when a compatible compiled build is unavailable.
            # Request the same version from Posit's explicit Ubuntu/R minor-version binary index.
            url="https://packagemanager.posit.co/cran/__linux__/noble/latest/src/contrib/"+archive.name
            target=cache/("rspm-"+archive.name)
            if not target.exists():
                try:
                    req=Request(url,headers={"User-Agent":"R/4.6.2 R (4.6.2 x86_64-pc-linux-gnu x86_64 linux-gnu)"})
                    with urlopen(req,timeout=120) as f:data=f.read()
                    target.write_bytes(data)
                except OSError:pass
            if target.exists():
                with tarfile.open(target) as t:binary=name+"/Meta/package.rds" in t.getnames()
                if binary:archive=target;resource=url
        dest=lib/name
        if dest.exists() and not (dest/"Meta/package.rds").is_file():
            assert dest.parent==lib and not dest.is_symlink();dest.rename(cache/("unbuilt-"+name))
        if binary and not (dest/"Meta/package.rds").exists():
            with tarfile.open(archive) as t:
                for e in t:
                    assert e.name.split("/")[0]==name and dest.resolve() in ((lib/e.name).resolve(),*(lib/e.name).resolve().parents)
                t.extractall(lib,filter="data")
        return dict(package=name,version=m["Version"],url=resource,sha256=digest(archive),bytes=archive.stat().st_size,binary=binary)
    print("binary dependencies",len(selected),flush=True)
    with concurrent.futures.ThreadPoolExecutor(8) as pool:results=list(pool.map(install,sorted(selected.items())))
    save(root/"binary-deps.json",results)
    pending={item['package'] for item in results if not item['binary']}
    while pending:
        ready=[name for name in pending if all(k not in pending for k,_,_ in requirements(selected[name][1]))]
        if not ready:raise RuntimeError('Missing mutually dependent source prerequisites: '+str(pending))
        for name in ready:
            m=selected[name][1];archive=cache/(name+'_'+m['Version']+'.tar.gz')
            if not (lib/name/'Meta/package.rds').exists():subprocess.run(['R','CMD','INSTALL','-l',lib,'--no-docs','--no-multiarch',archive],env=env,check=True)
            pending.remove(name)
    subprocess.run(["R","CMD","INSTALL","-l",lib,"--no-docs","--no-multiarch",src],env=env,check=True)
    code='suppressPackageStartupMessages(library(nichenetr));stopifnot(as.character(packageVersion("nichenetr"))=="2.2.0");cat(as.character(packageVersion("nichenetr")))'
    assert R(code).strip()=="2.2.0"
    all_versions=R('i<-installed.packages();ns<-loadNamespace("nichenetr");z<-sort(loadedNamespaces());cat(paste(z,vapply(z,function(x) as.character(packageVersion(x)),character(1)),sep="\\t"),sep="\\n")')
    save(root/"ORIGINAL-RUNTIME.json",dict(status="PASS",version="2.2.0",commit=PIN,source=SOURCE,source_sha256=digest(src),
        license=desc["License"],interpreter=R("cat(R.version.string)"),private_r_library="$HOME/.local/opt/omicsmatic/nichenet/2.2.0/R-library",
        loaded_namespace_versions=dict(x.split("\t") for x in all_versions.splitlines()),installed_binary_dependencies=results))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);main(p.parse_args().root.resolve())
