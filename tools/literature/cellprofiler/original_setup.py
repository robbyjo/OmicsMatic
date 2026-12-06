"""Install an immutable, rootless official CellProfiler Linux image for headless study workflows."""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import time
import urllib.request as http

REPO = "cellprofiler/cellprofiler"
REGISTRY = "https://registry-1.docker.io/v2/" + REPO
MANIFESTS = {
    "4.2.4": "4632ff505913f08f2dbb25254dbc2d21d30e88ee3062edd45eb74d28f1ef20e4",
    "4.2.5": "8ee98e528793cb2cce5f8e6d36fb4010d7fb85ea4c1f97acf3457ff6c06d9738",
    "4.2.6": "e9d6ec33e06981afa4d6f978f824631d3cf4f12815e6d85209412995456b906f",
}
HOST_PACKAGES = {
    "pool/universe/p/proot/proot_5.1.0-1.3_amd64.deb":
        "01a5d27c4ac16e184bdb356c9e69fa7d494325ac653c4cd64fae4c3fc63cdbbb",
    "pool/main/t/talloc/libtalloc2_2.4.2-1build2_amd64.deb":
        "c9728388084bdccdbcfb3e97358535431855f4ce57992c2a775534dc1bd4935f",
    "pool/universe/u/umoci/umoci_0.4.7+ds-4ubuntu0.24.04.3_amd64.deb":
        "3e943ee618a610c8fec181c7f2aa06f149e5292dfe73b70bf64901db744a776d",
}
OCI = "application/vnd.oci.image."
LAUNCHER = """#!/usr/bin/python3
import json,os,sys
from pathlib import Path
base=Path(__file__).resolve().parents[1]
guest=base/"image/rootfs"
cfg=json.loads((base/"guest-environment.json").read_text())
env=dict(os.environ)
hostlib=str(base/"support/usr/lib/x86_64-linux-gnu")
env["LD_LIBRARY_PATH"]=hostlib
scratch=Path(env.get("TMPDIR","/tmp")).resolve()
env["PROOT_TMP_DIR"]=str(scratch)
guest_vars=dict(entry.split("=",1) for entry in cfg)
for key in ("HOME","TMPDIR","TMP","TEMP","XDG_CACHE_HOME","XDG_CONFIG_HOME","MPLCONFIGDIR","USER","LOGNAME","OPENBLAS_NUM_THREADS","OMP_NUM_THREADS"):
    if key in env: guest_vars[key]=env[key]
binds={"/dev","/proc","/sys","/tmp","/home",os.getcwd(),str(scratch)}
for arg in sys.argv[1:]:
    p=Path(arg)
    if p.is_absolute():
        if p.exists(): binds.add(str(p))
        elif p.parent.is_dir(): binds.add(str(p.parent))
args=[str(base/"support/usr/bin/proot"),"-r",str(guest),"-w",os.getcwd()]
for path in sorted(binds,key=lambda name:(name.count("/"),name)):
    if path!="/" and Path(path).exists():args.extend(["-b",path])
args+=["/usr/bin/env","-i"]+[key+"="+v for key,v in guest_vars.items()]+["/opt/venv/bin/cellprofiler",*sys.argv[1:]]
os.execve(args[0],args,env)
"""


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(4*1024*1024),b""):
            h.update(block)
    return h.hexdigest()


def fetch(url, dest, checksum, size=None, registry=False):
    if dest.is_file():
        if (size is None or dest.stat().st_size == size) and sha(dest) == checksum:
            return
        raise ValueError(f"Unexpected cached file {dest}; select a fresh cache")
    tmp = dest.with_name(dest.name + ".part")
    for attempt in range(3):
        headers = {}
        if registry:
            token_url = "https://auth.docker.io/token?service=registry.docker.io&scope=repository:"+REPO+":pull"
            with http.urlopen(token_url,timeout=30) as response:
                headers["Authorization"] = "Bearer "+json.load(response)["token"]
            headers["Accept"] = "application/vnd.docker.distribution.manifest.v2+json"
        try:
            with http.urlopen(http.Request(url,headers=headers),timeout=120) as response,tmp.open("wb") as out:
                shutil.copyfileobj(response,out,length=2*1024*1024)
            if (size is not None and tmp.stat().st_size != size) or sha(tmp) != checksum:
                raise ValueError(f"SHA-256 or size mismatch for {url}")
            os.replace(tmp,dest)
            return
        except OSError:
            if attempt == 2:
                raise
            time.sleep(2**attempt)


def fingerprint(path):
    return {"sha256":sha(path),"bytes":path.stat().st_size}


def setup(root, cache, editions):
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        raise OSError("Use a Linux x86_64 host with Debian-compatible dpkg-deb and glibc 2.38 or later")
    if root==cache or cache in root.parents or root in cache.parents:
        raise ValueError("Choose separate runtime and cache directories")
    root.mkdir(parents=True,exist_ok=True)
    cache.mkdir(parents=True,exist_ok=True)
    pool=cache/"blobs"
    pool.mkdir(exist_ok=True)
    descriptors={}
    originals={}
    for edition in editions:
        digest=MANIFESTS[edition]
        raw=cache/("docker-manifest-"+edition+".json")
        fetch(REGISTRY+"/manifests/sha256:"+digest,raw,digest,registry=True)
        manifest=json.loads(raw.read_bytes())
        originals[edition]=manifest
        for item in [manifest["config"],*manifest["layers"]]:
            descriptors[item["digest"].split(":")[1]]=item["size"]

    # Share verified blobs between independently unpacked release editions.
    def pull(job):
        key,size=job
        fetch(REGISTRY+"/blobs/sha256:"+key,pool/key,key,size,registry=True)
        print("Verified blob",key,size,flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as jobs:
        list(jobs.map(pull,descriptors.items()))
    packages=[]
    for remote,digest in HOST_PACKAGES.items():
        dest=cache/remote.rsplit("/",1)[1]
        fetch("https://archive.ubuntu.com/ubuntu/"+remote,dest,digest)
        packages.append(dest)
    for edition in editions:
        install(root/edition,cache,pool,edition,originals[edition],packages)


def install(prefix,cache,pool,edition,manifest,packages):
    if (prefix/"RUNTIME.json").is_file():
        verify(prefix,edition)
        return
    prefix.mkdir(parents=True,exist_ok=True)
    support=prefix/"support"
    support.mkdir(exist_ok=True)
    for package in packages:
        subprocess.run(["dpkg-deb","--extract",str(package),str(support)],check=True)
    # A local OCI layout changes only the descriptor media-type representation. All layer and config bytes remain upstream.
    ol=cache/("oci-"+edition)
    local=ol/"blobs/sha256"
    local.mkdir(parents=True,exist_ok=True)
    layers=[]
    for item in [manifest["config"],*manifest["layers"]]:
        digest=item["digest"].split(":")[1]
        target=local/digest
        if not target.exists():os.link(pool/digest,target)
        layers.append({"digest":item["digest"],"size":item["size"],"mediaType":OCI+"layer.v1.tar+gzip"})
    config=layers.pop(0)
    config["mediaType"]=OCI+"config.v1+json"
    m={"schemaVersion":2,"mediaType":OCI+"manifest.v1+json","config":config,"layers":layers}
    data=json.dumps(m,separators=(",",":")).encode()
    link=hashlib.sha256(data).hexdigest()
    (local/link).write_bytes(data)
    (ol/"oci-layout").write_text('{"imageLayoutVersion":"1.0.0"}')
    (ol/"index.json").write_text(json.dumps({"schemaVersion":2,"manifests":[{"mediaType":m["mediaType"],"digest":"sha256:"+link,
        "size":len(data),"annotations":{"org.opencontainers.image.ref.name":"release"}}]}))
    bundle=prefix/"image"
    if bundle.exists():
        raise ValueError(f"Incomplete preexisting image at {bundle}; select a fresh runtime parent")
    subprocess.run([str(support/"usr/bin/umoci"),"unpack","--rootless","--image",str(ol)+":release",str(bundle)],check=True)
    cfg=json.loads((local/config["digest"].split(":")[1]).read_bytes())
    if cfg["architecture"]!="amd64" or cfg["os"]!="linux" or cfg["config"]["Entrypoint"]!=["cellprofiler"]:
        raise ValueError("Unexpected upstream platform or entry point")
    (prefix/"guest-environment.json").write_text(json.dumps(cfg["config"]["Env"],indent=2)+"\n")
    (prefix/"bin").mkdir(exist_ok=True)
    launcher=prefix/"bin/cellprofiler"
    launcher.write_text(LAUNCHER)
    launcher.chmod(0o755)
    original=sorted((bundle/"rootfs/opt/venv/lib").glob("python*/site-packages/cellprofiler/modules/measureobjectintensity.py"))
    if len(original)!=1:raise ValueError("Cannot locate the authors' MeasureObjectIntensity module")
    files={str(p.relative_to(prefix)):fingerprint(p) for p in [launcher,prefix/"guest-environment.json",*original,
           bundle/"rootfs/opt/venv/bin/cellprofiler",support/"usr/bin/proot"]}
    result={"edition":edition,"upstream_repository":REPO,"upstream_manifest_sha256":MANIFESTS[edition],
            "config":manifest["config"],"upstream_layers":manifest["layers"],"package_sha256":HOST_PACKAGES,"installed_files":files}
    (prefix/"RUNTIME.json").write_text(json.dumps(result,indent=2)+"\n")
    verify(prefix,edition)


def verify(prefix,edition):
    record=json.loads((prefix/"RUNTIME.json").read_bytes())
    if record["edition"]!=edition or record["upstream_manifest_sha256"]!=MANIFESTS[edition]:
        raise ValueError("Unexpected image version or recorded original manifest")
    for name,expected in record["installed_files"].items():
        if fingerprint(prefix/name)!=expected:raise ValueError(f"Changed installed file {name}")
    cmd=[str(prefix/"bin/cellprofiler"),"--version"]
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    completed=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=120)
    if completed.returncode or re.search(r"(?<![\d.])"+re.escape(edition)+r"(?![\d.])",completed.stdout) is None:
        raise OSError("CellProfiler --version failed. Check rootless launcher permissions and TMPDIR. "+
                      (completed.stdout+completed.stderr)[-1800:])
    print("Verified CellProfiler",edition,prefix,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--cache",type=Path,required=True)
    parser.add_argument("--edition",choices=list(MANIFESTS),action="append",required=True)
    parser.add_argument("--verify",action="store_true")
    opts=parser.parse_args()
    try:
        root=opts.root.expanduser().resolve()
        if opts.verify:
            for v in opts.edition:verify(root/v,v)
        else:
            setup(root,opts.cache.expanduser().resolve(),list(dict.fromkeys(opts.edition)))
    except (ValueError,KeyError) as error:
        print("FAIL2. CellProfiler image verification failed.",error,file=sys.stderr)
        sys.exit(2)
    except (OSError,subprocess.SubprocessError) as error:
        print("SKIP3. CellProfiler runtime unavailable.",error,"Check the installation requirements and retry.",file=sys.stderr)
        sys.exit(3)
