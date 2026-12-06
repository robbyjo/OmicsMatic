"""Restore the official, digest-locked SAW 7.0.1 Linux image for nonprivileged execution."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import urllib.request


IMAGE = "stomics/saw"
MANIFEST = "35f7f6ce297763bc82a2422efdc06085a3fbc5b21a4fe8aac01cd5b877ccbddf"


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def verified(url, destination, digest, size=None):
    if not destination.is_file():
        auth = "https://auth.docker.io/token?service=registry.docker.io&scope=repository:"+IMAGE+":pull"
        with urllib.request.urlopen(auth,timeout=60) as stream:
            token = json.load(stream)["token"]
        req = urllib.request.Request(url,headers={"Authorization":"Bearer "+token,
                    "Accept":"application/vnd.docker.distribution.manifest.v2+json"})
        partial = destination.with_name(destination.name+".part")
        with urllib.request.urlopen(req,timeout=180) as src,partial.open("wb") as out:
            shutil.copyfileobj(src,out,length=4<<20)
        if sha(partial)!=digest or size is not None and partial.stat().st_size!=size:
            raise ValueError("Registry content differs from pinned descriptor: "+destination.name)
        partial.rename(destination)
    elif sha(destination)!=digest or size is not None and destination.stat().st_size!=size:
        raise ValueError("Cached content differs from pinned descriptor: "+destination.name)


def install(prefix,cache,umoci,proot):
    if prefix==cache or prefix in cache.parents or cache in prefix.parents:
        raise ValueError("Keep reusable runtime and disposable image downloads in separate directories")
    prefix.mkdir(parents=True,exist_ok=True)
    if (prefix/"image").exists():
        raise FileExistsError("A deployed image already exists in the requested prefix")
    blobs=cache/"blobs"/"sha256"
    blobs.mkdir(parents=True,exist_ok=True)
    registry="https://registry-1.docker.io/v2/"+IMAGE
    manifest=cache/"docker-manifest.json"
    verified(registry+"/manifests/sha256:"+MANIFEST,manifest,MANIFEST)
    original=json.loads(manifest.read_text())
    def download(desc):
        digest=desc["digest"].split(":",1)[1]
        verified(registry+"/blobs/"+desc["digest"],blobs/digest,digest,desc["size"])
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(download,[original["config"],*original["layers"]]))
    config=json.loads((blobs/original["config"]["digest"].split(":")[1]).read_bytes())
    if (config["os"],config["architecture"])!=("linux","amd64"):
        raise ValueError("Expected the pinned Linux amd64 image")
    oci="application/vnd.oci.image."
    converted={"schemaVersion":2,"mediaType":oci+"manifest.v1+json",
               "config":{**original["config"],"mediaType":oci+"config.v1+json"},
               "layers":[{**l,"mediaType":oci+"layer.v1.tar+gzip"} for l in original["layers"]]}
    payload=json.dumps(converted,separators=(",",":")).encode()
    digest=hashlib.sha256(payload).hexdigest()
    (blobs/digest).write_bytes(payload)
    (cache/"oci-layout").write_text('{"imageLayoutVersion":"1.0.0"}')
    (cache/"index.json").write_text(json.dumps({"schemaVersion":2,"manifests":[
        {"mediaType":converted["mediaType"],"digest":"sha256:"+digest,"size":len(payload),
         "annotations":{"org.opencontainers.image.ref.name":"saw"}}]}))
    subprocess.run([umoci,"unpack","--rootless","--image",str(cache)+":saw",prefix/"image"],check=True)
    (prefix/"bin").mkdir(exist_ok=True)
    (prefix/"support").mkdir(exist_ok=True)
    shutil.copy2(proot,prefix/"support/proot")
    shutil.copyfile(Path(__file__).with_name("original_guest.py"),prefix/"bin/exec")
    (prefix/"bin/exec").chmod(0o755)
    shutil.copyfile(manifest,prefix/"docker-manifest.json")
    (prefix/"OCI.json").write_text(json.dumps({"image":IMAGE,"tag":"07.0.1","manifest_sha256":MANIFEST,
        "config":original["config"],"layers":original["layers"],"environment":config["config"]["Env"]},indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("prefix","cache","umoci","proot"):
        parser.add_argument("--"+k,type=lambda v:Path(v).resolve(),required=True)
    install(**vars(parser.parse_args()))
