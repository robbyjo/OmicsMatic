"""Install the pinned linux/amd64 CRUK-CI image locally without a container daemon."""
import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import urllib.request

REPOSITORY = "crukcibioinformatics/ampliconseq"
MANIFEST = "e16be549da80bf369330521adff640cb01d7ed7a3190f5f0898aeaf8fd35585d"
OCI = "application/vnd.oci.image."

def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()

def fetch(url, destination, headers, expected, size=None):
    if not destination.exists():
        partial = destination.with_suffix(".part")
        with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=240) as source, partial.open("wb") as target:
            while data := source.read(2**20):
                target.write(data)
        if digest(partial) != expected or size is not None and partial.stat().st_size != size:
            raise ValueError("Downloaded artifact fails size or SHA-256 verification")
        partial.rename(destination)
    if digest(destination) != expected or size is not None and destination.stat().st_size != size:
        raise ValueError("Cached artifact fails size or SHA-256 verification")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", required=True, type=Path)
    parser.add_argument("--cache", required=True, type=Path)
    parser.add_argument("--umoci", required=True, type=Path)
    args = parser.parse_args()
    prefix,layout = args.prefix.resolve(),args.cache.resolve()
    if prefix == layout or prefix in layout.parents or layout in prefix.parents:
        raise ValueError("Separate deployed runtime and temporary caches are required")
    prefix.mkdir(exist_ok=True,parents=True)
    blobs=layout/"blobs/sha256"
    blobs.mkdir(exist_ok=True,parents=True)
    auth="https://auth.docker.io/token?service=registry.docker.io&scope=repository:"+REPOSITORY+":pull"
    with urllib.request.urlopen(auth) as source:
        token=json.load(source)["token"]
    headers={"Authorization":"Bearer "+token,"Accept":"application/vnd.docker.distribution.manifest.v2+json"}
    base="https://registry-1.docker.io/v2/"+REPOSITORY
    manifest=layout/"docker-manifest.json"
    fetch(base+"/manifests/sha256:"+MANIFEST,manifest,headers,MANIFEST)
    obj=json.loads(manifest.read_text())
    descriptors=[obj["config"],*obj["layers"]]
    def get(desc):
        h=desc["digest"].removeprefix("sha256:")
        fetch(base+"/blobs/"+desc["digest"],blobs/h,headers,h,desc["size"])
    with ThreadPoolExecutor(max_workers=4) as executor:
        list(executor.map(get,descriptors))
    config=json.loads((blobs/obj["config"]["digest"].split(":")[1]).read_bytes())
    if (config["os"],config["architecture"])!=("linux","amd64"):
        raise ValueError("Unexpected image architecture")
    def desc(d,kind):
        return {**d,"mediaType":OCI+kind}
    adapted={"schemaVersion":2,"mediaType":OCI+"manifest.v1+json","config":desc(obj["config"],"config.v1+json"),"layers":[desc(d,"layer.v1.tar+gzip") for d in obj["layers"]]}
    payload=json.dumps(adapted,separators=(",",":")).encode()
    h=hashlib.sha256(payload).hexdigest()
    (blobs/h).write_bytes(payload)
    (layout/"oci-layout").write_text('{"imageLayoutVersion":"1.0.0"}')
    (layout/"index.json").write_text(json.dumps({"schemaVersion":2,"manifests":[{"mediaType":adapted["mediaType"],"digest":"sha256:"+h,"size":len(payload),"annotations":{"org.opencontainers.image.ref.name":"release"}}]}))
    subprocess.run([str(args.umoci.resolve()),"unpack","--rootless","--image",str(layout)+":release",str(prefix/"image")],check=True)
    result={"registry":REPOSITORY,"tag":"1.0","manifest_sha256":MANIFEST,"config":obj["config"],"layers":obj["layers"],"environment":config["config"]["Env"]}
    (prefix/"OCI.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    main()
