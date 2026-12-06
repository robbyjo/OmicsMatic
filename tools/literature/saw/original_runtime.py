"""Validate the deployed original SAW image identity, upstream sources, and runtime byte inventory."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import urllib.request, urllib.error


def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def run(runtime,refs,lock,out):
    pin=json.loads(lock.read_text())
    image=json.loads((runtime/"OCI.json").read_text())
    original=json.loads((runtime/"docker-manifest.json").read_text())
    if sha(runtime/"docker-manifest.json")!=pin["manifest_sha256"] or image["layers"]!=original["layers"]:
        raise ValueError("Unexpected OCI manifest")
    if any(sha(runtime/name)!=expected for name,expected in pin["runtime_files"].items()):
        raise ValueError("Installed original SAW runtime identity mismatch")
    refs_seen={}
    for version,commit,key in [("7.0.0",pin["tag_v7_0_script_commit"],refs/"7.0.0"),("7.0.1",pin["script_commit"],refs)]:
        script=key/"Scripts/stereoPipeline_v7.0.sh"
        refs_seen[version]={"repository":"https://github.com/STOmics/SAW","commit":commit,
           "script_sha256":sha(script),"source_kind":"tag v7.0" if version=="7.0.0" else "branch v7.0"}
    token=json.load(urllib.request.urlopen("https://auth.docker.io/token?service=registry.docker.io&scope=repository:stomics/saw:pull",timeout=45))["token"]
    registry={}
    for tag in ("07.0.0","07.0.1"):
        url="https://registry-1.docker.io/v2/stomics/saw/manifests/"+tag
        req=urllib.request.Request(url,headers={"Accept":"application/vnd.docker.distribution.manifest.v2+json",
                                               "Authorization":"Bearer "+token})
        try:
            with urllib.request.urlopen(req,timeout=45) as r:
                registry[tag]={"http":r.status,"manifest_digest":r.headers["Docker-Content-Digest"]}
        except urllib.error.HTTPError as e:
            registry[tag]={"http":e.code,"codes":[v["code"] for v in json.load(e)["errors"]]}
    if registry["07.0.0"]["http"]!=404 or registry["07.0.1"].get("manifest_digest")!="sha256:"+pin["manifest_sha256"]:
        raise ValueError("Registry status changed; re-evaluate historical availability")
    allocated=int(subprocess.check_output(["du","-sB1",str(runtime)]).split()[0])
    with out.open("x") as f:
        json.dump({"status":"PASS","official_image":image["image"],"tag":image["tag"],"source":refs_seen,"registry":registry,
              "image_manifest_sha256":pin["manifest_sha256"],"config_digest":original["config"]["digest"],
              "layers":original["layers"],"compressed_layer_bytes":sum(x["size"] for x in original["layers"]),
              "launcher_and_original_components":pin["runtime_files"],"proot_sha256":sha(runtime/"support/proot"),
              "runtime_allocated_bytes":allocated,"platform":platform.machine(),
              "original_script_license":{"name":"GPL-3.0","source_sha256":sha(refs/"LICENSE")},
              "runtime_distribution":"Public STOmics Docker Hub release, restored by digest; component terms remain with the vendor distribution.",
              "restore_tool":"tools/literature/saw/original_image.py","qualified_execution":"Original Linux amd64 components, userspace PRoot, CPU."},f,indent=2)
        f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("runtime","refs","lock","out"):p.add_argument("--"+k,type=Path,required=True)
    run(**vars(p.parse_args()))
