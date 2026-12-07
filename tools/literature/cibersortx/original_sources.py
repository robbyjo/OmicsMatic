#!/usr/bin/env python3
"""Verify immutable public CIBERSORTx documentation/metadata and a released human result table.

Only public metadata is read from Docker Hub. The Stanford image layers and login-protected
download pages are never requested. Runtime credentials are checked by presence only.
"""
import argparse
import hashlib
import json
import os
import pathlib
import shutil
import urllib.parse
import urllib.request

ECO = "https://raw.githubusercontent.com/digitalcytometry/ecotyper/11408e71900e15829cf4f33e1331ce47c053472d/"
OMNI = "https://raw.githubusercontent.com/omnideconv/omnideconv/37fa19c0f31ebee9595882ef537a2364a405a92d/"
IMAGE = "sha256:9dc06b0a3f58d12a81cc962c9d2147b2b5edb6743f44dc2ac6d3f59fe7418edc"
CONFIG = "sha256:82a17fe6bf93b6a2ae98faefedf04cde66ebc4cdc2e6539a26ac77df353c768a"
FILES = {
    "lung-fractions": (ECO+"example_data/bulk_fractions_example.txt","374a541b293d97d1e2d39da8cb5a9925e8d7ce8f51735a138086f7aa84f3a99e"),
    "eco-batch-command": (ECO+"pipeline/csx_fractions_B_mode.R","fdafe21c084976f68fff81129a47286f3d6178ecf3626ff82bfccfc7fb568d38"),
    "eco-no-batch-command": (ECO+"pipeline/csx_fractions_no_batch_mode.R","a1ae02befbba515c5349f6bbe12ae586e857f8f9826f9a1e9bbf1ac69434c1b6"),
    "eco-readme": (ECO+"README.md","70e674298f183c680af2e8b9fec4bf29fd3bed89c02bd86a6f0e11853f788124"),
    "eco-terms": (ECO+"LICENSE.md","2abe7673652954293ea199c4c2f7527e508ecdcecb84e2dc7c1169a7e4db9655"),
    "omnideconv-interface": (OMNI+"R/CibersortX.R","4c670a7f39edff2c1fbb1b436c5c999c01eef00063e29f45878d9b82d749b9d0"),
    "omnideconv-license": (OMNI+"LICENSE","3972dc9744f6499f0f9b2dbf76696f2ae7ad8af9b23dde66d6af86c9dfb36986"),
    "pbmc-fractions": (OMNI+"inst/test_results/cibersortx_result_small.tsv","7bf3ac533ea9ba7a5b538dcea4a9034708df0383f1fa845d43f24bc7e94f6ae2"),
    "pbmc-signature": (OMNI+"inst/test_models/cibersortx_model_small.tsv","11272fc6cd4a64d0b58e17111556af5a836823006028c56571351e10df0f5584"),
}

def get(url, headers=None):
    request = urllib.request.Request(url, headers=headers or {})
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read()

def verify(data, digest):
    if hashlib.sha256(data).hexdigest() != digest.removeprefix("sha256:"):
        raise ValueError("Public source failed its pinned content digest")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=pathlib.Path,required=True)
    parser.add_argument("--output",type=pathlib.Path,required=True)
    args = parser.parse_args()
    args.work.mkdir(parents=True,exist_ok=True)
    objects = {}
    for name, (url, digest) in FILES.items():
        data = get(url)
        verify(data,digest)
        objects[name] = dict(url=url,sha256=digest,bytes=len(data))
        if name in {"lung-fractions","pbmc-fractions","pbmc-signature"}:
            (args.work/(name+".tsv")).write_bytes(data)
    request = urllib.parse.urlencode({"service":"registry.docker.io","scope":"repository:cibersortx/fractions:pull"})
    bearer = json.loads(get("https://auth.docker.io/token?"+request))["token"]
    headers={"Authorization":"Bearer "+bearer,"Accept":"application/vnd.docker.distribution.manifest.v2+json"}
    registry="https://registry-1.docker.io/v2/cibersortx/fractions/"
    manifest=get(registry+"manifests/"+IMAGE,headers)
    verify(manifest,IMAGE)
    meta=json.loads(manifest)
    assert meta["config"]["digest"]==CONFIG
    config=get(registry+"blobs/"+CONFIG,headers)
    verify(config,CONFIG)
    c=json.loads(config)
    registration={"name":"cibersortx/fractions","manifest":IMAGE,"config":CONFIG,
        "architecture":c["architecture"],"os":c["os"],"entrypoint":c["config"]["Entrypoint"],
        "compressed_layer_bytes":sum(layer["size"] for layer in meta["layers"]),
        "layers_retrieved":0,"metadata_source":"https://hub.docker.com/r/cibersortx/fractions/tags"}
    homes=[pathlib.Path.home()/".local/opt/omicsmatic/cibersortx",pathlib.Path.home()/".config/cibersortx",
           pathlib.Path.home()/".cibersortx",pathlib.Path("/opt/cibersortx"),pathlib.Path.home()/"omicsmatic-private/runtimes/cibersortx"]
    env={key:bool(os.environ.get(key)) for key in ["CIBERSORTX_TOKEN","CIBERSORTX_EMAIL","CIBERSORTX_USERNAME","CIBERSORTX_FRACTIONS_IMAGE","CIBERSORTX_CREDENTIALS"]}
    engines={key:bool(shutil.which(key)) for key in ["docker","podman","apptainer","singularity","CIBERSORTxFractions","CIBERSORTxHiRes"]}
    receipt={"schema":1,"status":"verified-public-metadata","official_image":registration,"public_sources":objects,
        "runtime_presence":{"credential_variables_present":env,"executable_on_path":engines,"standard_install_roots_present":sum(p.exists() for p in homes)},
        "fresh_licensed_execution":"unverified","terms":"https://cibersortx.stanford.edu/","recovery":"https://cibersortx.stanford.edu/download.php",
        "redistribution":"Stanford source and its example are referenced at immutable upstream URLs. No vendor image, credentials or unlicensed data mirror is supplied."}
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")

if __name__ == "__main__":
    main()
