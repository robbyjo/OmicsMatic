"""Verify and pin the benign, openly licensed mitochondrial benchmark inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.error
import urllib.parse
import urllib.request


COMMIT = "816c32c66ee2ff7e18f0cf6bb93f4a657a9cc72e"
BASE = f"https://raw.githubusercontent.com/Taming-the-BEAST/Introduction-to-BEAST2/{COMMIT}/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/beast2/primate-tutorial-v1/"
LATER = "https://raw.githubusercontent.com/Taming-the-BEAST/Introduction-to-BEAST2/5bd82fa6a0dae938934a52b031922a640972b3b0/xml/primate-mtDNA.xml"
LOCK = {
    "xml/Primates.xml": "5278e8b6be0cb8733ac07e0cf7bbe857c36a7452c7f89a8da5440363a70ba89f",
    "data/primate-mtDNA.nex": "85c0606d12835894c08e51e0eba4e5077ba582eeb281285a6c45d50f626df257",
    "precooked_runs/primate-mtDNA.log": "118fe4394ba6289d85d292709adb7295a0e48cac0524c15ba4bb01531095e2e1",
    "precooked_runs/primate-mtDNA.trees": "ca1d5bbbcec617b2cde8d155f5d5b3374c6a38f8dd2172c6def86e3a547386e3",
    "incompatible-2.7/primate-mtDNA.xml": "dd6d00290bc2e534cb49ff1f3b0671fc96848dccf35fb71b16aa60482f190961",
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for n in ("sources", "tutorial_and_runtime_receipt", "published_p041_receipt", "output"):
        ap.add_argument(n, type=Path)
    a = ap.parse_args()
    token = subprocess.check_output(["gcloud","auth","print-access-token"], text=True).strip()
    def request(url, data=None):
        return urllib.request.urlopen(urllib.request.Request(url, data=data, headers={
            "Authorization":"Bearer "+token, "Content-Type":"application/octet-stream"}), timeout=120)
    def metadata_url(uri):
        part = urllib.parse.urlparse(uri)
        assert part.scheme == "gs" and part.netloc == "fhs-data"
        return ("https://storage.googleapis.com/storage/v1/b/fhs-data/o/"
                + urllib.parse.quote(part.path.lstrip("/"), safe=""))
    def verify(item):
        uri = item["uri"]
        gen = str(int(item["generation"]))
        site = metadata_url(uri) + "?" + urllib.parse.urlencode({"alt":"media","generation":gen})
        with request(site) as fp:
            data = fp.read()
        assert len(data) == item["bytes"] and hashlib.sha256(data).hexdigest() == item["sha256"]
        item = dict(item, full_generation_readback_verified=True)
        item["restore"] = ["gcloud","storage","cp",uri+"#"+gen,item["name"]]
        return item, data
    def pin(pair):
        name, sha = pair
        path = a.sources/name
        raw = path.read_bytes()
        assert hashlib.sha256(raw).hexdigest() == sha
        uri = PREFIX+name
        try:
            with request(metadata_url(uri)) as stream:
                meta=json.load(stream)
        except urllib.error.HTTPError as error:
            if error.code!=404: raise
            query=urllib.parse.urlencode({"uploadType":"media","ifGenerationMatch":0,
                                         "name":urllib.parse.urlparse(uri).path.lstrip("/")})
            try:
                with request("https://storage.googleapis.com/upload/storage/v1/b/fhs-data/o?"+query,raw) as stream:
                    meta=json.load(stream)
            except urllib.error.HTTPError as error:
                if error.code!=412: raise
                with request(metadata_url(uri)) as stream: meta=json.load(stream)
        source_url = LATER if name.startswith("incompatible-2.7/") else BASE+name
        item,data=verify(dict(name=name, uri=uri, generation=meta["generation"],bytes=len(raw),
                         sha256=sha,source_url=source_url,license="CC BY 4.0"))
        assert raw==data
        return item
    items=json.loads(a.tutorial_and_runtime_receipt.read_text())["objects"]
    reuse=[e for e in items if e["name"]=="tutorial-LICENSE" or e["name"] in {
        f"{v}/{n}" for v in ("2.6.0","2.6.7") for n in ("beast.jar","COPYING")}]
    p041=json.loads(a.published_p041_receipt.read_text())["objects"]
    def restore(item):
        result,raw=verify(item)
        if item in p041:
            target=a.sources.parent/"publication"/item["name"]
            target.parent.mkdir(exist_ok=True)
            if target.exists(): assert target.read_bytes()==raw
            else: target.write_bytes(raw)
        elif item["name"]=="tutorial-LICENSE":
            assert raw == (a.sources/"LICENSE").read_bytes()
        return result
    with ThreadPoolExecutor(max_workers=6) as pool:
        new=list(pool.map(pin, LOCK.items()))
        old=list(pool.map(restore, [*reuse,*p041]))
    record=dict(status="PASS", source_commit=COMMIT, all_full_generations_verified=True,
                new_original_objects=len(new), existing_original_objects=len(old),
                original_bytes=sum(x["bytes"] for x in new+old), objects=new+old,
                governed_sequences_or_trees_acquired=False, scientific_results_uploaded=False)
    with a.output.open("x") as out: out.write(json.dumps(record,indent=2)+"\n")


if __name__=="__main__":
    main()
