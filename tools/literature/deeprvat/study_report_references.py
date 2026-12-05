"""Archive the two Nature reporting summaries from memory and verify their full GCS generations."""
import hashlib
import json
import os
import subprocess
import urllib.request

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/deeprvat/p141-p154-studies-v1/"
PUBLIC = "https://pmc-oa-opendata.s3.amazonaws.com/"
SOURCES = {
    "PMC13553284.1/41588_2026_2705_MOESM2_ESM.pdf": "7c5cd97ac7dd4f05dda6ddfc83387e4e608f7de21b9567a131410b508ea371c4",
    "PMC11525182.1/41588_2024_1919_MOESM2_ESM.pdf": "42009abff326844c9d7e6653929d90ece08ce7e1e299c2f79aa8c6f9ad14e2e9",
}


def archive():
    records = {}
    for key, sha in SOURCES.items():
        source = PUBLIC + key
        with urllib.request.urlopen(source, timeout=60) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != sha:
            raise ValueError("Published PDF has changed: " + key)
        name = key.rsplit("/", 1)[1]
        uri = PREFIX + name
        describe = ["gcloud","storage","objects","describe",uri,"--format=json"]
        meta = subprocess.run(describe,capture_output=True)
        if meta.returncode:
            env = dict(os.environ,CLOUDSDK_STORAGE_PARALLEL_COMPOSITE_UPLOAD_ENABLED="False")
            copy = subprocess.run(["gcloud","storage","cp","--if-generation-match=0","-",uri],
                                  input=data,capture_output=True,env=env)
            meta = subprocess.run(describe,capture_output=True)
            if meta.returncode:
                raise RuntimeError((copy.stderr + meta.stderr).decode(errors="replace"))
        obj = json.loads(meta.stdout)
        generation = str(obj["generation"])
        if not generation.isdecimal() or int(obj["size"]) != len(data):
            raise ValueError("Unexpected GCS object generation or size: "+name)
        pinned = uri + "#" + generation
        readback = subprocess.check_output(["gcloud","storage","cat",pinned])
        if readback != data:
            raise ValueError("Pinned GCS object differs from the original PDF: "+name)
        records[name] = {"source":source,"uri":uri,"generation":generation,"bytes":len(data),
                         "sha256":sha,"gcs_crc32c":obj.get("crc32c_hash",obj.get("crc32c")),
                         "full_generation_readback_verified":True,"restore":["gcloud","storage","cp",pinned,name]}
    return {"files":records}


if __name__ == "__main__":
    print(json.dumps(archive(),indent=2))
