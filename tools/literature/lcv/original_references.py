"""Store the reusable LD reference and verify the complete immutable GCS generation."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from original_runtime import sha,save
from original_inputs import SOURCES

def main(r):
    name="eur_w_ld_chr.tar.gz";f=r/"refs"/name
    url,md5=SOURCES[name]
    with f.open("rb") as stream: assert hashlib.file_digest(stream,"md5").hexdigest()==md5
    uri="gs://fhs-data/joehanes/omicsmatic/references/lcv/zenodo-8182036/"+name
    cmd=["gcloud","storage","objects","describe",uri]
    if subprocess.run(cmd+["--format=value(generation)"],capture_output=True).returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",f,uri],check=True)
    desc=json.loads(subprocess.check_output(cmd+["--format=json"]))
    record=uri+"#"+str(desc["generation"])
    with subprocess.Popen(["gcloud","storage","cat",record],stdout=subprocess.PIPE) as replay:
        digest=hashlib.file_digest(replay.stdout,"sha256").hexdigest()
        assert replay.wait()==0 and digest==sha(f)
    assert int(desc["size"])==f.stat().st_size
    save(r/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=[dict(source=url,doi="10.5281/zenodo.8182036",
        uri=uri,generation=str(desc["generation"]),crc32c=desc.get("crc32c_hash") or desc["crc32c"],bytes=f.stat().st_size,
        sha256=digest,publisher_md5=md5,fully_reread=True,restore=["gcloud","storage","cp",record,name])]))
if __name__=="__main__": main(Path(sys.argv[1]))
