"""Publish only the open-source releases, then reread the two precise GCS generations."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from original_setup import SOURCES,sha

def main():
    root=Path(sys.argv[1]).resolve(); refs=[]
    files=[(root/"downloads"/name,source,digest) for name,(source,digest) in SOURCES.items()]
    fixture=root/"galaxy/galaxy-fixtures.tar.gz"
    if fixture.is_file():
        files.append((fixture,"https://github.com/bgruening/galaxytools/tree/f55ec1c0dce724ae54e23678d7f7929ff42fa87c/tools/metilene","1302adb6a05ed00e8ba60eaf8373db82a469290aa6f8a70178cc0591982d97d7"))
    for f,source,digest in files:
        name=f.name;assert sha(f)==digest
        uri="gs://fhs-data/joehanes/omicsmatic/references/metilene/0.2-8/"+name
        probe=subprocess.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],capture_output=True)
        if probe.returncode:
            subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(f),uri],check=True)
        info=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
        gen=str(info["generation"]);obj=uri+"#"+gen
        content=subprocess.check_output(["gcloud","storage","cat",obj])
        assert len(content)==f.stat().st_size==int(info["size"]) and hashlib.sha256(content).hexdigest()==digest
        refs.append(dict(object=uri,generation=gen,bytes=len(content),sha256=digest,
                         crc32c=info.get("crc32c_hash") or info.get("crc32c"),source=source,
                         full_generation_verified=True,restore=["gcloud","storage","cp",obj,name]))
    (root/"ORIGINAL-REFERENCES.json").write_text(json.dumps({"status":"PASS","open_source_references":refs},indent=2)+"\n")
    print("Verified complete source and fixture generations")
if __name__=="__main__":main()
