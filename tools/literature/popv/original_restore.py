"""Check a separate clean CPU installation against the validated software environment."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from original_qualify import args,compare,digest
from original_references import save,sha

def main(d,jar):
    prefix=d/"restore-prefix"
    runtime=json.loads((d/"ORIGINAL-RUNTIME.json").read_text())
    py=prefix/"bin/python"
    assert subprocess.check_output([py,"-m","pip","freeze","--all"])==(d/"original_requirements.txt").read_bytes()
    lib=prefix/"lib/python3.9/site-packages/popv"
    assert all(sha(lib/k)==v["installed_pypi"] for k,v in runtime["modules"].items())
    refs=json.loads((d/"ORIGINAL-REFERENCES.json").read_text())
    ontology=[x for x in refs["references"] if "/cl." in x["object"]]
    for x in ontology:
        assert sha(prefix/"ontology"/x["object"].split("/")[-1])==x["sha256"]
    out=d/"restore-profile"
    if not out.exists():
        cmd=args(d,"classical",jar,prefix)+["--out",str(out)]
        with (d/"restore-fit.log").open("w") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    scientific=compare(d,"classical",out)
    save(d/"ORIGINAL-RESTORE.json",dict(status="PASS",jar_sha256=digest(jar),source_modules_sha_identical=len(runtime["modules"]),
        independent_prefix=True,lock_sha256=runtime["lock_sha256"],distributions=runtime["lock_distributions"],
        ontology_verified=len(ontology),mouse_query_cells=scientific["samples"],
        completed=scientific["completed_methods"],maximum_numeric_delta=scientific["maximum_numeric_delta"]))
if __name__=="__main__":main(*map(Path,sys.argv[1:3]))
