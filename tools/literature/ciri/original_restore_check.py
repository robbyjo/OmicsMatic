"""Check the independently reconstructed runtime and the release's source files."""
from pathlib import Path
import json
import sys
from original_resources import sha,save
from original_initial import ROOT

def main(d):
    restored=d/"restore-check/ORIGINAL-RUNTIME.json"
    old=json.loads((d/"ORIGINAL-RUNTIME.json").read_text());new=json.loads(restored.read_text())
    source=["standalone/CIRI2.pl","standalone/LICENSE.txt","lib/python2.7/site-packages/libs/CIRI2.pl","bin/CIRIquant","bin/prep_CIRIquant"]
    assert all(old["files"][n]==new["files"][n] for n in source)
    for key in ("source_commit","release","ciri2_release","python_packages","aligners"):assert new[key]==old[key]
    changed=sorted(n for n,v in old["files"].items() if new["files"][n]!=v)
    save(d/"ORIGINAL-RESTORE.json",dict(status="PASS",installer="original_runtime.py",original_script_and_license_hashes_identical=True,
        release=old["release"],ciri2_release=old["ciri2_release"],runtime_file_hashes_checked=len(old["files"]),
        restored_python_packages_and_aligner_versions_identical=True,prefix_dependent_binary_hashes=changed,
        restored_source=old["source_commit"],publisher_distributions_sha256={n:v["sha256"] for n,v in json.loads((d/"ORIGINAL-REFERENCES.json").read_text())["publisher_distributions"].items()}))
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
