"""Verify a subsequent artifact against the genuine direct calls and previous package."""
import hashlib
import json
from pathlib import Path
import sys
import zipfile
import time
from original_qualify import PROFILES,digest,main as qualify
from original_references import save

def original_parts(path):
    with zipfile.ZipFile(path) as jar:
        return {k:hashlib.sha256(jar.read(k)).hexdigest() for k in jar.namelist()
          if k=="org/jlinalg/popv/run.py" or (k.startswith("org/jlinalg/cli/") and k.rsplit("/",1)[-1].split("$")[0].split(".")[0] in
              {"PopvOriginal","VariantScoreAnalysis","FollowupSupport","OwnedProcesses"} and k.endswith(".class"))}

def main(root,first,final):
    a=original_parts(first)
    assert len(a)>=6 and a==original_parts(final)
    base=root/"qualification"
    stage=root/"published"
    result=json.loads((base/"ORIGINAL-COMPARISON.json").read_text())
    assert result["jar_sha256"]==digest(first) and set(result["profiles"])==set(PROFILES)
    qualify(root,final,stage)
    updated=json.loads((stage/"ORIGINAL-COMPARISON.json").read_text())
    assert result["profiles"]==updated["profiles"]
    checks={}
    for name in PROFILES:
        tables=("predictions.tsv","query-status.tsv","methods.tsv","runtime.tsv")
        for table in tables:assert (base/name/table).read_bytes()==(stage/name/table).read_bytes()
        checks[name]=len(tables)
    hold=Path.home()/".local/share/omicsmatic/popv/mouse-annotation"
    primary=json.loads((root/"ORIGINAL-RETENTION.json").read_text())
    retained=hold/Path(primary["private_archive"]).name
    assert digest(retained)==primary["sha256"]
    save(root/"ORIGINAL-PUBLICATION.json",dict(status="PASS",original_comparison_jar_sha256=digest(first),
        jar_sha256=digest(final),original_entries_byte_identical=a,mouse_profiles_rerun=len(PROFILES),
        identical_scientific_tables=checks,all_compared_to_direct_upstream=True,
        all_eight_default_results=updated["profiles"]["all"]["completed_methods"],
        source_archive=primary["private_archive"],source_archive_sha256=primary["sha256"]))
    saved=hold/("release-"+digest(final)[:16])
    saved.mkdir(parents=True,exist_ok=True,mode=0o700)
    diagnostics=root/"corrected-diagnostics/ORIGINAL-DIAGNOSTICS.json"
    deadline=time.monotonic()+300
    while not diagnostics.exists() and time.monotonic()<deadline:time.sleep(2)
    controls=json.loads(diagnostics.read_text())
    assert controls["jar_sha256"]==digest(final) and controls["status"]=="PASS"
    for path in (root/"ORIGINAL-PUBLICATION.json",diagnostics):
        target=saved/path.name
        if not target.exists():target.write_bytes(path.read_bytes())
        assert digest(target)==digest(path)
if __name__=="__main__":main(*map(Path,sys.argv[1:4]))
