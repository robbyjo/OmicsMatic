"""Pin the regional 1000 Genomes benchmark BAM after a complete generation-specific readback."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from bam_run import sha

def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("stage",type=Path)
    stage=arg.parse_args().stage
    ref=stage/"input"/"mapped.bam"
    inventory=json.loads((stage/"BAM-INPUTS.json").read_text())
    record=inventory["1000-genomes-mapped"]
    expected=sha(ref)
    assert record["sha256"]==expected
    uri="gs://fhs-data/joehanes/omicsmatic/references/leehom/HG00096-chr20-10Mb/"+expected+"/mapped.bam"
    cmd=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(ref),uri],capture_output=True)
    if cmd.returncode and b"412" not in cmd.stdout+cmd.stderr:raise RuntimeError("Could not upload create-only reference")
    metadata=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    pinned=uri+"#"+str(metadata["generation"])
    with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as proc:
        actual=hashlib.file_digest(proc.stdout,"sha256").hexdigest()
        assert proc.wait()==0
    assert actual==expected and int(metadata["size"])==ref.stat().st_size
    inventory["1000-genomes-mapped"].update(generation=pinned,full_readback_sha256=actual)
    inventory["altai_source"]="ORIGINAL-REFERENCE.json, rawAncientDNA.bam"
    inventory["restore"]="gcloud storage cp '<generation>' mapped.bam; verify its SHA-256. Restore the linked Altai BAM and run bam_inputs.py to regenerate the single-ended and reverse-ordered inputs."
    with (stage/"BAM-REFERENCES.json").open("x") as f:json.dump(inventory,f,indent=2);f.write("\n")
if __name__=="__main__":main()
