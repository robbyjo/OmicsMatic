"""Archive and verify only the original public cell-line BAMs, lane design and matched GENCODE reference."""
import argparse
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import subprocess
import zipfile
from study_inputs import RUNS,sha
URI="gs://fhs-data/joehanes/omicsmatic/references/dupradar/hela-control-chr14-v1/source-inputs.zip"
def archive(stage):
    source=json.loads((stage/"STUDY-INPUTS.json").read_bytes())
    path=stage/"source-inputs.zip"
    files=[stage/"original-inputs"/(run+".bam") for run in RUNS]+[stage/"original-inputs/chr14.gtf",stage/"refs/E-MTAB-1147.sdrf.txt"]
    hashes={p.name:dict(sha256=sha(p),bytes=p.stat().st_size) for p in files}
    with zipfile.ZipFile(path,"w") as z:
        for p in files:
            inf=zipfile.ZipInfo(p.name,date_time=(1980,1,1,0,0,0));inf.create_system=3;inf.external_attr=0o100644<<16
            z.writestr(inf,p.read_bytes(),compress_type=zipfile.ZIP_STORED if p.suffix==".bam" else zipfile.ZIP_DEFLATED,compresslevel=6)
    subprocess.run(["gcloud","storage","cp","--no-clobber",str(path),URI],check=True)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",URI,"--format=json"]))
    pin=URI+"#"+str(meta["generation"]);ret=stage/"readback.zip"
    subprocess.run(["gcloud","storage","cp",pin,str(ret)],check=True)
    assert sha(path)==sha(ret) and int(meta["size"])==ret.stat().st_size
    with zipfile.ZipFile(ret) as z:
        assert set(z.namelist())==set(hashes)
        for n in z.namelist():
            with z.open(n) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==hashes[n]["sha256"]
            assert z.getinfo(n).file_size==hashes[n]["bytes"]
    record=dict(status="PASS",utc=datetime.now(timezone.utc).isoformat(),exact_object=pin,bytes=ret.stat().st_size,
        sha256=sha(ret),crc32c=meta["crc32c_hash"],complete_generation_readback=True,verified_members=hashes,
        original_public_sources=source["sources"],restore=["gcloud","storage","cp",pin,"source-inputs.zip"],
        unpack=["python3","-m","zipfile","-e","source-inputs.zip","."],
        scope="Original chromosome-14 alignments from four public HeLa control lanes, the coordinate-matched GENCODE v19 subset and original SDRF. The source BAMs have zero duplicate flags. No managed-access osteoarthritis data entered this benchmark.",
        scientific_recovery="Run study_inputs.py to reproduce per-lane Picard duplicate marking. The whole GENCODE and Bioconductor source archives can be restored using their URLs and SHA256 in STUDY-INPUTS.json.")
    (stage/"STUDY-REFERENCES.json").write_text(json.dumps(record,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);a=p.parse_args();archive(a.stage.resolve())
