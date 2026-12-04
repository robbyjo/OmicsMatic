"""Extract validated public PsychAD model databases with the authors' exact cell-type labels."""
import csv
import hashlib
import json
import re
import shutil
import sys
import zipfile
from pathlib import Path

def key(label):
    return re.sub("[^A-Z0-9]", "", label.upper())

def prepare(root):
    archive=root/"snTIMs.zip"
    with archive.open("rb") as f:
        if hashlib.file_digest(f,"md5").hexdigest()!="ea3311bdcf1776951e7bd3c4f46f2077":
            raise ValueError("PsychAD v1 archive differs from Zenodo record 17435917")
    labels=json.loads((root/"paper-controls.json").read_text())["published_counts"]
    lookup={key(label):label for label in labels}
    if len(labels)!=len(lookup):raise ValueError("Ambiguous publication label")
    directory=root/"databases"
    directory.mkdir(exist_ok=False)
    seen=set()
    with archive.open("rb") as stream, zipfile.ZipFile(stream) as z, (root/"all-models.tsv").open("x",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["ancestry","model","database"])
        for info in z.infolist():
            if not info.filename.startswith("snTIMs/PsychAD_snTWAS_") or not info.filename.endswith(".db"):continue
            member=Path(info.filename)
            if len(member.parts)!=2:raise ValueError("Unexpected nested model path")
            label=lookup[key(member.stem.removeprefix("PsychAD_snTWAS_"))]
            if label in seen:raise ValueError("Repeated study model "+label)
            seen.add(label)
            ancestry,model=label.split(" ",1)
            path=directory/member.name
            with z.open(info) as src,path.open("xb") as dest:shutil.copyfileobj(src,dest,1<<20)
            if path.stat().st_size!=info.file_size:raise ValueError("Incomplete study model "+member.name)
            w.writerow([ancestry,model,path.relative_to(root).as_posix()])
    if seen!=set(labels):raise ValueError("Deposited and published model rosters differ")
    print("Extracted",len(seen),"original SQLite databases with ZIP CRC verification")

if __name__=="__main__":
    prepare(Path(sys.argv[1]).resolve())
