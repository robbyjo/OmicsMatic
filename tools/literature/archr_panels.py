"""Build deterministic real-fragment controls from one public library per study. Run in a new directory."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tarfile


def panel(study):
    if study=="intestinal":
        with open("intestinal-metadata.csv",newline="") as f:
            candidates=[r["barcode"] for r in csv.DictReader(f) if r["Sample_ID"]=="C1-AC-Control"]
        fragments=Path("C1-AC-Control.tsv.gz")
    else:
        fragments=Path("reproductive-source.tsv.gz")
        with tarfile.open("HD_F_GON13254250.atac.tar.gz","r:gz") as archive:
            names={m.name.removeprefix("./"):m for m in archive if m.isfile()}
            with archive.extractfile(names["filtered_peak_bc_matrix/barcodes.tsv"]) as src:
                candidates=[line.decode().strip() for line in src]
            with archive.extractfile(names["fragments.tsv.gz"]) as src, fragments.open("xb") as dest:
                shutil.copyfileobj(src,dest,1<<20)
    assert len(set(candidates))==len(candidates)>0
    selected=set(sorted(candidates,key=lambda x:hashlib.sha256(x.encode()).digest())[:768])
    name=Path(study+".tsv.gz")
    seen=set()
    records=0
    with gzip.open(fragments,"rb") as src,name.open("xb") as dest:
        bg=subprocess.Popen(["bgzip","-c","-@", "2"],stdin=subprocess.PIPE,stdout=dest)
        try:
            for line in src:
                if line.startswith(b"#"):continue
                fields=line.split(b"\t",4)
                barcode=fields[3].decode()
                if barcode in selected:
                    seen.add(barcode)
                    bg.stdin.write(line)
                    records+=1
        finally:
            bg.stdin.close()
            if bg.wait()!=0:raise RuntimeError("bgzip failed")
    assert seen==selected
    subprocess.run(["tabix","-p","bed",name],check=True)
    with name.open("rb") as f:digest=hashlib.file_digest(f,"sha256").hexdigest()
    values=dict(candidates=len(candidates),selected=len(selected),fragment_records=records,sha256=digest)
    Path(study+"-panel.json").write_text(json.dumps(values,indent=2)+"\n")
    print(study,values)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("study",choices=["intestinal","reproductive"])
    panel(p.parse_args().study)
