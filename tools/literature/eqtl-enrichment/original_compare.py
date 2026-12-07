"""Compare every scientific table to direct Snakemake and retain the regional P153 aggregate result."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import tarfile
import os
from original_workflow import targets

def sha(payload):return hashlib.sha256(payload).hexdigest()
def read(path):
    return gzip.decompress(path.read_bytes()) if path.suffix==".gz" else path.read_bytes()

def audit(source,packaged):
    a=read(source);b=read(packaged)
    if a!=b:raise ValueError("Direct/package table bytes differ after decompression: "+source.name)
    r=csv.reader(io.StringIO(a.decode()),delimiter="\t");header=next(r)
    rows=finite=labels=missing=0
    for row in r:
        if len(row)!=len(header):raise ValueError("Nonrectangular table "+source.name)
        rows+=1
        for v in row:
            if v in ("","NA","NaN","Inf","-Inf"):missing+=1;continue
            try:x=float(v)
            except ValueError:labels+=1;continue
            if not math.isfinite(x):raise ValueError("Unexpected nonfinite spelling")
            finite+=1
    if not rows:raise ValueError("Empty result: "+source.name)
    return dict(rows=rows,columns=len(header),finite_values=finite,labels=labels,undefined_or_infinite=missing,content_bytes=len(a),table_sha256=sha(a))

def retain(folder,base,files):
    folder.mkdir(parents=True,exist_ok=True)
    archive=folder/"P153-regional-BMMC-direct-v1.tar.gz"
    if not archive.exists():
        temp=archive.with_suffix(".part")
        with temp.open("xb") as out,gzip.GzipFile(filename="",mode="wb",fileobj=out,mtime=0) as gz,tarfile.open(fileobj=gz,mode="w") as tar:
            for f in files:
                name=f.relative_to(base).as_posix();buf=read(f)
                if name.endswith(".gz"):name=name[:-3]
                info=tarfile.TarInfo(name);info.size=len(buf);info.mode=0o600
                tar.addfile(info,io.BytesIO(buf))
        temp.chmod(0o600);temp.replace(archive)
    with tarfile.open(archive,"r:gz") as tar:
        if len(tar.getmembers())!=len(files):raise ValueError("Retained archive member count differs")
        for p in files:
            name=p.relative_to(base).as_posix()
            if name.endswith(".gz"):name=name[:-3]
            if tar.extractfile(name).read()!=read(p):raise ValueError("Retained source table readback failed")
    return dict(path="$EQTL_ENRICHMENT_RESULTS/"+archive.name,bytes=archive.stat().st_size,sha256=sha(archive.read_bytes()),tables=len(files),all_members_read_back=True)

def main(root,package,jar,retained,out):
    direct=root/"direct/results";status=json.loads((package/"analysis-status.json").read_text())
    if status["status"] not in ("completed","completed-with-warnings"):raise ValueError("Packaged workflow did not complete")
    original=package/"original/results";files=targets(direct);rows=[]
    for f in files:
        key=f.relative_to(direct)
        rows.append(dict(table=key.as_posix(),**audit(f,original/key)))
    if len(rows)!=22:raise ValueError("Unexpected regional study table count")
    receipt=dict(status="PASS",jar_sha256=sha(jar.read_bytes()),upstream_rules=56,study="P153 regional BMMC B and NK direct replay",
                 compared_tables=rows,complete_table_content_sha256_matches=len(rows),
                 rows=sum(r["rows"] for r in rows),finite_values=sum(r["finite_values"] for r in rows),labels=sum(r["labels"] for r in rows),
                 undefined_or_infinite=sum(r["undefined_or_infinite"] for r in rows),retained_aggregate_results=retain(retained,direct,files))
    out.write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("root","package","jar","out"):p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--retained",type=Path,default=Path.home()/".local/share/omicsmatic/eqtl-enrichment/p153-bmmc19-21-22")
    a=p.parse_args();main(a.root,a.package,a.jar,a.retained,a.out)
