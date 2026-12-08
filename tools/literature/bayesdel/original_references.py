"""Verify the exact reusable BayesDel release/track references in versioned project GCS."""
import concurrent.futures as cf
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tarfile

root=Path(sys.argv[1]).resolve()
prefix="gs://fhs-data/joehanes/omicsmatic/references/bayesdel/170824"
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
data=root/"data"
members=sorted([*data.glob("GRCh*-*AF.tsv.gz*"),*data.glob("tracks/*.bw"),*data.glob("GRCh37.fa.gz*")])
assert len(members)==19
tar=root/"bayesdel-regional-reference.tar"
with tarfile.open(tar,"w") as tf:
    for file in members:
        info=tf.gettarinfo(str(file),str(file.relative_to(data)));info.mtime=0;info.uid=0;info.gid=0;info.uname="";info.gname="";info.mode=0o644
        with file.open("rb") as f:tf.addfile(info,f)
with tarfile.open(tar) as tf:
    for f in members:
        with tf.extractfile(str(f.relative_to(data))) as member:assert hashlib.file_digest(member,"sha256").hexdigest()==sha(f)
sources=[(tar,"regional","Reference-only exact positive-strand published score rows, UCSC track interval subsets, and contiguous UCSC hg19 chromosome prefixes"),
         (root/"P103/BayesDel_170824_noAF.GRCh37.gz","GRCh37","https://drive.google.com/file/d/1WCXmNoGO6-tVZF1pqXYxcE1YFlS9rDR4/view"),
         (root/"P103/BayesDel_170824_noAF.GRCh37.gz.tbi","GRCh37","https://drive.google.com/file/d/1Kr7Pu7a8gY_Ti-aQICdV0iO51_5aPaSC/view")]
def publish(row):
    file,sub,url=row
    uri=prefix+"/"+sub+"/"+file.name
    present=subprocess.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],capture_output=True)
    if present.returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(file),uri],check=True)
    info=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    gen=str(info["generation"]);obj=uri+"#"+gen;checksum=sha(file)
    with subprocess.Popen(["gcloud","storage","cat",obj],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==checksum and proc.wait()==0
    assert int(info["size"])==file.stat().st_size
    return dict(uri=uri,generation=gen,bytes=file.stat().st_size,sha256=checksum,crc32c=info.get("crc32c_hash") or info["crc32c"],
                full_generation_readback=True,source=url,restore=["gcloud","storage","cp",obj,file.name])
with cf.ThreadPoolExecutor(3) as ex:out=list(ex.map(publish,sources))
report=dict(status="PASS",reference_objects=out,regional_archive_members={str(f.relative_to(data)):sha(f) for f in members},
            scope="Academic project reference storage. The study comparisons have private custody separately. Software licensing and study-specific source terms remain applicable.")
(root/"ORIGINAL-REFERENCES.json").write_text(json.dumps(report,indent=2)+"\n")
