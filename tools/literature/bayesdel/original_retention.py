"""Verify private scientific custody for source-matched molecular scores and published aggregate variants."""
import hashlib,json,os,sys,tarfile
from pathlib import Path
root=Path(sys.argv[1]).resolve()
tag=sys.argv[2]
report=json.loads((root/"ORIGINAL-COMPARISON.json").read_text())
jar=report["packaged_jar_sha256"]
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
selected=[root/"P103"/f for f in ("study-alleles.tsv","build-comparison.tsv","author-comparison.tsv","GRCh37-noAF.study-keys.tsv.gz","GRCh37-noAF.study-keys.tsv.gz.tbi")]
selected += [root/"data"/f for f in ("queries.tsv","queries-grch38.tsv")]
selected += sorted((root/"packaged"/tag).glob("*/annotations.tsv"))
assert len(selected)==14
dest=Path.home()/".local/share/omicsmatic/bayesdel/original";dest.mkdir(parents=True,exist_ok=True,mode=0o700)
archive=dest/("verified-human-scores-"+jar[:16]+".tar.gz")
inventory={str(p.relative_to(root)):sha(p) for p in selected}
if not archive.exists():
    tmp=dest/(archive.name+"."+str(os.getpid())+".part")
    with tarfile.open(tmp,"w:gz") as tf:
        for p in selected:tf.add(p,arcname=str(p.relative_to(root)),recursive=False)
    tmp.chmod(0o600)
    try:os.link(tmp,archive)
    finally:tmp.unlink()
with tarfile.open(archive) as tf:
    assert set(tf.getnames())==set(inventory)
    for n,h in inventory.items():assert hashlib.file_digest(tf.extractfile(n),"sha256").hexdigest()==h
members=archive.with_suffix(".members.json")
if not members.exists():
    members.write_text(json.dumps(inventory,indent=2)+"\n");members.chmod(0o600)
assert json.loads(members.read_text())==inventory
receipt=dict(status="PASS",archive="$HOME/"+str(archive.relative_to(Path.home())),bytes=archive.stat().st_size,sha256=sha(archive),
    member_inventory_sha256=sha(members),members_verified=len(inventory),complete_readback=True,packaged_jar_sha256=jar,
    scope="Original and packaged molecular score tables including unreported or absent study rows. Reusable genome references are restored separately from ORIGINAL-REFERENCES.json.")
(root/"ORIGINAL-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")
