"""Archive the original measured RNA footprints and analysis products privately."""
import hashlib,json,os,sys,tarfile
from pathlib import Path
from original_runtime import sha,save
from original_qualify import TABLES
def readback(archive,index):
 seen={}
 with tarfile.open(archive,"r:gz") as tf:
  for m in tf:
   assert m.isfile() and m.name in index and m.name not in seen
   seen[m.name]=hashlib.file_digest(tf.extractfile(m),"sha256").hexdigest()
 assert seen==index
def main(r):
 os.umask(0o077);get=lambda n:json.loads((r/n).read_text())
 rep=get("ORIGINAL-COMPARISON.json");assert rep["status"]=="PASS" and len(rep["profiles"])==10
 assert get("ORIGINAL-DIAGNOSTICS.json")["status"]==get("ORIGINAL-REFERENCES.json")["status"]=="PASS"
 tag=rep["jar_sha256"][:12];items=[p for p in (r/"inputs").rglob("*") if p.is_file()]
 items.extend([r/"yeast-provenance.json",r/"yeast-refs/GSM346111_fp_rich1_chr_best.txt.gz",r/"yeast-build/transcripts.fa"])
 for p in rep["profiles"]:
  name=p["profile"];source=r/"direct"/name;pkg=r/("packaged-"+tag)/name
  items.extend(source/f for f in TABLES+["reads.tsv.gz","original.rds"])
  items.extend(pkg/f for f in TABLES+["original.rds","runtime.tsv"])
  items.extend(pkg/f for f in ["bam-inputs.tsv","length-filter.tsv"] if (pkg/f).is_file())
 items.extend([r/"control-inputs/partial.tsv",r/"control-inputs/upstream-zero.tsv"])
 entries={p.relative_to(r).as_posix():sha(p) for p in sorted(set(items))}
 d=Path.home()/".local/share/omicsmatic/ribowaltz/original";d.mkdir(parents=True,exist_ok=True,mode=0o700)
 archive=d/("mouse-yeast-"+tag+".tar.gz")
 if not archive.exists():
  tmp=archive.with_suffix(".partial")
  with tarfile.open(tmp,"x:gz",compresslevel=3) as tf:
   for key in entries:tf.add(r/key,arcname=key,recursive=False)
  readback(tmp,entries);tmp.chmod(0o600);os.link(tmp,archive);tmp.unlink()
 readback(archive,entries);inv=archive.with_name(archive.name+".sha256.json")
 if inv.exists():assert json.loads(inv.read_text())==entries
 else:save(inv,entries);inv.chmod(0o600)
 save(r/"ORIGINAL-RETENTION.json",dict(status="PASS",archive="$HOME/.local/share/omicsmatic/ribowaltz/original/"+archive.name,
     bytes=archive.stat().st_size,archive_sha256=sha(archive),inventory_sha256=sha(inv),members=len(entries),fully_reread=True,
     includes="Wild-type yeast raw reads and original width table, measured mouse tutorial, mapped inputs and direct/packaged scientific outputs.",
     restore="Use the per-member SHA256 inventory on the private host. Restore upstream sources and Ensembl genome/annotation from ORIGINAL-REFERENCES.json."))
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
