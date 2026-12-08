"""Recover paper documents, 91 public control BAMlets, matching genotype calls and versioned references."""
import argparse,concurrent.futures,gzip,hashlib,json,os,shutil,subprocess,tarfile
from pathlib import Path
OLD=Path.home()/".local/share/omicsmatic/expansionhunter/study-v1"
ARCH="9c98f0d9e2be6ac48978452e93663f9be25e8a5c50670f1cf28685be4f54b57c"
INV="f83af6853384ec095eafc2440ba16b9c3a78f7d14f4149860b2d57ad04152835"
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def main(root):
    os.umask(0o077);root=root.resolve();refs=root/"refs";refs.mkdir(exist_ok=True)
    archive=OLD/"p179-expansionhunter-study.tar.gz";inv=OLD/"inventory.json"
    assert sha(archive)==ARCH and sha(inv)==INV
    inventory=json.loads(inv.read_bytes())
    names={"refs/mmc1.pdf","refs/PMC10806739.1.xml","refs/P179-ZFHX3-hg38.json","refs/HPRC-alleles.json","refs/supplement.txt","STUDY-REFERENCES.json","private-external-comparison.json","panel/selection.json"}
    names.update(n for n in inventory if n.startswith("panel/") and Path(n).name in ["original_realigned.bam","original.json","original.vcf"])
    assert sum(x.endswith("original_realigned.bam") for x in names)==91
    found=set()
    with tarfile.open(archive,"r|gz") as f:
        for m in f:
            if m.name not in names:continue
            target=root/m.name;target.parent.mkdir(parents=True,exist_ok=True)
            with target.open("wb")as dest:shutil.copyfileobj(f.extractfile(m),dest)
            assert sha(target)==inventory[m.name][1];found.add(m.name)
    assert found==names
    prior=json.loads((root/"STUDY-REFERENCES.json").read_bytes())
    sources=[r for r in prior["objects"] if r["restore"][-1] in ("P179-ZFHX3-hg38.json","GRCh38-chr16.fa.gz","GRCh38-chr16.fa.fai")]
    def restore(r):
        p=refs/r["restore"][-1]
        subprocess.run(["gcloud","storage","cp",r["uri"]+"#"+r["generation"],p],check=True)
        assert sha(p)==r["sha256"] and p.stat().st_size==r["bytes"]
    with concurrent.futures.ThreadPoolExecutor(max_workers=3)as e:list(e.map(restore,sources))
    with gzip.open(refs/"GRCh38-chr16.fa.gz","rb")as f,(refs/"GRCh38-chr16.fa").open("wb")as out:shutil.copyfileobj(f,out)
    assert sha(refs/"GRCh38-chr16.fa")==prior["reference_fasta_sha256"]
    result=dict(status="PASS",objects=sources,reference_fasta_sha256=prior["reference_fasta_sha256"],prior_archive_sha256=ARCH,prior_inventory_sha256=INV,public_genomes=91,restored_members=len(names),source_pdf_sha256=sha(refs/"mmc1.pdf"),primary_xml_sha256=sha(refs/"PMC10806739.1.xml"),restore="Decompress GRCh38-chr16.fa.gz as GRCh38-chr16.fa, with its .fai alongside it.")
    (root/"STUDY-REFERENCES.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);main(p.parse_args().root)
