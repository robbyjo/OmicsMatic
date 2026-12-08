"""Verify complete GCS generations for original release software and GRCh38 sequence references."""
import concurrent.futures,hashlib,json,subprocess,sys
from pathlib import Path
from original_install import sha
def main(work):
    salt="gs://fhs-data/joehanes/omicsmatic/references/bwa-meth/original-v0.2.2"
    human=json.loads((work/"ORIGINAL-HUMAN.json").read_text());locus=json.loads((work/"ORIGINAL-LOCUS-REFERENCE.json").read_text()); lock=json.loads((work/"ORIGINAL-PACKAGES.json").read_text())
    objects=[("bwa-meth-source.tar.gz",work/"refs/bwa-meth-source.tar.gz","https://codeload.github.com/brentp/bwa-meth/tar.gz/eb91baf0ebccf7a5b1ef17b6aae3c560a5776829"),
             ("bwameth-0.2.2-pyh3252c3a_4.tar.bz2",work/"refs/bwameth-0.2.2-pyh3252c3a_4.tar.bz2","https://conda.anaconda.org/bioconda/noarch/bwameth-0.2.2-pyh3252c3a_4.tar.bz2"),
             ("nf.yaml",work/"refs/nf.yaml",lock["lock"]),("GRCh38.chr21.fa.gz",work/"human/chr21.fa.gz",human["reference"]["upstream"]),
             ("GRCh38.chr1.1-300000.fa",work/"human/locus/chr1.fa",locus["reference"]["url"])]
    def store(row):
        name,file,url=row;digest=sha(file);uri=salt+"/"+name
        subprocess.run(["gcloud","storage","cp","--no-clobber",str(file),uri],check=True)
        meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]));gen=str(meta["generation"]);assert int(meta["size"])==file.stat().st_size
        pinned=uri+"#"+gen
        with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as proc:
            assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==digest and proc.wait()==0
        return {"name":name,"source":url,"uri":uri,"generation":gen,"bytes":file.stat().st_size,"sha256":digest,"crc32c":meta.get("crc32c_hash") or meta["crc32c"],"full_generation_readback":True,"restore":["gcloud","storage","cp",pinned,str(file.relative_to(work))]}
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:receipts=list(pool.map(store,objects))
    report={"status":"PASS","reference_objects":receipts,"bytes":sum(x["bytes"] for x in receipts),"scope":"Original published software distribution (including its bundled demo), public environment lock and GRCh38 reference sequence only. The independent ENCODE biological samples and all sample-level study outputs have separate private custody."}
    (work/"ORIGINAL-REFERENCES.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
