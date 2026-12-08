"""Keep reusable genomic references in generation-pinned GCS and new sample-derived scientific data in private storage."""
import argparse,concurrent.futures,hashlib,json,shutil,subprocess
from pathlib import Path
PREFIX="gs://fhs-data/joehanes/omicsmatic/references/methyldackel/P174-WBC-atlas-v1/"
def sig(p):
    with p.open("rb") as f:return dict(bytes=p.stat().st_size,sha256=hashlib.file_digest(f,"sha256").hexdigest())
def write(p,d):p.write_text(json.dumps(d,indent=2)+"\n")
def check(p,d):assert sig(p)=={k:d[k] for k in ["bytes","sha256"]}
def upload(item):
    p,source=item;uri=PREFIX+p.name
    put=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],capture_output=True,text=True)
    if put.returncode and not any(k in put.stderr.lower() for k in ["412","precondition","conditionnotmet"]):raise RuntimeError(put.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]));generation=str(meta["generation"]);pinned=uri+"#"+generation
    expected=sig(p);assert int(meta["size"])==expected["bytes"]
    with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as proc:assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==expected["sha256"] and proc.wait()==0
    return dict(source=source,uri=uri,generation=generation,**expected,crc32c=meta.get("crc32c_hash",meta.get("crc32c")),complete_generation_readback=True,restore=["gcloud","storage","cp",pinned,p.name])
def references(root,prior):
    old=json.loads((prior/"STUDY-REFERENCES.json").read_bytes());refs=old["public_reusable_references"]
    for name,v in zip(["S8.tsv","S8-windows.json.gz"],refs):check(root/"refs"/name,v)
    jobs=[(root/"refs/atlas-blocks.hg38.bed.gz","https://ftp.ncbi.nlm.nih.gov/geo/series/GSE186nnn/GSE186458/suppl/GSE186458_blocks.s207.hg38.bed.gz"),
        (root/"refs/regional-cpg-index.tsv","Derived solely from the public atlas segmentation, S8 coordinates and pinned GRCh38 base sequence.")]
    with concurrent.futures.ThreadPoolExecutor(2) as pool:new=list(pool.map(upload,jobs))
    sources={}
    for key,source in [("workbook",prior/"mmc2.xlsx"),("workflow",next((prior/"published").rglob("Snakefile"))),("environment",next((prior/"published").rglob("nf.yaml"))),("figure",prior/"gr6.jpg")]:sources[key]=dict(path=str(source.resolve()),**sig(source))
    write(root/"SOURCE-RECOVERY.json",dict(original_sources=sources,references=refs+new))
    write(root/"STUDY-REFERENCES.json",dict(status="PASS",public_reusable_references=refs+new,original_source_readbacks={k:{q:v[q] for q in ("bytes","sha256")} for k,v in sources.items()},
         restoration="Restore the exact generations listed. The 598-region TSV and sequence windows reuse the earlier BWA-meth reference objects; the full atlas segment index and its 15,986-position regional crosswalk were archived here. Public individual blood profiles were read only by bounded source requests and retained privately."))
def retain(root,dest):
    assert not dest.exists()
    source=json.loads((root/"SOURCE-RECOVERY.json").read_bytes());assert all(v["complete_generation_readback"] for v in source["references"])
    for v in source["original_sources"].values():check(Path(v["path"]),v)
    dest.mkdir(parents=True,mode=0o700)
    files=[p for name in ["GSM6810034","GSM6810035","independent","qualified"] for p in (root/name).rglob("*") if p.is_file()]
    files+=list(root.glob("STUDY-*.json"))+[root/"SOURCE-RECOVERY.json"]
    inventory=[]
    for file in sorted(files):
        rel=file.relative_to(root);p=dest/rel;p.parent.mkdir(parents=True,exist_ok=True,mode=0o700);shutil.copyfile(file,p);p.chmod(0o600);value=sig(file);check(p,value)
        inventory.append(dict(relative=str(rel),**value))
    inv=dest/"PRIVATE-INVENTORY.json";write(inv,inventory);inv.chmod(0o600)
    for r in json.loads(inv.read_bytes()):check(dest/r["relative"],r)
    write(root/"STUDY-PRIVATE-RETENTION.json",dict(status="PASS",files=len(inventory),bytes=sum(v["bytes"] for v in inventory),second_full_readback=True,
        private_inventory_sha256=sig(inv)["sha256"],private_bundle=dest.name,earlier_original_sources_read_back=len(source["original_sources"]),
        restore="Use the named directory under the authorized host's study-results/methyldackel. PRIVATE-INVENTORY.json covers new study results. SOURCE-RECOVERY.json locates the earlier original workbook, figure, pipeline and package lock, plus the four reusable GCS objects."))
def public_summary(root,dest):
    # Recompute only aggregate counts for public documentation. The manifest and restoration paths stay on host.
    inv=json.loads((dest/"PRIVATE-INVENTORY.json").read_bytes())
    for item in inv:check(dest/item["relative"],item)
    sources=json.loads((dest/"SOURCE-RECOVERY.json").read_bytes())
    for val in sources["original_sources"].values():check(Path(val["path"]),val)
    report=dict(status="PASS",scientific_files_verified=len(inv),scientific_bytes_verified=sum(item["bytes"] for item in inv),
               complete_private_readback=True,earlier_original_files_verified=len(sources["original_sources"]),reusable_reference_generations=len(sources["references"]),
               recovery="The project custodian can restore the retained scientific files with the inventory held on the authorized research host. Public reference generations are listed in STUDY-REFERENCES.json.")
    write(root/"STUDY-RETENTION-PUBLIC.json",report)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["references","retain","public-summary"]);p.add_argument("root",type=Path);p.add_argument("location",type=Path)
    a=p.parse_args();{"references":references,"retain":retain,"public-summary":public_summary}[a.mode](a.root.resolve(),a.location.resolve())
