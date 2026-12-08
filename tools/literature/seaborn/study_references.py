"""Verify reusable source references at immutable generations and preserve the full scientific replay privately."""
import argparse,concurrent.futures,gzip,hashlib,json,shutil,subprocess
from pathlib import Path
PREFIX="gs://fhs-data/joehanes/omicsmatic/references/seaborn/paper-panels-v1/"
def sha(f):
    with f.open("rb") as h:return hashlib.file_digest(h,"sha256").hexdigest()
def check(p):return dict(bytes=p.stat().st_size,sha256=sha(p))
def archive(args):
    root,rel,url=args;f=root/rel;uri=PREFIX+rel
    p=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(f),uri],capture_output=True,text=True)
    if p.returncode and not any(t in p.stderr.lower() for t in ["412","precondition","conditionnotmet"]):raise RuntimeError(p.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    n=str(meta["generation"]);pin=uri+"#"+n
    with subprocess.Popen(["gcloud","storage","cat",pin],stdout=subprocess.PIPE) as q:
        assert hashlib.file_digest(q.stdout,"sha256").hexdigest()==sha(f) and q.wait()==0
    assert int(meta["size"])==f.stat().st_size
    return dict(relative=rel,source=url,uri=uri,generation=n,complete_generation_readback=True,**check(f),crc32c=meta.get("crc32c_hash",meta.get("crc32c")),restore=["gcloud","storage","cp",pin,rel])
def run(root,dest):
    gwas=root/"P072/GCST90275127.tsv"
    packed=root/"P072/GCST90275127.tsv.gz"
    if not packed.exists():
        with gwas.open("rb") as src,packed.open("wb") as target,gzip.GzipFile(filename="",fileobj=target,mode="wb",compresslevel=1,mtime=0) as z:shutil.copyfileobj(src,z,1024*1024)
    with gzip.open(packed,"rb") as z:assert hashlib.file_digest(z,"sha256").hexdigest()==sha(gwas)
    pg="https://pmc-oa-opendata.s3.amazonaws.com/"
    ft="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90275001-GCST90276000/GCST90275127/"
    source={"P009/P009-composition.tsv":"https://zenodo.org/records/13883177 (age-by-cell-type count extraction; study_mouse.py)",
            "P009/composition.ipynb":"https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/2B_cell_type_composition_analysis.ipynb",
            "P009/scripts/3A_clocks_single_cell.ipynb":"https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/3A_clocks_single_cell.ipynb",
            "P072/GCST90275127.tsv.gz":ft+"GCST90275127.tsv (lossless gzip, original uncompressed checksum below)",
            "P072/study-metadata.yaml":ft+"GCST90275127.tsv-meta.yaml","P072/md5sum.txt":ft+"md5sum.txt",
            "P072/scripts/PT1.Meta-analysis/PD_MAMA.PT2.Meta-Analysis.md":"https://github.com/GP2code/GP2-Multiancestry-metaGWAS/blob/ae0351c1db793577e185a5244a0bd2c74878a32f/PT1.Meta-analysis/PD_MAMA.PT2.Meta-Analysis.md",
            "P157/P157-release.zip":"https://doi.org/10.5281/zenodo.11169201","P250/P250-release.zip":"https://doi.org/10.5281/zenodo.13134143"}
    for folder,pmc,pattern in [("P014","PMC12851940.1","*MOESM16*.xlsx"),("P072","PMC10786718.1","*.xlsx"),("P250","PMC11390475.1","*.xlsx")]:
        for p in sorted((root/folder).glob(pattern)):source[str(p.relative_to(root))]=pg+pmc+"/"+p.name
    for suff in ["counts","printed"]:
        source["P157/P157-S13-"+suff+".tsv"]="https://doi.org/10.1038/s41588-024-01896-3 (Supplementary Figure 13; 25 published cells transcribed)"
    with concurrent.futures.ThreadPoolExecutor(4) as e:refs=list(e.map(archive,[(root,k,v) for k,v in source.items()]))
    receipt=dict(status="PASS",references=refs,source_GWAS_uncompressed=check(gwas),restoration_note="Restore each listed generation into its relative directory. Use gzip -dc on the GWAS source archive; verify the expanded SHA-256 before analysis. For P174 restore the S8 aggregate generation in docs/literature/bwa-meth/STUDY-REFERENCES.json.")
    (root/"STUDY-REFERENCES.json").write_text(json.dumps(receipt,indent=2)+"\n")
    assert not dest.exists();dest.mkdir(mode=0o700,parents=True)
    files=set()
    for d in ("P009","P014","P072","P157","P250"):
        for f in (root/d).rglob("*"):
            if f.is_file() and f.suffix not in [".log",".pyc"] and "__pycache__" not in f.parts:
                files.add(f)
    files.update(x for x in (root/"qualified").rglob("*") if x.is_file())
    files.update(root.glob("P*-*.json"));files.update(root.glob("STUDY-*.json"));files.discard(packed);files.discard(gwas)
    inventory=[]
    for f in sorted(files):
        rel=f.relative_to(root);out=dest/rel;out.parent.mkdir(mode=0o700,parents=True,exist_ok=True);shutil.copyfile(f,out);out.chmod(0o600)
        sig=check(f);assert check(out)==sig;inventory.append(dict(relative=str(rel),**sig))
    (dest/"PRIVATE-INVENTORY.json").write_text(json.dumps(inventory,indent=2)+"\n")
    assert all(check(dest/x["relative"])=={k:x[k] for k in ["bytes","sha256"]} for x in inventory)
    result=dict(status="PASS",files=len(inventory),bytes=sum(x["bytes"] for x in inventory),second_full_readback=True,private_bundle=dest.name,private_inventory_sha256=sha(dest/"PRIVATE-INVENTORY.json"),
         scope="Original scientific sources, publication data, figures, recovered study panels and exact final packaged study products. The path-level recovery inventory remains on the authorized research host.")
    (root/"STUDY-PRIVATE-RETENTION.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("study",type=Path);p.add_argument("private_destination",type=Path);a=p.parse_args()
    run(a.study.resolve(),a.private_destination.resolve())
