"""Archive only reusable public aggregates; retain patient-bearing workbook sources privately."""
import argparse,concurrent.futures,hashlib,json,shutil,subprocess
from pathlib import Path
PREFIX="gs://fhs-data/joehanes/omicsmatic/references/bayesdel/study-benchmarks-v1/"
def sha(path):
    with path.open("rb") as h:return hashlib.file_digest(h,"sha256").hexdigest()
def sig(path):return dict(bytes=path.stat().st_size,sha256=sha(path))
def archive(item):
    file,url=item;uri=PREFIX+file.name
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(file),uri],capture_output=True,text=True)
    if cp.returncode and not any(k in cp.stderr.lower() for k in ["412","precondition","conditionnotmet"]):raise RuntimeError(cp.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]));gen=str(meta["generation"]);pin=uri+"#"+gen
    with subprocess.Popen(["gcloud","storage","cat",pin],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==sha(file) and proc.wait()==0
    assert int(meta["size"])==file.stat().st_size
    return dict(source=url,uri=uri,generation=gen,**sig(file),crc32c=meta.get("crc32c_hash",meta.get("crc32c")),complete_generation_readback=True,restore=["gcloud","storage","cp",pin,file.name])
def refs(root):
    study="https://pmc-oa-opendata.s3.amazonaws.com/PMC12695638.1/41588_2025_2400_MOESM3_ESM.xlsx"
    selected=[(root/"Pejaver.xml","https://pmc-oa-opendata.s3.amazonaws.com/PMC9748256.1/PMC9748256.1.xml"),(root/"P103/S4-odds-input.tsv",study+" (40 model-by-phenotype aggregate count rows)"),(root/"P103/S1-published.tsv",study+" (aggregate model performance worksheet)")]
    with concurrent.futures.ThreadPoolExecutor(3) as e:objs=list(e.map(archive,selected))
    source={k:dict(url=u,**sig(root/k)) for k,u in {
        "P103/archive.zip":"https://doi.org/10.5281/zenodo.17055823",
        "P103/41588_2025_2400_MOESM1_ESM.pdf":"https://pmc-oa-opendata.s3.amazonaws.com/PMC12695638.1/41588_2025_2400_MOESM1_ESM.pdf",
        "P103/41588_2025_2400_MOESM3_ESM.xlsx":study,
        "P174/mmc1.pdf":"https://pmc-oa-opendata.s3.amazonaws.com/PMC12824617.1/mmc1.pdf",
        "P174/mmc2.xlsx":"https://pmc-oa-opendata.s3.amazonaws.com/PMC12824617.1/mmc2.xlsx"}.items()}
    result=dict(status="PASS",public_reusable_references=objs,original_sources=source,
       restoration="Restore the listed generations for aggregate count and performance panels. The article supplements contain subject-linked information; their original files and derived subject tables are held on the authorized private research host.")
    (root/"STUDY-REFERENCES.json").write_text(json.dumps(result,indent=2)+"\n")
def retain(root,dest,existing_p174):
    assert not dest.exists();dest.mkdir(parents=True,mode=0o700)
    refs=json.loads((root/"STUDY-REFERENCES.json").read_bytes());assert all(x["complete_generation_readback"] for x in refs["public_reusable_references"])
    assert sig(existing_p174)==sig(root/"P174/mmc2.xlsx")
    excluded={"mmc2.xlsx","S4-odds-input.tsv","S1-published.tsv","S2-genes.tsv"}
    files=[x for folder in [root/"P103",root/"P174",root/"qualified"] for x in folder.rglob("*") if x.is_file() and x.name not in excluded]
    files+=list(root.glob("STUDY-*.json")) + [root/"BENCHMARK-COMPARISON.json"];files=[x for x in files if x.name!="STUDY-PRIVATE-RETENTION.json"]
    evidence=[]
    for f in sorted(files):
        rel=f.relative_to(root);p=dest/rel;p.parent.mkdir(parents=True,exist_ok=True,mode=0o700);shutil.copyfile(f,p);p.chmod(0o600)
        assert sig(p)==sig(f);evidence.append(dict(relative=str(rel),**sig(p)))
    old=dict(path=str(existing_p174.resolve()),**sig(existing_p174))
    rec=dest/"SOURCE-RECOVERY.json";rec.write_text(json.dumps(dict(P174_original_workbook=old,reusable_objects=refs["public_reusable_references"]),indent=2)+"\n");rec.chmod(0o600)
    evidence.append(dict(relative=rec.name,**sig(rec)));inv=dest/"PRIVATE-INVENTORY.json";inv.write_text(json.dumps(evidence,indent=2)+"\n");inv.chmod(0o600)
    assert all(sig(dest/i["relative"])=={k:i[k] for k in ("bytes","sha256")} for i in json.loads(inv.read_bytes()))
    (root/"STUDY-PRIVATE-RETENTION.json").write_text(json.dumps(dict(status="PASS",files=len(evidence),bytes=sum(i["bytes"] for i in evidence),
        second_full_readback=True,private_bundle=dest.name,private_inventory_sha256=sha(inv),prior_P174_workbook_readback=True,
        restore="Use the named bundle in the authorized host's study-results/bayesdel directory. PRIVATE-INVENTORY.json verifies every retained file and SOURCE-RECOVERY.json identifies the verified pre-existing P174 workbook and public generations."),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["references","retain"]);p.add_argument("root",type=Path)
    p.add_argument("--private-directory",type=Path);p.add_argument("--existing-p174",type=Path);a=p.parse_args()
    if a.mode=="references":refs(a.root.resolve())
    else:retain(a.root.resolve(),a.private_directory.resolve(),a.existing_p174.resolve())
