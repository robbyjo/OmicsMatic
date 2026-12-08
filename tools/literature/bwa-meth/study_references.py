"""Archive reusable aggregate/public-reference assets and keep original mixed clinical sources private."""
import argparse,csv,hashlib,json,os,shutil,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from study_results import read

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/bwa-meth/P174-v1/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC12824617.1/"
COMMIT="bf4280b304215de76843e9d646c92d1e1fa6d106"
GIT="https://github.com/StephanHolgerD/methylmappdedupmethyldackelsnakemake/blob/"+COMMIT+"/"

def sha(file):
    with file.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def archive(item):
    file,source=item;uri=PREFIX+file.name
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(file),uri],capture_output=True,text=True)
    if cp.returncode and not any(x in cp.stderr.lower() for x in ["412","precondition","conditionnotmet"]):raise RuntimeError(cp.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    generation=str(meta["generation"]);assert int(meta["size"])==file.stat().st_size;h=sha(file)
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+generation],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==h and proc.wait()==0
    return dict(source=source,uri=uri,generation=generation,bytes=file.stat().st_size,sha256=h,complete_generation_readback=True,
                crc32c=meta.get("crc32c_hash",meta.get("crc32c")),restore=["gcloud","storage","cp",uri+"#"+generation,file.name])

def preserve(r,dest):
    vals=read(r/"mmc2.xlsx");f=r/"S8-region-statistics.tsv"
    with f.open("w",newline="") as h:
        w=csv.writer(h,delimiter="\t",lineterminator="\n")
        w.writerow(["chromosome","start","stop","q","difference_percentage_points","CpGs","p_MWU","p_2D_KS","mean_percent_cases","mean_percent_controls"])
        w.writerows(vals)
    win=json.loads((r/"reference-window-source.json").read_text())
    refs=[(f,dict(url=PMC+"mmc2.xlsx",table="S8_KDM2A_episignature",attribution="Anderson et al., AJHG, doi:10.1016/j.ajhg.2025.12.004. CC BY 4.0. Numeric transcription of the aggregate worksheet.")),(r/"GRCh38-S8-windows.json.gz",win)]
    with ThreadPoolExecutor(2) as e:new=list(e.map(archive,refs))
    targets=[("mmc2.xlsx",PMC+"mmc2.xlsx"),("gr6.jpg",PMC+"gr6.jpg"),("PMC12824617.1.xml",PMC+"PMC12824617.1.xml"),
             ("target.bed",GIT+"data/all_Gene_and_CpG_ID_annotations_covered_targets_Twist_Methylome_V1_TE-96341190_hg38.bed")]
    targets.extend(("published/"+n,GIT+n) for n in ["Snakefile","envs/nf.yaml","config.yaml","README.md"])
    originals=[dict(source=url,bytes=(r/file).stat().st_size,sha256=sha(r/file)) for file,url in targets]
    refs=dict(status="PASS",public_reusable_references=new,source_pipeline_commit=COMMIT,source_objects_privately_retained=originals,
              restoration="Download the exact public generations with the listed commands. The original workbook contains six sheets including individual clinical records. Preserve it, the figure and the authors' original target BED in private storage. The listed public URLs and checksums identify each original.")
    (r/"STUDY-REFERENCES.json").write_text(json.dumps(refs,indent=2)+"\n")
    selected=[r/name for name,_ in targets]+[r/("STUDY-"+n+".json") for n in ["DMR","NATIVE","FIGURE","REFERENCES"]]
    assert dest.resolve()!=r.resolve() and r.resolve() not in dest.resolve().parents
    dest.mkdir(parents=True,exist_ok=False,mode=0o700);manifest=[]
    for f in selected:
        relative=f.relative_to(r);d=dest/relative;d.parent.mkdir(parents=True,exist_ok=True,mode=0o700)
        shutil.copyfile(f,d);d.chmod(0o600)
        assert sha(f)==sha(d);manifest.append(dict(path=str(relative),bytes=d.stat().st_size,sha256=sha(d)))
    record=dest/"PRIVATE-MANIFEST.json";record.write_text(json.dumps(manifest,indent=2)+"\n");record.chmod(0o600)
    assert all(sha(dest/i["path"])==i["sha256"] for i in json.loads(record.read_bytes()))
    (r/"STUDY-PRIVATE-RETENTION.json").write_text(json.dumps(dict(status="PASS",files=len(manifest),bytes=sum(i["bytes"] for i in manifest),second_full_readback=True,
         scope="Original mixed clinical supplement, Figure 6, full article, historical pipeline and target BED, and scientific analysis receipts. Recovery inventory is held on the authorized host."),indent=2)+"\n")

def add_final(root,dest):
    inventories=[json.loads(x.read_bytes()) for x in dest.glob("PRIVATE-MANIFEST*.json")]
    previous=max(inventories,key=len)
    assert all(sha(dest/i["path"])==i["sha256"] for i in previous)
    src=root/"STUDY-NATIVE.json";old=dest/"STUDY-NATIVE.json"
    baseline=json.loads(old.read_bytes());formal=json.loads(src.read_bytes())
    assert baseline["jar_sha256"]!=formal["jar_sha256"]
    same=["original_version","original_bwameth_sha256","public_reference_windows","input_bases","converted_records","native_original_and_adapter_byte_identical","samtools_version","release_view_minimum_records"]
    assert all(baseline[k]==formal[k] for k in same)
    assert formal["colon_guard"]["converted_sha256"]==baseline["converted_sha256"] and formal["colon_guard"]["converted_sequences_identical_after_relabel"]
    rel=Path("replays")/formal["jar_sha256"]/src.name;dst=dest/rel;dst.parent.mkdir(parents=True,mode=0o700)
    shutil.copyfile(src,dst);dst.chmod(0o600);assert sha(src)==sha(dst)
    entries=previous+[dict(path=str(rel),bytes=dst.stat().st_size,sha256=sha(dst))]
    out=dest/("PRIVATE-MANIFEST-"+formal["jar_sha256"]+".json");assert not out.exists();out.write_text(json.dumps(entries,indent=2)+"\n");out.chmod(0o600)
    assert all(sha(dest/i["path"])==i["sha256"] for i in json.loads(out.read_bytes()))
    receipt=dict(status="PASS",files=len(entries),bytes=sum(i["bytes"] for i in entries),second_full_readback=True,
                 final_and_previous_package_receipts_preserved=True,
                 scope="Original mixed clinical supplement, Figure 6, full article, historical pipeline and target BED, scientific evidence and separate original and final binary comparison receipts. Recovery inventory is held on the authorized host.")
    (root/"STUDY-PRIVATE-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("private_destination",type=Path)
    p.add_argument("--add-final-replay",action="store_true");a=p.parse_args()
    (add_final if a.add_final_replay else preserve)(a.root.resolve(),a.private_destination.resolve())
