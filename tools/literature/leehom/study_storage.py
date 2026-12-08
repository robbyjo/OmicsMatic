"""Retain public-study read controls privately, verify exact generations, and retire the published scratch stage."""
import argparse,hashlib,importlib.util,json,os,re,shutil,tarfile
from pathlib import Path
STAGE=Path("/tmp/omicsmatic-leehom-study-20261208")
STORE=Path.home()/".local/share/omicsmatic/leehom/study-v1"
ARC=STORE/"P025-P071-leeHom.tar.gz"
PUBLIC={"STUDY-REFERENCES.json","STUDY-REPLAY.json","STUDY-WHOLE.json","STUDY-EVIDENCE.json"}
SPLITS={"reads.fq.gz","reads.fail.fq.gz","reads_r1.fq.gz","reads_r1.fail.fq.gz","reads_r2.fq.gz","reads_r2.fail.fq.gz"}
REFERENCES={"P025-notes.pdf","P025-tables.xlsx","P025-additional-tables.xlsx","P071-notes.pdf","P071-tables.xlsx","p071-md5sum.txt","p025-ena.json","p025-submitted-md5.json"}
def sha(p,alg="sha256"):
    with p.open("rb") as f:return hashlib.file_digest(f,alg).hexdigest()
def read(p):return json.loads(p.read_bytes())
def save(p,item):
    with p.open("x") as f:json.dump(item,f,indent=2,sort_keys=True);f.write("\n")
def survey():
    assert STAGE.resolve()==STAGE and STAGE.parent==Path("/tmp")
    items={}
    for p in [STAGE,*STAGE.rglob("*")]:
        st=p.lstat();assert st.st_uid==os.getuid() and not p.is_symlink() and not p.is_mount()
        if p.is_file():items[str(p.relative_to(STAGE))]=[st.st_size,st.st_mtime_ns,st.st_ino]
        else:assert p.is_dir()
    return items
def upstream():
    sp=importlib.util.spec_from_file_location("references",STAGE/"study_references.py")
    mod=importlib.util.module_from_spec(sp);sp.loader.exec_module(mod)
    saved=read(STAGE/"publication/STUDY-REFERENCES.json");assert len(saved["objects"])==8
    assert mod.verify(STAGE,STAGE/"gcs/study_references.py",saved)==saved
    source_count=0
    for p in (STAGE/"prefixes").glob("*/*.json"):
        r=read(p);assert sha(p.with_suffix(".bgzf-prefix"))==r["source"]["sha256"];source_count+=1
    assert source_count==171
    for p in [*STAGE.glob("controls/*/*/control.json"),*STAGE.glob("pilots/*/*/control.json")]:
        r=read(p);assert sha(p.parent/"source.bgzf-prefix")==r["source"]["sha256"]
        for i in [1,2]:assert sha(p.parent/f"R{i}.fastq")==r["input_sha256"][f"R{i}"]
    whole=read(STAGE/"publication/STUDY-WHOLE.json")
    for r in whole["complete_archives"]:
        p=STAGE/"whole"/(r["run"]+".bam")
        assert p.stat().st_size==r["bytes"] and sha(p)==r["sha256"] and sha(p,"md5")==r["archive_md5"]
def classify(items):
    keep=[]
    for path in items:
        k=Path(path);top=k.parts[0];f=k.name
        if top=="prefixes":
            if f.endswith(".peek.bam"):continue
            assert f.endswith((".bgzf-prefix",".json")) and len(k.parts)==3
        elif top in {"pilots","controls"}:
            if f=="source-prefix.bam":continue
            assert f in {"R1.fastq","R2.fastq","args.json","source.bgzf-prefix","control.json"}
        elif top=="runs":
            if f=="run.log":continue
            assert f in SPLITS|{"input.bam","reads.bam","stats.log","result.json"}
        elif top=="pilot-original":
            if f=="tool.log":continue
            assert f in SPLITS|{"stats.log"}
        elif top=="whole":
            if re.fullmatch(r"(?:ERR|HRR)[0-9]+\.attempt[0-9]+",f):continue
            assert re.fullmatch(r"(?:ERR|HRR)[0-9]+\.bam",f)
        elif top=="publication":assert f in PUBLIC
        elif top in {"probe.log","probe-all.log"}:pass
        elif top=="measured":
            if f=="source.bgzf-prefix":assert sha(STAGE/k)==sha(STAGE/"controls"/k.parts[1]/k.parts[2]/f)
            assert f in {"source-prefix.bam","source.bgzf-prefix","source-1.gzpart"};continue
        elif top in {"deps","gcs","__pycache__"} or len(k.parts)==1 and (f in REFERENCES or f.endswith(".log") or f.startswith("study_") and f.endswith(".py")):continue
        else:raise ValueError("Unclassified file "+path)
        keep.append(path)
    assert {p.name for p in (STAGE/"publication").iterdir()}==PUBLIC
    assert sum(v.startswith("whole/") for v in keep)==13
    assert sum(v.startswith("runs/") and v.endswith("/result.json") for v in keep)==19
    return keep
def verify():
    members=read(STORE/"members.json");seen=set()
    with tarfile.open(ARC,"r|gz") as tar:
        for v in tar:
            assert v.isfile() and v.name not in seen and v.name in members and v.size==members[v.name][0]
            assert hashlib.file_digest(tar.extractfile(v),"sha256").hexdigest()==members[v.name][1];seen.add(v.name)
    assert seen==set(members);return members
def active():
    for proc in Path("/proc").glob("[0-9]*"):
        if proc.name==str(os.getpid()):continue
        try:links=[proc/"cwd",proc/"exe",*(proc/"fd").iterdir()]
        except (FileNotFoundError,PermissionError):continue
        for link in links:
            try:dest=os.readlink(link)
            except OSError:continue
            assert dest!=str(STAGE) and not dest.startswith(str(STAGE)+"/"),proc.name
def retain():
    os.umask(0o077);STORE.mkdir(parents=True,exist_ok=True,mode=0o700)
    upstream();before=survey();keep=sorted(classify(before));members={k:[before[k][0],sha(STAGE/k)] for k in keep}
    with tarfile.open(ARC,"x:gz",compresslevel=1) as tar:
        for k in keep:tar.add(STAGE/k,arcname=k,recursive=False)
    save(STORE/"members.json",members);assert verify()==members and survey()==before
    save(STORE/"STUDY-PRIVATE-RETENTION.json",dict(status="PASS",archive="~/.local/share/omicsmatic/leehom/study-v1/"+ARC.name,archive_sha256=sha(ARC),archive_bytes=ARC.stat().st_size,member_count=len(members),member_bytes=sum(r[0] for r in members.values()),inventory_sha256=sha(STORE/"members.json"),complete_member_readback=True,scope="Verified original study scopes, deposited reads, historical BAM/FASTQ outputs, two frozen native-comparison pilots and 13 complete archive BAMs. No individual sequence files were transferred to Git or GCS.",restore="Verify the archive and members.json SHA-256. Extract privately and verify every member. Restore the eight original metadata objects by exact generation in STUDY-REFERENCES.json. Recreate truncated BAM containers from the retained original BGZF bytes with study_inputs.complete_bam."))
    save(STORE/"stage.json",before);shutil.copyfile(STAGE/"study_storage.py",STORE/"study_storage.py")
def clean(commit):
    assert re.fullmatch(r"[a-f0-9]{40}",commit) and not Path.cwd().is_relative_to(STAGE)
    upstream();members=verify();rep=read(STORE/"STUDY-PRIVATE-RETENTION.json")
    assert sha(ARC)==rep["archive_sha256"] and sha(STORE/"members.json")==rep["inventory_sha256"]
    active();snap=survey();assert snap==read(STORE/"stage.json")
    blocks={}
    for p in [STAGE,*STAGE.rglob("*")]:
        st=p.lstat();blocks[(st.st_dev,st.st_ino)]=st.st_blocks
    allocation=sum(blocks.values())*512;before=shutil.disk_usage(STAGE.parent).free
    shutil.rmtree(STAGE);after=shutil.disk_usage(STAGE.parent).free
    assert not STAGE.exists() and sha(ARC)==rep["archive_sha256"]
    save(STORE/"STUDY-CLEANUP.json",dict(status="PASS",removed_path=str(STAGE),publication_commit=commit,deleted_files=len(snap),logical_file_bytes=sum(v[0] for v in snap.values()),unique_allocated_bytes=allocation,free_before=before,free_after=after,measured_free_change_bytes=after-before,private_members_verified=len(members),complete_source_BAMs_privately_preserved=13,reference_generations_read_back=8,checks="Verified fixed stage ownership and types, absence of links/mounts/open handles, unchanged inventory, original source digests, full archive member readback and exact GCS generation contents.",recovery="STUDY-PRIVATE-RETENTION.json and STUDY-REFERENCES.json."))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("op",choices=["retain","verify","clean"]);p.add_argument("--commit");a=p.parse_args()
    if a.op=="retain":retain()
    elif a.op=="clean":clean(a.commit)
    else:verify()
