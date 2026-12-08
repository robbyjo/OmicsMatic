"""Preserve verified ancient-human study data privately and retire only this published, quiescent scratch stage."""
import argparse,hashlib,importlib.util,json,os,re,shutil,tarfile
from pathlib import Path

STAGE=Path("/tmp/omicsmatic-haproh-study-20261208")
STORE=Path.home()/".local/share/omicsmatic/haproh/study-v1"
ARCHIVE=STORE/"P025-P071-hapROH-study.tar.gz"
DEPOSITS={"P025":"P025-Edmond","P071":"P071-OMIX007494"}
UPSTREAM={"hap.csv","posterior0.csv","pos.csv","map.csv","roh.csv"}
NATIVE={"manifest.yaml","summary.csv","length-bins.tsv","roh_full.csv","population-summary.tsv","p071-coverage.tsv","expected-length-bins.tsv","roh-classes-001.pdf","WARNINGS.md"}
PUBLIC={"STUDY-REFERENCES.json","STUDY-METADATA-REFERENCES.json","STUDY-AADR.json","STUDY-PRIMARY.json","STUDY-PRIMARY-JAVA.json","STUDY-C325-JAVA.json","STUDY-FIGURES.json","STUDY-AADR-REPLAY.json","STUDY-AADR-JAVA.json"}
LINKS={"ocr-debs/runtime/usr/share/doc/tesseract-ocr/changelog.Debian.gz","ocr-debs/runtime/usr/lib/x86_64-linux-gnu/libopenjp2.so.7","ocr-debs/runtime/usr/lib/x86_64-linux-gnu/libtesseract.so.5","ocr-debs/runtime/usr/lib/x86_64-linux-gnu/liblept.so.5"}

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def read(p):return json.loads(p.read_bytes())
def save(p,d):
    with p.open("x") as f:json.dump(d,f,indent=2,sort_keys=True);f.write("\n")
def module(name):
    spec=importlib.util.spec_from_file_location(name,STAGE/(name+".py"));m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
def verify_references():
    assert STAGE==STAGE.resolve() and STAGE.parent==Path("/tmp")
    for source,key in [("study_references","STUDY-REFERENCES.json"),("study_metadata","STUDY-METADATA-REFERENCES.json")]:
        rec=read(STAGE/"publication"/key)
        assert module(source).verify(STAGE,STAGE/"gcs_pin.py",rec)==rec
    for paper,where in DEPOSITS.items():
        record=read(STAGE/"targets"/paper/"STUDY-TARGETS.json")
        root=Path.home()/".local/share/omicsmatic/studies/admixtools"/where
        for name,h in record["original_sha256"].items():assert sha(root/name)==h
        for ch,r in record["chromosomes"].items():
            for ext,h in r["hashes"].items():assert sha(STAGE/"targets"/paper/f"chr{ch}.{ext}")==h
    md=read(STAGE/"targets/P025-AADR/participants.json")
    for who,r in md.items():assert sha(STAGE/"public-source-ranges"/(who+".tgeno-record"))==r["sha256"]
def inventory():
    items={}
    for p in [STAGE,*STAGE.rglob("*")]:
        r=str(p.relative_to(STAGE));st=p.lstat()
        assert st.st_uid==os.getuid() and not p.is_mount()
        if p.is_symlink():
            assert r in LINKS and p.resolve(strict=True).is_relative_to(STAGE/"ocr-debs")
            items[r]=[st.st_size,st.st_mtime_ns,st.st_ino,os.readlink(p)]
        elif p.is_file():items[r]=[st.st_size,st.st_mtime_ns,st.st_ino]
        else:assert p.is_dir()
    assert LINKS.issubset(items)
    return items
def scientific_files(items):
    keep={};cases=0;statuses=0
    for r in items:
        p=STAGE/r;parts=Path(r).parts;top=parts[0];name=p.name
        if top=="targets":
            assert len(parts)==3 and (name in {"participants.json","STUDY-TARGETS.json"} or re.fullmatch(r"chr([1-9]|1[0-9]|2[0-2])\.(ind|snp|geno)",name))
        elif top=="public-source-ranges":assert len(parts)==2 and name.endswith(".tgeno-record")
        elif top=="calls":
            assert parts[1]=="standard" and parts[2] in {"P025","P071","P025-AADR"}
            if name=="run.log":continue
            if name=="pass.json":
                rec=read(p);assert rec["status"]=="PASS" and sha(p.parent/rec["segment_path"])==rec["sha256"]
                assert set(a.name for a in (p.parent/rec["segment_path"]).parent.iterdir())==UPSTREAM
                cases+=1
            else:assert name in UPSTREAM and parts[3:5]==parts[5:7] and len(parts)==8
        elif top=="native":
            if len(parts)==3:
                if name.endswith(".log"):continue
                assert name.endswith(".tsv")
            elif len(parts)==4:
                if name=="analysis-status.json":
                    assert read(p)["exit_code"]==0;statuses+=1;continue
                assert name in NATIVE
            else:raise ValueError(r)
        elif top=="publication":assert name in PUBLIC and read(p)["status"]=="PASS"
        elif top=="graphics.json":assert len(read(p)["slots"])==120
        elif top in {"deps","ocr-debs","mpl","__pycache__","aadr-batch-logs","batch-logs","refs","aadr"}:continue
        elif len(parts)==1 and (name.endswith(".log") or name.startswith("study_") and name.endswith(".py") or name in {"gcs_pin.py","ed5-preview.png","ocr-crop.png","ranis-fig7-0.png","ranis-fig7-1.png","ranis-fig8-0.png","ranis-notes.txt","reference-release.json","reference-members.json","study-summarize.jar","shimao-main.pdf","shimao.xlsx"}):continue
        else:raise ValueError("Unexpected unclassified file: "+r)
        keep[r]=[p.stat().st_size,sha(p)]
    assert cases==418 and statuses==12 and PUBLIC=={p.name for p in (STAGE/"publication").iterdir()}
    return keep
def verify_archive():
    members=read(STORE/"members.json");seen=set()
    with tarfile.open(ARCHIVE,"r|gz") as arc:
        for v in arc:
            assert v.isfile() and v.name in members and v.name not in seen
            size,h=members[v.name];assert v.size==size and hashlib.file_digest(arc.extractfile(v),"sha256").hexdigest()==h;seen.add(v.name)
    assert seen==set(members);return members
def quiescent():
    for proc in Path("/proc").glob("[0-9]*"):
        if proc.name==str(os.getpid()):continue
        try:links=[proc/"cwd",proc/"exe",*(proc/"fd").iterdir()]
        except (PermissionError,FileNotFoundError):continue
        for link in links:
            try:dest=os.readlink(link)
            except OSError:continue
            assert dest!=str(STAGE) and not dest.startswith(str(STAGE)+"/"),proc.name
def retain():
    os.umask(0o077);STORE.mkdir(mode=0o700,parents=True,exist_ok=True)
    verify_references();quiescent();before=inventory();members=scientific_files(before)
    with tarfile.open(ARCHIVE,"x:gz",compresslevel=1) as arc:
        for r in sorted(members):arc.add(STAGE/r,arcname=r,recursive=False)
    save(STORE/"members.json",members);assert verify_archive()==members and inventory()==before
    rep=dict(status="PASS",archive="~/.local/share/omicsmatic/haproh/study-v1/"+ARCHIVE.name,archive_sha256=sha(ARCHIVE),archive_bytes=ARCHIVE.stat().st_size,
             member_count=len(members),uncompressed_bytes=sum(r[0] for r in members.values()),inventory_sha256=sha(STORE/"members.json"),complete_member_readback=True,
             scope="Private input panels, original Harvard records for 14 targeted individuals, segment and per-locus arrays for 418 autosomal source analyses, native summaries/plots and study comparisons. Six preexisting original deposit files preserved separately.",
             restore="Verify archive and members.json checksums, extract into a private directory, and verify each member. Restore the seven reusable source objects by their exact generations in STUDY-REFERENCES.json and STUDY-METADATA-REFERENCES.json.")
    save(STORE/"STUDY-PRIVATE-RETENTION.json",rep);shutil.copyfile(STAGE/"study_storage.py",STORE/"study_storage.py")
    save(STORE/"stage.json",before)
def clean(commit):
    assert re.fullmatch("[a-f0-9]{40}",commit) and not Path.cwd().is_relative_to(STAGE)
    verify_references();members=verify_archive();rep=read(STORE/"STUDY-PRIVATE-RETENTION.json")
    assert sha(ARCHIVE)==rep["archive_sha256"] and sha(STORE/"members.json")==rep["inventory_sha256"]
    quiescent();items=inventory();assert items==read(STORE/"stage.json")
    blocks={}
    for p in [STAGE,*STAGE.rglob("*")]:
        st=p.lstat();blocks[(st.st_dev,st.st_ino)]=st.st_blocks
    allocated=sum(blocks.values())*512;free=shutil.disk_usage(STAGE.parent).free
    shutil.rmtree(STAGE);after=shutil.disk_usage(STAGE.parent).free
    assert not STAGE.exists() and sha(ARCHIVE)==rep["archive_sha256"]
    save(STORE/"STUDY-CLEANUP.json",dict(status="PASS",publication_commit=commit,removed_path=str(STAGE),files_and_symlinks=len(items),
         logical_bytes=sum(v[0] for v in items.values()),unique_allocated_bytes=allocated,free_before=free,free_after=after,measured_free_change_bytes=after-free,
         private_archive_members_verified=len(members),reference_generations_fully_read=7,original_deposit_files_preserved=6,
         checks="Verified immutable references, original inputs, full archive readback, snapshot equality, file ownership, tested package-internal links and absence of open stage handles.",
         restore="STUDY-PRIVATE-RETENTION.json, STUDY-REFERENCES.json, STUDY-METADATA-REFERENCES.json and source target receipts."))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("op",choices=["retain","verify","clean"]);p.add_argument("--commit");a=p.parse_args()
    if a.op=="retain":retain()
    elif a.op=="clean":clean(a.commit)
    else:verify_archive()
