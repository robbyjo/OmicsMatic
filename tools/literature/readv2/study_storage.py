"""Verify private Shimao scientific custody, then reclaim only the quiescent published study stage."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tarfile

STAGE=Path("/tmp/omicsmatic-readv2-study-20261208")
STORE=Path.home()/".local/share/omicsmatic/readv2/study-v1"
OMIX=Path.home()/".local/share/omicsmatic/studies/admixtools/P071-OMIX007494"
ARCHIVE=STORE/"P071-Shimao-READv2.tar.gz"
GROUPS=("middle-shaanxi","late-shaanxi","shanxi")
SOURCES=("Read_Results.tsv","meansP0_AncientDNA_normalized_READv2")

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def save(path,item):
    with path.open("x") as out:json.dump(item,out,sort_keys=True,indent=2);out.write("\n")
def snapshot():
    assert STAGE.resolve()==STAGE and STAGE.parent==Path("/tmp")
    out={}
    for p in [STAGE,*STAGE.rglob("*")]:
        st=p.lstat()
        assert st.st_uid==os.getuid() and not p.is_symlink() and not p.is_mount() and (p.is_file() or p.is_dir())
        if p.is_file():out[str(p.relative_to(STAGE))]=[st.st_size,st.st_mtime_ns,st.st_ino]
    return out
def verify_inputs():
    import importlib.util
    spec=importlib.util.spec_from_file_location("reference",STAGE/"study_references.py")
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    assert m.check(STAGE,STAGE/"gcs_pin.py")==json.loads((STAGE/"publication/STUDY-REFERENCES.json").read_bytes())
    panels=json.loads((STAGE/"panels/STUDY-PANELS.json").read_bytes())
    for name,h in panels["genotypes"].items():assert sha(OMIX/name)==h
    for group,r in panels["cohorts"].items():
        for ext,h in r["hashes"].items():assert sha(STAGE/"panels"/group/("panel."+ext))==h
def classify():
    contents=snapshot(); keep={"panels/STUDY-PANELS.json"}
    discard={"notes.txt","supplement.txt","table.xlsx","supplement.pdf","reporting-summary.pdf","gcs_pin.py"}
    for label in ("REFERENCES","GENOMES","ORACLE","UNCERTAINTY","COMPARISON"):
        path="publication/STUDY-"+label+".json"
        assert json.loads((STAGE/path).read_bytes())["status"]=="PASS"
        keep.add(path)
    for g in GROUPS:
        # Stage and scientific copies are independently recoverable from untouched OMIX and S1. Keep group memberships.
        keep.add(f"panels/{g}/panel.fam")
        discard.update(f"panels/{g}/panel.{ext}" for ext in ("bed","bim"))
        for mode in ("direct","sensitivity","native","native-5mb"):
            folder=f"{mode}/{g}/"
            keep.update(folder+f for f in SOURCES)
            if (STAGE/(folder+"READ.pdf")).exists():keep.add(folder+"READ.pdf")
            if mode.startswith("native"):
                keep.add(folder+"pair-diagnostics.tsv")
                keep.add(folder+"manifest.yaml")
                if (STAGE/(folder+"WARNINGS.md")).exists():keep.add(folder+"WARNINGS.md")
                assert json.loads((STAGE/(folder+"analysis-status.json")).read_bytes())["exit_code"]==0
                discard.update((folder+"analysis-status.json",f"{mode}/{g}.log"))
            else:
                assert "READ analysis finished." in (STAGE/(folder+"run.log")).read_text()
                discard.update(folder+"panel."+ext for ext in ("bim","fam","bed"))
                discard.add(folder+"run.log")
    assert keep.issubset(contents)
    extra=[k for k in contents if k not in keep|discard and not k.startswith("deps/") and not ("/" not in k and k.startswith("study_") and k.endswith(".py"))]
    assert not extra,extra
    return sorted(keep)
def verify():
    members=json.loads((STORE/"members.json").read_bytes());seen=set()
    with tarfile.open(ARCHIVE,"r|gz") as arc:
        for v in arc:
            assert v.isfile() and v.name not in seen and v.size==members[v.name][0]
            assert hashlib.file_digest(arc.extractfile(v),"sha256").hexdigest()==members[v.name][1]
            seen.add(v.name)
    assert seen==set(members)
    return members
def retain():
    os.umask(0o077);STORE.mkdir(parents=True,exist_ok=True,mode=0o700)
    verify_inputs();keep=classify()
    members={k:[(STAGE/k).stat().st_size,sha(STAGE/k)] for k in keep}
    with tarfile.open(ARCHIVE,"x:gz",compresslevel=1) as arc:
        for k in keep:arc.add(STAGE/k,arcname=k,recursive=False)
    save(STORE/"members.json",members);assert verify()==members
    report=dict(status="PASS",directory="~/.local/share/omicsmatic/readv2/study-v1/",archive=ARCHIVE.name,
        archive_sha256=sha(ARCHIVE),archive_bytes=ARCHIVE.stat().st_size,
        member_count=len(members),member_bytes=sum(v[0] for v in members.values()),inventory="members.json",
        inventory_sha256=sha(STORE/"members.json"),complete_member_readback=True,
        scope="Private cohort memberships, original and native scientific tables and plots from all three cohorts at 50 and 5 Mb, native diagnostics, and the aggregate study audit.",
        restore="Verify the archive and inventory SHA-256, unpack privately and check each member hash. Restore the three publisher supplements by their recorded generations. Rebuild the PLINK inputs from the untouched OMIX deposit with study_prepare.py, then check the panel hashes in STUDY-PANELS.json.")
    save(STORE/"STUDY-PRIVATE-RETENTION.json",report)
    shutil.copyfile(STAGE/"study_storage.py",STORE/"study_storage.py")
    save(STORE/"stage.json",snapshot())
def clean(commit):
    assert len(commit)==40 and set(commit)<=set("0123456789abcdef")
    assert Path.cwd()!=STAGE and STAGE not in Path.cwd().parents
    verify_inputs()
    members=verify();rep=json.loads((STORE/"STUDY-PRIVATE-RETENTION.json").read_bytes())
    assert sha(ARCHIVE)==rep["archive_sha256"] and sha(STORE/"members.json")==rep["inventory_sha256"]
    snap=snapshot();assert snap==json.loads((STORE/"stage.json").read_bytes())
    for proc in Path("/proc").glob("[0-9]*"):
        if proc.name==str(os.getpid()):continue
        try:links=[proc/"cwd",proc/"exe",*list((proc/"fd").iterdir())]
        except (PermissionError,FileNotFoundError):continue
        for link in links:
            try:dest=os.readlink(link)
            except OSError:continue
            assert dest!=str(STAGE) and not dest.startswith(str(STAGE)+"/"),proc.name
    inodes={}
    for p in [STAGE,*STAGE.rglob("*")]:
        st=p.lstat();inodes[(st.st_dev,st.st_ino)]=st.st_blocks
    allocated=512*sum(inodes.values())
    before=shutil.disk_usage(STAGE.parent).free
    shutil.rmtree(STAGE)
    after=shutil.disk_usage(STAGE.parent).free
    assert not STAGE.exists() and sha(ARCHIVE)==rep["archive_sha256"]
    save(STORE/"STUDY-CLEANUP.json",dict(status="PASS",removed_path=str(STAGE),publication_commit=commit,files=len(snap),
         logical_file_bytes=sum(v[0] for v in snap.values()),unique_allocated_bytes=allocated,
         free_before=before,free_after=after,measured_change_bytes=after-before,
         private_members_verified=len(members),reference_generations_verified=3,original_deposit_files_preserved=3,
         checks="Verified exact owner, absence of symlinks and open handles, unchanged stage inventory and all input, archive and GCS-generation hashes before retirement.",
         recovery="STUDY-PRIVATE-RETENTION.json, STUDY-REFERENCES.json and STUDY-PANELS.json"))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("op",choices=["retain","verify","clean"]);p.add_argument("--commit")
    a=p.parse_args()
    if a.op=="retain":retain()
    elif a.op=="clean":clean(a.commit)
    else:verify()
