"""Retain measured public-human study evidence privately and remove only the published ANGSD study stage."""
import argparse
import gzip
import hashlib
import importlib.util
import json
import os
import re
import shutil
import stat
import tarfile
from pathlib import Path

STAGE=Path("/tmp/omicsmatic-angsd-study-20261208")
VAULT=Path.home()/".local/share/omicsmatic/angsd/study-v1"
ARCHIVE=VAULT/"P002-P071-human-qc.tar"
SCRIPTS={"study_prepare.py","study_download.py","study_empirical.py","study_host_pipeline.py","study_references.py","study_storage.py","study_workbook.py"}
TOP_FILES=SCRIPTS|{"P071-table.xlsx","p071-rows.json","deps.log","pdf-deps.log","host.log","higher-download.log","high-qualification.log","download-retry.log"}
TOP_DIRS={"public","publication","ref","gcs","empirical","qualification","prior","high-coverage","deps","ocr"}
LINKS={
 "ocr/runtime/usr/share/doc/tesseract-ocr/changelog.Debian.gz":"../libtesseract5/changelog.Debian.gz",
 "ocr/runtime/usr/lib/x86_64-linux-gnu/libopenjp2.so.7":"libopenjp2.so.2.5.0",
 "ocr/runtime/usr/lib/x86_64-linux-gnu/libtesseract.so.5":"libtesseract.so.5.0.3",
 "ocr/runtime/usr/lib/x86_64-linux-gnu/liblept.so.5":"liblept.so.5.0.4"}
PUBLIC={"STUDY-P002-HOST.json","STUDY-P071-TABLE.json","STUDY-P071-SPARSE.json","STUDY-P071-EMPIRICAL.json","STUDY-REFERENCES.json"}
METADATA={"metadata-sra","metadata-esearch","p002-run-records.xml"}


def digest(path,decompress=False):
    with (gzip.open(path,"rb") if decompress else path.open("rb")) as fp:
        return hashlib.file_digest(fp,"sha256").hexdigest()


def read(path):return json.loads(path.read_bytes())


def write(path,obj):
    with path.open("x") as out:json.dump(obj,out,indent=2,sort_keys=True);out.write("\n")


def survey():
    assert STAGE.resolve()==STAGE and STAGE.parent==Path("/tmp") and not STAGE.is_mount()
    assert STAGE.owner()==Path.home().owner() and STAGE.stat().st_mode&0o077==0
    files={}
    for path in STAGE.rglob("*"):
        st=path.lstat();k=path.relative_to(STAGE).as_posix()
        assert st.st_uid==os.getuid() and not path.is_mount()
        if path.is_symlink():
            assert os.readlink(path)==LINKS[k] and path.resolve(strict=True).is_relative_to(STAGE/"ocr/runtime")
        elif stat.S_ISDIR(st.st_mode):
            assert k.split("/",1)[0] in TOP_DIRS;continue
        else:assert stat.S_ISREG(st.st_mode)
        assert k.split("/",1)[0] in TOP_DIRS|TOP_FILES
        files[k]=[st.st_size,st.st_mtime_ns,st.st_ino]
    return files


def check_references():
    loc=STAGE/"gcs/study_references.py";spec=importlib.util.spec_from_file_location("gcs_pin",loc)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    r=read(STAGE/"public/STUDY-REFERENCES.json");assert len(r["objects"])==8
    session=m.session()
    for row in r["objects"]:
        assert m.pin(session,STAGE,row["uri"],row["local"],row["source"],row["attribution"],row["generation"])==row


def scientific_files(files):
    refs={r["local"] for r in read(STAGE/"public/STUDY-REFERENCES.json")["objects"]}
    assert {p.name for p in (STAGE/"public").iterdir()}==PUBLIC
    public=read(STAGE/"public/STUDY-P071-EMPIRICAL.json")
    high=read(STAGE/"high-coverage/download.json");b=STAGE/"high-coverage"/(high["run"]+".bam")
    assert public["complete_public_human_deposited_BAMs"]==4 and digest(b)==high["sha256"]
    assert all(k in files for k in refs)
    selected=[]
    for k in sorted(files):
        path=Path(k);top=path.parts[0];name=path.name
        if k in refs or k in SCRIPTS or top in {"deps","gcs"} or k in LINKS:continue
        if top=="ref":
            assert name in METADATA;selected.append(k)
        elif top=="public" or top=="publication" or top=="qualification":selected.append(k)
        elif top=="p071-rows.json":selected.append(k)
        elif top=="ocr":
            if re.fullmatch(r"page-[1-4]\.txt",name):selected.append(k)
            else:assert path.parts[1]=="runtime" or name.endswith(".deb") or name=="fetch.log"
        elif top=="empirical":
            if name=="chrX.icnts.gz":
                matched=STAGE/"qualification"/path.parts[1]/name
                assert digest(matched,True)==digest(STAGE/k,True);continue
            assert name in {"chrX.arg","count.log","contam.log","contam.out"};selected.append(k)
        elif top=="prior":
            if path.parts[1]=="whole":
                if name.endswith(".bam"):selected.append(k)
                else:assert name.endswith(".bam.bai")
            else:assert path.parts[1:3]==("prefixes","P071") and name.endswith(".json")
        elif top=="high-coverage":
            if len(path.parts)==2 and name==".download.lock":
                assert (STAGE/k).stat().st_size==0;continue
            if len(path.parts)==3:
                assert path.parts[1]=="download" and re.fullmatch(r"\d+\.part",name);continue
            if name==b.name or name=="download.json":selected.append(k)
            else:assert name==b.name+".bai"
        else:assert k in TOP_FILES and k.endswith(".log")
    assert sum(k.startswith("prior/whole/") for k in selected)==3
    for folder in (STAGE/"qualification").iterdir():
        a=folder/"chrX.icnts.gz";n=folder/"counts/counts.icnts.gz"
        assert digest(a,True)==digest(n,True)==read(folder/"private-comparison.json")["sha256_decoded_counts"]
        assert a.relative_to(STAGE).as_posix() in selected and n.relative_to(STAGE).as_posix() in selected
    for p in (STAGE/"high-coverage/download").glob("*.part"):
        offset=int(p.stem)
        with b.open("rb") as fp:
            fp.seek(offset);assert fp.read(p.stat().st_size)==p.read_bytes()
    return selected


def readback():
    members=read(VAULT/"members.json");seen=set()
    with tarfile.open(ARCHIVE,"r|") as tar:
        for entry in tar:
            assert entry.isfile() and entry.name in members and entry.name not in seen
            size,sha=members[entry.name];assert entry.size==size
            with tar.extractfile(entry) as file:assert hashlib.file_digest(file,"sha256").hexdigest()==sha
            seen.add(entry.name)
    assert seen==members.keys();return members


def retain():
    os.umask(0o077);VAULT.mkdir(mode=0o700,parents=True,exist_ok=True)
    check_references();before=survey();selected=scientific_files(before)
    members={k:[before[k][0],digest(STAGE/k)] for k in selected}
    with tarfile.open(ARCHIVE,"x") as out:
        for key in selected:out.add(STAGE/key,arcname=key,recursive=False)
    write(VAULT/"members.json",members);assert readback()==members and survey()==before
    write(VAULT/"stage.json",before)
    write(VAULT/"STUDY-PRIVATE-RETENTION.json",dict(status="PASS",archive="~/.local/share/omicsmatic/angsd/study-v1/"+ARCHIVE.name,
        archive_bytes=ARCHIVE.stat().st_size,archive_sha256=digest(ARCHIVE),member_count=len(members),member_bytes=sum(x[0] for x in members.values()),
        inventory_sha256=digest(VAULT/"members.json"),complete_member_readback=True,verified_public_reference_generations=8,
        scope="Complete deposited Shimao inputs and measurement outputs, private participant-level workbook audit, original metadata and public aggregate results. All individual-level outputs stay on the authorized host.",
        restore="Verify the archive SHA-256 and members.json checksum, extract privately, then verify each member against members.json. Restore original public references using STUDY-REFERENCES.json. Recreate BAM indexes with pysam.index."))
    shutil.copyfile(STAGE/"study_storage.py",VAULT/"study_storage.py")


def active():
    for proc in Path("/proc").glob("[0-9]*"):
        if proc.name==str(os.getpid()):continue
        try:links=[proc/"cwd",proc/"exe",*(proc/"fd").iterdir()]
        except (FileNotFoundError,PermissionError):continue
        for link in links:
            try:value=os.readlink(link)
            except OSError:continue
            assert value!=str(STAGE) and not value.startswith(str(STAGE)+"/"),proc.name


def clean(commit):
    assert re.fullmatch("[a-f0-9]{40}",commit) and not Path.cwd().is_relative_to(STAGE)
    report=read(VAULT/"STUDY-PRIVATE-RETENTION.json")
    assert digest(ARCHIVE)==report["archive_sha256"] and digest(VAULT/"members.json")==report["inventory_sha256"]
    check_references();members=readback();snap=survey();assert snap==read(VAULT/"stage.json")
    assert scientific_files(snap)==sorted(members)
    active()
    blocks={}
    for path in [STAGE,*STAGE.rglob("*")]:
        st=path.lstat();blocks[(st.st_dev,st.st_ino)]=st.st_blocks
    logical=sum(v[0] for v in snap.values());allocated=sum(blocks.values())*512
    before=shutil.disk_usage(STAGE.parent).free;shutil.rmtree(STAGE);after=shutil.disk_usage(STAGE.parent).free
    assert not STAGE.exists() and ARCHIVE.stat().st_size==report["archive_bytes"]
    write(VAULT/"STUDY-CLEANUP.json",dict(status="PASS",publication_commit=commit,removed_path=str(STAGE),deleted_files=len(snap),
        logical_file_bytes=logical,unique_allocated_bytes=allocated,free_before=before,free_after=after,measured_free_change_bytes=after-before,
        private_archive_members_verified=len(members),immutable_public_references_verified=8,
        preservation="Original retained BAM archive, independent workspaces, pinned source inputs and private scientific archive preserved. Stage ownership, symlink targets, active processes, complete archive members, download fragments and source generations were checked.",
        recovery="STUDY-REFERENCES.json and STUDY-PRIVATE-RETENTION.json."))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("action",choices=["retain","verify","clean"]);p.add_argument("--commit")
    a=p.parse_args()
    if a.action=="retain":retain()
    elif a.action=="clean":clean(a.commit)
    else:readback()
