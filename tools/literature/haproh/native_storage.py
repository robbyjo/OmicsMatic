"""Retain the measured hapROH scientific products privately and retire the published feature's scratch."""
import argparse
import datetime
import hashlib
import json
import os
import shutil
import stat
import tarfile
from pathlib import Path

ROOT=Path("/tmp/omicsmatic-haproh-native-20261208")
BASE=Path.home()/".local/share/omicsmatic/haproh/native-v1"
ARCHIVE=BASE/"human-autosomal-ROH.tar.gz"
INDEX=BASE/"members.json"
RETAINED=BASE/"retention.json"
CASES=("bench-seeded","bench-unseeded","bench-vignette","study-P025","study-P071","study-emissions")
SCRIPTS=("native_compare.py","native_study_compare.py","native_emission_compare.py","native_storage.py")


def sha(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()


def save(path,data):
    with path.open("x") as f:
        json.dump(data,f,indent=2,allow_nan=False)
        f.write("\n")


def actual_members():
    members={}
    with tarfile.open(ARCHIVE,"r|gz") as tar:
        for item in tar:
            name=Path(item.name)
            assert item.isfile() and not name.is_absolute() and ".." not in name.parts and item.name not in members
            with tar.extractfile(item) as f:
                members[item.name]={"sha256":hashlib.file_digest(f,"sha256").hexdigest(),"bytes":item.size}
    return members


def products():
    for name in CASES:
        root=ROOT/name
        assert (root/"comparison.json").is_file()
        for p in sorted(root.rglob("*")):
            if p.is_file(): yield p
    yield from (ROOT/name for name in SCRIPTS)


def retain():
    BASE.mkdir(mode=0o700,parents=True,exist_ok=True)
    assert BASE.resolve()==BASE and BASE.stat().st_uid==os.getuid()
    index={}
    reports={}
    for case in CASES:
        obs=json.loads((ROOT/case/"comparison.json").read_bytes())
        checks=list(obs["results"].values()) if "results" in obs else [obs]
        assert all(c["markers"]>0 and c["markers"]==c["identical_saved_values"] for c in checks)
        assert obs["jar_sha256"]==sha(ROOT/"transport/verified.jar")
        reports[case]=obs
    for path in products():
        assert path.resolve()==path and path.is_file()
        index[str(path.relative_to(ROOT))]={"sha256":sha(path),"bytes":path.stat().st_size}
    with tarfile.open(ARCHIVE,"x:gz",compresslevel=5) as tar:
        for name in index: tar.add(ROOT/name,arcname=name,recursive=False)
    assert actual_members()==index
    save(INDEX,index)
    save(BASE/"comparison.json",{"status":"PASS","source_version":"hapROH 0.70","comparisons":reports,
         "precision":"Original per-marker posterior0.csv uses six decimal places. Physical positions, Morgan maps and segment endpoints were compared as well.",
         "readcount_input":"Two alleles per measured diploid genotype from the Ranis EIGENSTRAT, encoded as counts."})
    save(RETAINED,{"status":"PASS","private_archive":str(ARCHIVE),"archive_bytes":ARCHIVE.stat().st_size,
        "archive_sha256":sha(ARCHIVE),"private_member_index":str(INDEX),"index_sha256":sha(INDEX),
        "summary_sha256":sha(BASE/"comparison.json"),"member_count":len(index),"full_readback":True,
        "restore":"Verify archive SHA-256 and member index before extraction on the authorized host. Comparator scripts and source tables are included. Original reference versions and restoration paths are in the haproh study, method and original reference receipts."})
    print("Retained and verified",len(index),"scientific members")


def retire(publication):
    assert len(publication)==40 and all(c in "0123456789abcdef" for c in publication)
    saved=json.loads(RETAINED.read_bytes())
    assert sha(ARCHIVE)==saved["archive_sha256"] and sha(INDEX)==saved["index_sha256"]
    index=json.loads(INDEX.read_bytes());assert actual_members()==index
    assert all(index[str(p.relative_to(ROOT))]["sha256"]==sha(p) for p in products())
    expected=set(CASES)|set(SCRIPTS)|{"transport","plot-transport"}
    assert {p.name for p in ROOT.iterdir()}==expected
    for name,files in (("transport",{"delta.zip","transfer.py","target.sha256","verified.jar","base.json.z"}),
                       ("plot-transport",{"delta.zip","target.sha256","verified.jar"})):
        p=ROOT/name
        assert {f.name for f in p.iterdir()}==files
        assert (p/"target.sha256").read_text().strip()==sha(p/"verified.jar")
    # Refuse to retire scratch while another process has a matching command, descriptor or cwd.
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if int(proc.name)==os.getpid() or proc.stat().st_uid!=os.getuid(): continue
            used=[(proc/"cmdline").read_bytes().decode(errors="replace")]
            for p in [proc/"cwd",*(proc/"fd").iterdir()]:
                try: used.append(os.readlink(p))
                except FileNotFoundError: pass
            assert not any(str(ROOT) in x for x in used),"active scratch consumer "+proc.name
        except (ProcessLookupError,PermissionError,FileNotFoundError): continue
    files=logical=allocated=0
    for p in ROOT.rglob("*"):
        st=p.lstat()
        assert p.resolve()==p and p.is_relative_to(ROOT) and st.st_uid==os.getuid() and st.st_dev==ROOT.stat().st_dev
        assert stat.S_ISREG(st.st_mode) or stat.S_ISDIR(st.st_mode)
        allocated+=st.st_blocks*512
        if p.is_file(): logical+=st.st_size; files+=1
    assert not (BASE/"cleanup.json").exists()
    before=shutil.disk_usage(ROOT).free
    shutil.rmtree(ROOT)
    after=shutil.disk_usage(ROOT.parent).free
    assert not ROOT.exists()
    save(BASE/"cleanup.json",{"status":"PASS","publication":publication,"utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "removed_root":str(ROOT),"top_level":sorted(expected),"regular_files":files,"logical_bytes":logical,"allocated_bytes":allocated,
        "free_before":before,"free_after":after,"free_change":after-before,"active_consumers":0,"private_archive":str(ARCHIVE),
        "protected_members":len(index),"archive_sha256":saved["archive_sha256"]})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("retain","retire"))
    parser.add_argument("--publication")
    args=parser.parse_args()
    os.umask(0o077)
    if args.action=="retain": retain()
    else: retire(args.publication)
