"""Retain Altai scientific calls and retire only the published, idle, single-owner original stage."""
import argparse
import hashlib
import json
import os
import shutil
import stat
import subprocess
import tarfile
from pathlib import Path
from original_compare import CASES, ROOT, sha

STORE=Path.home()/".local/share/omicsmatic/leehom/altai-historical"
ARCHIVE=STORE/"scientific-results.tar.gz"
INDEX=STORE/"members.json"
RECEIPT=STORE/"retention.json"

def save(path, value):
    with path.open("x") as out:
        json.dump(value, out, indent=2)
        out.write("\n")


def archived_members():
    index = {}
    with tarfile.open(ARCHIVE, "r|gz") as archive:
        for item in archive:
            assert item.isfile() and item.name not in index and not Path(item.name).is_absolute() and ".." not in Path(item.name).parts
            with archive.extractfile(item) as src:
                index[item.name] = hashlib.file_digest(src, "sha256").hexdigest()
    return index


def idle():
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.name == str(os.getpid()) or proc.stat().st_uid != os.getuid():
                continue
            argv = (proc / "cmdline").read_bytes().split(b"\0")
            assert not any(a.decode(errors="ignore").startswith(str(ROOT) + "/") for a in argv), ("active command", proc.name)
            for fd in [proc / "cwd", proc / "exe", *(proc / "fd").glob("*")]:
                try:
                    path = os.readlink(fd)
                    assert path != str(ROOT) and not path.startswith(str(ROOT) + "/"), ("active reader", proc.name)
                except OSError:
                    continue
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue



def products(folder):
    keep={"summary.txt","reads.bam","study-filter.tsv","eligible-merged.bam","eligible-merged.fq.gz"}
    return [p for p in folder.iterdir() if p.is_file() and (p.name in keep or
            (p.name.startswith("reads") and p.name.endswith(".fq.gz")))]

def retain():
    STORE.mkdir(parents=True,exist_ok=True,mode=0o700)
    assert STORE.resolve(strict=True)==STORE and STORE.stat().st_uid==os.getuid()
    for p in (ARCHIVE,INDEX,RECEIPT):
        assert not p.exists()
    receipts=[ROOT/n for n in ("ORIGINAL-REFERENCE.json","ORIGINAL-COMPARISON.json","ORIGINAL-SENSITIVITY.json","ORIGINAL-SOURCE.json")]
    assert all(json.loads(p.read_bytes())["status"]=="PASS" for p in receipts)
    selected=list(receipts)
    for lane in ("direct","fixed","package","candidate","selector-preflight"):
        for run in (ROOT/lane).iterdir():
            if run.is_dir() and (run/"summary.txt").is_file():
                selected.extend(products(run))
    selected.extend(products(ROOT/"sensitivity"))
    assert set(CASES)=={p.name for p in (ROOT/"package").iterdir() if p.is_dir()}
    assert all((ROOT/"package"/n/"summary.txt").is_file() for n in CASES)
    index={str(p.relative_to(ROOT)):sha(p) for p in selected}
    with tarfile.open(ARCHIVE,"x:gz") as archive:
        for p in selected:
            archive.add(p,arcname=str(p.relative_to(ROOT)),recursive=False)
    assert archived_members()==index
    save(INDEX,index)
    save(RECEIPT,dict(status="PASS",private_archive=str(ARCHIVE),archive_sha256=sha(ARCHIVE),
         bytes=ARCHIVE.stat().st_size,members=len(index),index_sha256=sha(INDEX),full_readback=True,
         restore="Verify the archive and member index, and extract to a private directory. Restore the three original Altai input generations listed in ORIGINAL-REFERENCE.json, verify SHA-256, and build each pinned source in ORIGINAL-SOURCE.json. The comparison script records the independent command lines."))
    print("Retained and verified",len(index),"measured products")

def inventory():
    top={"direct","fixed","package","candidate","selector-preflight","setup-diagnostic","sensitivity","runtime",
         "installer-tests","references","install_runtime.sh","original_compare.py","original_reference.py",
         "original_storage.py","original_sensitivity.py","direct-replay.log","package-replay.log","selector-preflight.log",
         "ORIGINAL-REFERENCE.json","ORIGINAL-COMPARISON.json","ORIGINAL-SOURCE.json","ORIGINAL-SENSITIVITY.json"}
    assert ROOT.resolve(strict=True)==ROOT and ROOT.stat().st_uid==os.getuid() and not ROOT.is_mount()
    assert {p.name for p in ROOT.iterdir()}==top
    known_links={"runtime/current/htslib/htscodecs.mk":"htscodecs_bundled.mk",
      "runtime/shimao/bamtools/lib/libbamtools.so":"libbamtools.so.2.3.0","runtime/shimao/bamtools/bin/bamtools":"bamtools-2.3.0"}
    found={}
    marks={}
    for p in ROOT.rglob("*"):
        rel=str(p.relative_to(ROOT)); st=p.lstat()
        assert st.st_uid==os.getuid() and st.st_dev==ROOT.stat().st_dev
        if stat.S_ISLNK(st.st_mode):
            found[rel]=os.readlink(p)
        else:
            assert stat.S_ISREG(st.st_mode) or stat.S_ISDIR(st.st_mode)
        marks[rel]=(st.st_mode,st.st_size,st.st_mtime_ns,st.st_dev,st.st_ino,st.st_blocks)
    assert found==known_links,found
    return marks

def source_guard():
    revisions={"source":"31f16ec94400ffc6c2fdd8879b0b0c09fa8a12e0","shimao":"fa36f20cd8720ebb596c155a8ea1bdd716a7e69e",
               "current":"1828beb05548ccc4eb6766ac04b13b61f2cd3e6d"}
    for name,rev in revisions.items():
        path=ROOT/"runtime"/name
        cmd=["git","-C",str(path)]
        assert subprocess.check_output(cmd+["rev-parse","HEAD"],text=True).strip()==rev
        status=subprocess.check_output(cmd+["submodule","status","--recursive"],text=True).splitlines()
        assert status and all(line.startswith(" ") for line in status)
        for repo in [path,*[path/line.split()[1] for line in status]]:
            checked=["git","-C",str(repo)]
            lines=subprocess.check_output(checked+["worktree","list","--porcelain"],text=True).splitlines()
            tops=[line.removeprefix("worktree ") for line in lines if line.startswith("worktree ")]
            gitdir=Path(subprocess.check_output(checked+["rev-parse","--absolute-git-dir"],text=True).strip())
            actual=Path(subprocess.check_output(checked+["rev-parse","--show-toplevel"],text=True).strip())
            assert actual==repo and gitdir.is_relative_to(path/".git") and len(tops)==1 and Path(tops[0]) in (repo,gitdir)
            for extra in ([],["--cached"]):
                subprocess.run(checked+["diff","--exit-code","--ignore-submodules=all",*extra],check=True)

def cleanup(revision):
    assert len(revision)==40 and all(c in "0123456789abcdef" for c in revision)
    record=json.loads(RECEIPT.read_bytes())
    index=json.loads(INDEX.read_bytes())
    assert sha(ARCHIVE)==record["archive_sha256"] and sha(INDEX)==record["index_sha256"]
    assert archived_members()==index and all(sha(ROOT/n)==d for n,d in index.items())
    refs=json.loads((ROOT/"ORIGINAL-REFERENCE.json").read_bytes())["objects"]
    for name,info in refs.items():
        assert sha(ROOT/"references"/name)==info["sha256"]
        with subprocess.Popen(["gcloud","storage","cat",info["generation"]],stdout=subprocess.PIPE) as gcs:
            assert hashlib.file_digest(gcs.stdout,"sha256").hexdigest()==info["sha256"] and gcs.wait()==0
    source_guard()
    marks=inventory()
    idle()
    assert marks==inventory() and not (STORE/"cleanup.json").exists() and shutil.rmtree.avoids_symlink_attacks
    before=shutil.disk_usage(ROOT).free
    shutil.rmtree(ROOT)
    after=shutil.disk_usage(ROOT.parent).free
    assert not ROOT.exists()
    save(STORE/"cleanup.json",dict(status="PASS",publication=revision,removed_stage=str(ROOT),
         removed_top_level=sorted({Path(n).parts[0] for n in marks}),entries=len(marks),
         file_count=sum(stat.S_ISREG(st[0]) for st in marks.values()),logical_bytes=sum(st[1] for st in marks.values() if stat.S_ISREG(st[0])),
         allocated_bytes=sum({(st[3],st[4]):st[5]*512 for st in marks.values()}.values()),free_before=before,free_after=after,
         free_change=after-before,scientific_members=len(index),private_archive=record["private_archive"],
         archive_sha256=record["archive_sha256"],references=[r["generation"] for r in refs.values()],restore=record["restore"]))
    print("Original Linux stage retired;",after-before,"bytes recovered")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=["retain","check","cleanup"])
    parser.add_argument("--published")
    args=parser.parse_args()
    os.umask(0o077)
    if args.action=="retain": retain()
    elif args.action=="check":
        source_guard()
        print("Checked",len(inventory()),"original stage entries")
    else: cleanup(args.published)
