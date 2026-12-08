"""Retain ANGSD contamination results and retire only the published, idle, single-owner original stage."""
import argparse
import concurrent.futures
import hashlib
import json
import os
import shutil
import stat
import subprocess
import tarfile
from pathlib import Path
from original_compare import CASES, ROOT, sha

STORE=Path.home()/".local/share/omicsmatic/angsd/measured-male-X"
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




def retain():
    STORE.mkdir(parents=True,exist_ok=True,mode=0o700)
    assert STORE.resolve(strict=True)==STORE and STORE.stat().st_uid==os.getuid()
    assert not any(p.exists() for p in (ARCHIVE,INDEX,RECEIPT))
    selected=[ROOT/("ORIGINAL-"+n+".json") for n in ("REFERENCE","JACKKNIFE","COMPARISON","SOURCE")]
    assert all(json.loads(f.read_bytes())["status"]=="PASS" for f in selected)
    for phase in ("source","package"):
        for case in CASES:
            d=ROOT/phase/case
            assert (d/"source-counts.tsv").is_file()
            for n in ("estimator.log","source-counts.tsv","counts.icnts.gz","estimates.tsv","WARNINGS.md"):
                if (d/n).is_file(): selected.append(d/n)
    for id_ in ("NA12889","HG00096","measured-mix"):
        d=ROOT/"direct"/id_
        selected.extend(d/n for n in ("p1.log","p2.log","p1.exit","p2.exit","print.txt","counts.icnts.gz"))
    selected.extend(ROOT/"mixture"/n for n in ("GBR-sampled.bam","measured-mix.bam","measured-mix.bam.bai"))
    index={str(p.relative_to(ROOT)):sha(p) for p in selected}
    with tarfile.open(ARCHIVE,"x:gz") as tar:
        for p in selected: tar.add(p,arcname=str(p.relative_to(ROOT)),recursive=False)
    assert archived_members()==index
    save(INDEX,index)
    save(RECEIPT,dict(status="PASS",private_archive=str(ARCHIVE),bytes=ARCHIVE.stat().st_size,
        members=len(index),archive_sha256=sha(ARCHIVE),index_sha256=sha(INDEX),full_readback=True,
        restore="Verify the private archive and member index, then extract in a private directory. Restore public BAM intervals and HapMap/mappability files from the generations in ORIGINAL-REFERENCE.json. Build 0.935 and 0.944 using the installer, run original_benchmark.py --prepare, and run the source and packaged profiles from original_compare.py."))
    print("Retained",len(index),"measured ANGSD products")

def inventory():
    top={"direct","source","package","runtime","installer-tests","mixture","references","install_runtime.sh",
         "original_benchmark.py","original_compare.py","original_public.py","original_reference.py","original_storage.py",
         "direct-replay.log","package-replay.log","reference.log","reference.exit","ORIGINAL-REFERENCE.json",
         "ORIGINAL-JACKKNIFE.json","ORIGINAL-COMPARISON.json","ORIGINAL-SOURCE.json","PUBLIC-REFERENCE.json","PUBLIC-COMPARISON.json"}
    assert ROOT.resolve(strict=True)==ROOT and ROOT.stat().st_uid==os.getuid() and not ROOT.is_mount()
    assert {p.name for p in ROOT.iterdir()}==top
    known_links={"runtime/htslib/htscodecs.mk":"htscodecs_bundled.mk"}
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
    revisions={"0.935":"fe3546fd4a8cb1f7462799b38b0aac620ca40fe0","0.944":"32460d5932208f9bab12b26ba2bb1b0e8b4050d3",
               "current":"5b467f072c409d6cdc506b56f3e8d0dfe841ca81","htslib":"0cadce238af0c6398751999bad703d4b19615860"}
    for name,rev in revisions.items():
        path=ROOT/"runtime"/name
        cmd=["git","-C",str(path)]
        assert subprocess.check_output(cmd+["rev-parse","HEAD"],text=True).strip()==rev
        status=subprocess.check_output(cmd+["submodule","status","--recursive"],text=True).splitlines()
        assert all(line.startswith(" ") for line in status)
        if name=="htslib": assert len(status)==1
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
    def verify_reference(entry):
        name,info=entry
        path=ROOT/"runtime/0.935"/name if name.startswith("RES/") else ROOT/"references"/name
        assert sha(path)==info["sha256"]
        with subprocess.Popen(["gcloud","storage","cat",info["generation"]],stdout=subprocess.PIPE) as gcs:
            assert hashlib.file_digest(gcs.stdout,"sha256").hexdigest()==info["sha256"] and gcs.wait()==0
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(verify_reference,refs.items()))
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
