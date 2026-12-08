"""Postpublication, checksum-guarded retirement of exactly the original sccomp staging tree."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import time
from original_runtime import CACHE,MODELS,PREFIX,R,environment,save,sha
from original_retain import verify
from original_suite import PROFILES

def check_remote(x):
    with sp.Popen(["gcloud","storage","cat",x["object"]+"#"+x["generation"]],stdout=sp.PIPE) as child:
        h=hashlib.file_digest(child.stdout,"sha256").hexdigest()
        assert child.wait()==0 and h==x["sha256"]

def main(publication,execute):
    r=Path("/tmp/omicsmatic-sccomp-original-20261208")
    assert len(publication)==40 and all(c in "0123456789abcdef" for c in publication)
    assert r.resolve()==r and r.stat().st_uid==os.getuid() and not r.is_symlink()
    names=["COMPARISON","DIAGNOSTICS","RUNTIME","REFERENCES","INITIAL","RETENTION","MOUSE","MOUSE-RETENTION","MOUSE-DIAGNOSTICS"]
    facts={k:json.loads((r/("ORIGINAL-"+k+".json")).read_text()) for k in names}
    assert all(x["status"]=="PASS" for x in facts.values())
    rt=facts["RUNTIME"];science=facts["RETENTION"]
    ar=Path(os.path.expandvars(science["private_archive"]));idx=ar.with_name(ar.name+".inventory.json")
    assert sha(ar)==science["archive_sha256"] and sha(idx)==science["member_inventory_sha256"]
    members=json.loads(idx.read_text());verify(ar,members)
    assert all(sha(r/k)==v for k,v in members.items())
    for k in ["COMPARISON","DIAGNOSTICS","INITIAL","RETENTION"]:
        filename="ORIGINAL-"+k+".json"
        assert sha(ar.parent/"aggregate-records"/filename)==sha(r/filename)
    mouse=facts["MOUSE-RETENTION"];mar=Path(os.path.expandvars(mouse["archive"]));mix=mar.with_name(mar.name+".inventory.json")
    assert sha(mar)==mouse["archive_sha256"] and sha(mix)==mouse["inventory_sha256"]
    mouse_members=json.loads(mix.read_text());verify(mar,mouse_members)
    assert all(sha(r/"mouse"/k)==v for k,v in mouse_members.items())
    refs=facts["REFERENCES"]["references"]+[facts["MOUSE"]["reference"]]
    with ThreadPoolExecutor(3) as pool:list(pool.map(check_remote,refs))
    installed=PREFIX/"lib/R/library/sccomp/stan"
    for m in MODELS:
        assert sha(installed/m)==rt["compiled_elf_sha256"][m]
        assert sha(installed/(m+".stan"))==rt["original_source_file_sha256"]["inst/stan/"+m+".stan"]
        assert (CACHE/(m+".rds")).is_file()
    meta=[json.loads(f.read_text()) for f in sorted((PREFIX/"conda-meta").glob("*.json"))]
    assert len(meta)==rt["linux_dependency_count"]
    lock=("# platform: linux-64\n@EXPLICIT\n"+"\n".join(p["url"]+"#"+p["md5"] for p in meta)+"\n").encode()
    assert hashlib.sha256(lock).hexdigest()==rt["linux_explicit_sha256"]
    assert not any(p.is_symlink() and str(p.resolve()).startswith(str(r)+"/") for p in PREFIX.rglob("*"))
    assert sp.check_output([R,"--vanilla","-e",'cat(as.character(packageVersion("sccomp")))'],env=environment(),text=True).strip()=="2.0.0"
    source=r/"source"
    def git(*args):return sp.check_output(["git","-C",source,*args],text=True).strip()
    orig_head="2a87deb7979d10242b7eba4aacad27e5263f1963"
    assert git("rev-parse","HEAD")==git("rev-parse","origin/master")==orig_head and not git("status","--porcelain")
    assert not git("stash","list") and sum(x.startswith("worktree ") for x in git("worktree","list","--porcelain").splitlines())==1
    assert git("remote","get-url","origin")=="https://github.com/MangiolaLaboratory/sccomp.git"
    assert sp.check_output(["git","ls-remote",git("remote","get-url","origin"),"refs/heads/master"],text=True).split()[0]==orig_head
    allow=set("""source bioc refs mamba human mouse prediction diagnostics __pycache__ run.R install.log sourceinstall.log compile.log jobs.log
    runtime.log cloud.log prediction.log final-controller.log diagnostics.log retention.log initial-suite.log base-suite.log paper-suite.log
    initial-comparison.json base-comparison.json paper-comparison.json inspect_restore.R inspect_restore.log diagnostic-pilot-ret.tsv
    raw-prop.log candidate-worker-count.log candidate-worker-prop.log candidate-relocated-count candidate-relocated-prop
    relocated-count.tsv relocated-prop.tsv relocated-count.log relocated-prop.log""".split())
    allow.update("ORIGINAL-"+k+".json" for k in names)
    allow.update("original_"+s for s in ["cleanup.py","compare.R","diagnostics.py","direct.R","human.py","interchange.py","mouse.py","mouse_retain.py","prediction.R",
                                         "references.py","retain.py","runtime.py","suite.py"])
    for case in PROFILES:
        scope="paper" if case.startswith("p145-") else "base"
        stem=scope+"-"+case
        allow.update([case+".log","direct-"+case,stem,stem+".log",stem+"-restore.log",stem+"-compare.tsv","interchange-"+case,"interchange-"+case+".log"])
        if case in ("p228","kang","kang-path","kang-vb","kang-outlier"):allow.update(["initial-"+case,"initial-"+case+".log"])
        if case in ("p228","kang","kang-path"):allow.update(["worker-"+case+".log","moved-"+case,"restore-"+case+".log"])
    actual={x.name for x in r.iterdir()};assert actual<=allow,actual-allow
    files=logical=links=0
    for path in r.rglob("*"):
        assert path.lstat().st_uid==os.getuid() and not path.is_mount()
        if path.name==".git":assert path==source/".git"
        if path.is_symlink():
            assert path.is_relative_to(r/"mamba") or path.is_relative_to(source)
            links+=1
        elif path.is_file():files+=1;logical+=path.stat().st_size
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.stat().st_uid!=os.getuid() or proc.name==str(os.getpid()):continue
            for fd in [proc/"cwd",*(proc/"fd").iterdir()]:
                name=os.readlink(fd);assert name!=str(r) and not name.startswith(str(r)+"/"),proc.name
        except (PermissionError,FileNotFoundError,ProcessLookupError):pass
    before=shutil.disk_usage(r).free
    if execute:shutil.rmtree(r)
    after=shutil.disk_usage("/tmp").free
    receipt=dict(status="PASS" if execute else "PREFLIGHT",publication=publication,retired_root=str(r) if execute else None,
        regular_files=files,logical_bytes=logical,symlinks=links,before_free_bytes=before,after_free_bytes=after,
        measured_free_change_bytes=after-before,private_archive=science["private_archive"],archive_sha256=science["archive_sha256"],
        private_aggregate_reports=science["private_archive"].rsplit("/",1)[0]+"/aggregate-records/",mouse_archive=mouse["archive"],
        private_members_reread=len(members),mouse_archive_reread=len(mouse_members),gcs_generations_reread=len(refs),protected_conda_packages=len(meta),protected_stan_binaries=len(MODELS),
        temporary_upstream_clone=orig_head,protected_user_edits=0,active_readers=0,installed_symlinks_into_scratch=0,
        retired_top_level_entries=len(actual),private_cleanup_inventory=science["private_archive"].rsplit("/",1)[0]+"/ORIGINAL-CLEANUP-INVENTORY.json",
        utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()))
    if execute:
        assert not r.exists() and R.is_file() and ar.is_file()
        save(ar.parent/"ORIGINAL-CLEANUP-INVENTORY.json",sorted(actual))
        save(ar.parent/"ORIGINAL-CLEANUP.json",receipt)
    print(json.dumps(receipt))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--publication",required=True);p.add_argument("--execute",action="store_true")
    v=p.parse_args();main(v.publication,v.execute)
