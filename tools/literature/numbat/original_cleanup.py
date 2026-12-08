"""Verify exact reference generations, protected scientific inputs, restored runtime and inactive stage."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import time
from original_runtime import PREFIX,R,save,sha
from original_retain import verify_archive

def check_cloud(ref):
    with sp.Popen(["gcloud","storage","cat",ref["object"]+"#"+ref["generation"]],stdout=sp.PIPE) as p:
        h=hashlib.sha256();size=0
        for b in iter(lambda:p.stdout.read(1<<20),b""):
            h.update(b);size+=len(b)
        assert p.wait()==0 and h.hexdigest()==ref["sha256"] and size==ref["bytes"]

def main(publication,execute):
    r=Path("/tmp/omicsmatic-numbat-original-20261208")
    assert len(publication)==40 and all(c in "0123456789abcdef" for c in publication)
    assert r==r.resolve() and not r.is_symlink() and r.stat().st_uid==os.getuid()
    facts={k:json.loads((r/("ORIGINAL-"+k+".json")).read_text()) for k in ["RUNTIME","REFERENCES","COMPARISON","DIAGNOSTICS","FINAL-DIAGNOSTICS","QUALIFIED-DIAGNOSTICS","PUBLICATION","NUMERICAL-RELEASE","RETENTION"]}
    assert all(v["status"]=="PASS" for v in facts.values())
    rr=facts["RETENTION"];ar=Path(os.path.expandvars(rr["archive"]));ix=ar.with_suffix(".inventory.json")
    assert sha(ar)==rr["archive_sha256"] and sha(ix)==rr["inventory_sha256"]
    inv=json.loads(ix.read_text());verify_archive(ar,inv)
    for k,v in inv.items():assert sha(r/k)==v
    refs=facts["REFERENCES"]["references"]
    with ThreadPoolExecutor(3) as pool:list(pool.map(check_cloud,refs))
    provenance=facts["RUNTIME"];package_records=[json.loads(p.read_text()) for p in sorted((PREFIX/"conda-meta").glob("*.json"))]
    assert sha(r/"source/main.R")==provenance["source_file_sha256"]["main.R"]
    assert len(package_records)==provenance["explicit_dependencies"]
    restored=("# platform: linux-64\n@EXPLICIT\n"+"\n".join(x["url"]+"#"+x["md5"] for x in package_records)+"\n").encode()
    assert hashlib.sha256(restored).hexdigest()==next(x["sha256"] for x in refs if x["object"].endswith("/linux-64.explicit"))
    assert not any(p.is_symlink() and str(p.resolve()).startswith(str(r)+"/") for p in PREFIX.rglob("*"))
    got=sp.check_output([R,"--vanilla","-e",'suppressPackageStartupMessages(library(numbat));cat(as.character(packageVersion("numbat")))'],text=True).strip()
    assert got==provenance["version"]
    allowed=set("""source refs data inputs mamba run.R __pycache__ diagnostics native-iteration1 worker-chr5 worker-chr5-qualified
        prepare.log input-counts.tsv refs.log install.log diagnostics.log compare.log retain.log
        original_prepare.R original_direct.R original_graphs.R original_controls.R original_runtime.py original_references.py
        original_diagnostics.py original_compare.py original_publication.py original_retain.py original_cleanup.py
        omicsmatic-warnings-qualified.jar publication.log diagnostics-final diagnostics-final.log
        omicsmatic-roundoff-qualified.jar original_probability.R original_numerical_release.py qualified-worker.R bounds.tsv qualified-full
        qualified-full.run.log compare-final.log numerical-release.log diagnostics-qualified diagnostics-qualified.log""".split())
    assert sha(r/"omicsmatic-warnings-qualified.jar")==facts["PUBLICATION"]["publication_jar_sha256"]
    assert sha(r/"omicsmatic-roundoff-qualified.jar")==facts["NUMERICAL-RELEASE"]["publication_jar_sha256"]
    for case in ["full","chr5","no-result"]:
        allowed.update(["direct-"+case,"direct-"+case+".log","packaged-"+case,"package-"+case+".log","graphs-"+case+".tsv"])
    for case in ["chr5","no-result","real-tsv"]:
        allowed.update(["final-"+case,"final-"+case+".log","final-graphs-"+case+".tsv"])
        allowed.update(["qualified-"+case,"qualified-"+case+".log","qualified-graphs-"+case+".tsv"])
    allowed.update("ORIGINAL-"+n+".json" for n in facts)
    actual={p.name for p in r.iterdir()};assert actual<=allowed,actual-allowed
    n=logical=links=0
    for p in r.rglob("*"):
        assert p.name!=".git" and not p.is_mount() and p.lstat().st_uid==os.getuid()
        if p.is_symlink():
            assert p.is_relative_to(r/"mamba")
            links+=1
        elif p.is_file():
            n+=1;logical+=p.stat().st_size
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.stat().st_uid!=os.getuid() or proc.name==str(os.getpid()):continue
            for fd in [proc/"cwd",*(proc/"fd").iterdir()]:
                loc=os.readlink(fd);assert loc!=str(r) and not loc.startswith(str(r)+"/"),proc.name
        except (PermissionError,FileNotFoundError,ProcessLookupError):continue
    before=shutil.disk_usage(r).free
    if execute:shutil.rmtree(r)
    after=shutil.disk_usage("/tmp").free
    rec=dict(status="PASS" if execute else "PREFLIGHT",publication=publication,retired_root=str(r) if execute else None,regular_files=n,
        logical_bytes=logical,before_free_bytes=before,after_free_bytes=after,measured_free_change_bytes=after-before,
        private_scientific_archive=rr["archive"],private_members_reread=len(inv),archive_sha256=rr["archive_sha256"],
        verified_runtime_version=got,installed_conda_packages=len(package_records),installed_symlinks_into_scratch=0,cache_symlinks=links,
        reference_generations_reread=len(refs),top_level_inventory=sorted(actual),mounted_subtrees=0,nested_git_worktrees=0,
        active_readers=0,utc=time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()))
    if execute:
        assert not r.exists() and R.is_file() and ar.is_file()
        save(ar.parent/"ORIGINAL-CLEANUP.json",rec)
    print(json.dumps(rec,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--publication",required=True);p.add_argument("--execute",action="store_true")
    a=p.parse_args();main(a.publication,a.execute)
