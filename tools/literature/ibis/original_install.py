"""Build the GPL 3.0 IBIS 1.20.9 source and its historical genetio gitlink without source edits."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request

IBIS = "664c53088181dd4b5b1b246a9ab69456d42b202c"
GENETIO = "4bd7e1570478df3e8fd53e03c535bfdefc3b6507"
SOURCES = {"ibis-1.20.9.tar.gz": ("ibis", IBIS, "b86df5a15a5e5910b45747594d27b08c20c524426f71de7e21b1accc3949b916"),
           "genetio-4bd7e15.tar.gz": ("genetio", GENETIO, "f5f91faffb1a8da251e1dfd91d26b0bf88da859e801ec5fc55151cf49cb438fb")}
BINARIES = ("ibis","bseg2seg","seg2coef","add-map-plink.pl","maplen.awk")

def sha(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def install(work, prefix):
    refs=work/"refs"
    refs.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=work) as scratch:
        for file,(name,commit,digest) in SOURCES.items():
            archive=refs/file
            if not archive.exists():
                urllib.request.urlretrieve(f"https://codeload.github.com/williamslab/{name}/tar.gz/{commit}",archive)
            assert sha(archive)==digest
            with tarfile.open(archive) as tar:
                tar.extractall(scratch,filter="data")
        src=Path(scratch)/f"ibis-{IBIS}"
        gen=Path(scratch)/f"genetio-{GENETIO}"
        shutil.copytree(gen,src/"genetio",dirs_exist_ok=True)
        subprocess.run(["make","-j2","ibis"],cwd=src,check=True)
        subprocess.run(["make","-j2","GPP=g++ -include cstdlib -include cstdint -include cstring","bseg2seg","seg2coef"],cwd=src,check=True)
        target=prefix/"bin"
        target.mkdir(parents=True,exist_ok=True)
        for name in BINARIES:
            destination=target/name
            if destination.exists():
                assert sha(src/name)==sha(destination),f"Existing runtime differs: {name}"
            else:
                shutil.copy2(src/name,destination)
                destination.chmod(0o755)

def report(work, prefix):
    target=prefix/"bin"
    banner=subprocess.run([str(target/"ibis")],text=True,stdout=subprocess.PIPE,check=False).stdout.splitlines()[0]
    assert "v1.20.9 " in banner
    record={"status":"PASS","tag":"1.20.9","source_commit":IBIS,"genetio_gitlink":GENETIO,"banner":banner,
            "licenses":{"ibis":"GPL-3.0","genetio":"GPL-3.0"},"runtime_root":"$HOME/.local/opt/omicsmatic/ibis/1.20.9",
            "compiler":subprocess.check_output(["g++","--version"],text=True).splitlines()[0],
            "compiler_note":"The detector used the upstream Makefile. Modern GCC required standard-library headers explicitly included by compiler flags for the two auxiliary C++ programs. All upstream file bytes were preserved.",
            "source_archives":{k:sha(work/"refs"/k) for k in SOURCES},
            "installed_sha256":{k:sha(target/k) for k in BINARIES}}
    (work/"ORIGINAL-RUNTIME.json").write_text(json.dumps(record,indent=2)+"\n")
if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("work",type=Path);a.add_argument("--prefix",type=Path,default=Path.home()/".local/opt/omicsmatic/ibis/1.20.9");a.add_argument("--report-only",action="store_true");o=a.parse_args()
    if not o.report_only: install(o.work.resolve(),o.prefix.resolve())
    report(o.work.resolve(),o.prefix.resolve())
