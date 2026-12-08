"""Verify private science and immutable references before retiring the single completed original stage."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import subprocess
import tarfile
from original_initial import ROOT as RUNTIME
from original_resources import sha as digest, save

STAGE = Path("/tmp/omicsmatic-ciri-original-20261208")
STORE = Path.home()/".local/share/omicsmatic/ciri/original"
TOP = set("""
CIRI2-LICENSE.txt CIRIerror.log CIRIquant-1.1.3 CIRIquant-v1.1.3.tar.gz
CIRIquant-v1.1.3.tar.gz.curl.log CiriOriginal.java ORIGINAL-COMPARISON.json
ORIGINAL-DIAGNOSTICS.json ORIGINAL-INTERIM.json ORIGINAL-REFERENCES.json ORIGINAL-RESTORE.json
ORIGINAL-RETENTION.json ORIGINAL-RUNTIME.json __pycache__ bwa-index.log chr1.yml
ciri2-2.0.6-pl5321hdfd78af_0.conda correct-direct-supplied.log diagnostics
diagnostics-global-config-pilot direct final-detect.log final-diagnostics.log final-quant.log
final-raw.log hg19-chr1-original-indices.tar.gz hisat-index.log independent initial.log
install.log observed observed-incomplete orig-detect.log orig-quant.log original_cleanup.py
original_compare.py original_diagnostics.py original_initial.py original_inputs.py
original_profiles.py original_resources.py original_restore_check.py original_retain.py
original_runtime.py pack-detect.log pack-quant.log packaged packaged-global-config-pilot
primary-packaged.log qualified-detect.log qualified-diagnostics.log qualified-quant.log
qualified-raw.log range-reads.log reads.log reference.log restore-check restore-final.log
restore.log routing-check scientific-close.log source-v1.1.3.tar.gz
source-v1.1.3.tar.gz.curl.log test_data test_data.tar.gz test_data.tar.gz.curl.log
wrong-path-pilot
""".split())


def state():
    assert STAGE.parent == Path("/tmp") and STAGE.resolve(strict=True) == STAGE and STAGE.lstat().st_uid == os.getuid()
    names = {p.name for p in STAGE.iterdir()}
    assert names.issubset(TOP), sorted(names - TOP)
    assert {"direct","packaged","observed","ORIGINAL-COMPARISON.json","ORIGINAL-RETENTION.json"}.issubset(names)
    records = {}
    for base, dirs, files in os.walk(STAGE, followlinks=False):
        for name in sorted(dirs + files):
            p = Path(base) / name
            metadata = p.lstat()
            assert metadata.st_uid == os.getuid() and (stat.S_ISDIR(metadata.st_mode) or stat.S_ISREG(metadata.st_mode) or stat.S_ISLNK(metadata.st_mode)), p
            target = os.readlink(p) if p.is_symlink() else None
            records[str(p.relative_to(STAGE))] = (metadata.st_mode, metadata.st_size, metadata.st_mtime_ns, metadata.st_blocks, target, metadata.st_dev, metadata.st_ino)
    return names, records


def active_readers():
    target = str(STAGE)
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            same_owner = proc.stat().st_uid == os.getuid()
        except FileNotFoundError:
            continue
        if not same_owner or int(proc.name) == os.getpid():
            continue
        for location in [proc / "cwd", proc / "exe", *(proc / "fd").glob("*")]:
            try:
                value = os.readlink(location)
            except OSError:
                continue
            if value == target or value.startswith(target + "/"):
                raise RuntimeError(f"Process {proc.name} is using the original stage")
        try:
            args = (proc / "cmdline").read_bytes().split(b"\0")
        except OSError:
            continue
        if any(a.decode(errors="ignore").startswith(target + "/") for a in args):
            raise RuntimeError(f"Process {proc.name} references an original-stage input")


def main(published):
    assert re.fullmatch("[a-f0-9]{40}", published)
    names, before = state()
    active_readers()
    read = lambda n: json.loads((STAGE / ("ORIGINAL-" + n + ".json")).read_text())
    keep = read("RETENTION")
    archive = STORE / Path(keep["private_archive"]).name
    member_index = STORE / keep["member_inventory"]
    assert digest(archive) == keep["archive_sha256"] and digest(member_index) == keep["member_inventory_sha256"]
    with tarfile.open(archive, "r:gz") as stream:
        members = {e.name: hashlib.file_digest(stream.extractfile(e), "sha256").hexdigest() for e in stream if e.isfile()}
    assert members == json.loads(member_index.read_text()) and len(members) == keep["members"]
    refs = read("REFERENCES")["references"]
    for ref in refs:
        url = ref["uri"] + "#" + ref["generation"]
        with subprocess.Popen(["gcloud","storage","cat",url],stdout=subprocess.PIPE) as src:
            assert hashlib.file_digest(src.stdout,"sha256").hexdigest() == ref["sha256"] and src.wait() == 0
    runtime = read("RUNTIME")
    for name, expected in runtime["files"].items():
        assert digest(RUNTIME/name)==expected
    assert subprocess.check_output([RUNTIME/"bin/omicsmatic-ciriquant","--version"],stderr=subprocess.STDOUT,text=True).strip()=="CIRIquant 1.1.3"
    assert read("RESTORE")["status"] == "PASS" and read("DIAGNOSTICS")["status"] == "PASS"
    assert read("COMPARISON")["jar_sha256"] == keep["jar_sha256"]
    active_readers()
    assert state() == (names,before), "Staging changed during verification"
    inventory = STORE / ("retired-staging-" + published[:12] + ".json")
    save(inventory, before)
    free = shutil.disk_usage(STAGE).free
    for name in sorted(names):
        target = STAGE / name
        if target.is_symlink() or not target.is_dir():
            target.unlink()
        else:
            shutil.rmtree(target)
    STAGE.rmdir()
    after = shutil.disk_usage("/tmp").free
    assert not STAGE.exists() and archive.is_file() and (RUNTIME / "bin/omicsmatic-ciriquant").is_file()
    receipt = STORE / "ORIGINAL-CLEANUP.json"
    save(receipt, dict(status="PASS", published_commit=published, removed_stage=str(STAGE), removed_top_level=sorted(names),
        entries=len(before), logical_file_bytes=sum(v[1] for v in before.values() if stat.S_ISREG(v[0])),
        allocated_bytes=sum({(v[5],v[6]):v[3]*512 for v in before.values()}.values()), free_before=free,free_after=after,measured_delta=after-free,
        runtime="$HOME/.local/opt/omicsmatic/ciri/1.1.3", private_retention=keep["private_archive"], archived_members=len(members),
        inventory_sha256=digest(inventory),private_inventory=inventory.name,
        verified_reference_generations=[r["uri"]+"#"+r["generation"] for r in refs]))
    print(receipt, after-free)


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("--published",required=True);main(cli.parse_args().published)
