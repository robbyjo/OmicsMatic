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
from original_profiles import RUNTIME
from original_references import digest, save

STAGE = Path("/tmp/omicsmatic-starfusion-original-20261208")
STORE = Path.home() / ".local/share/omicsmatic/star-fusion/original"
TOP = {
    "direct", "packaged", "diagnostics", "report-era", "restore-audit", "ctat-extracted",
    "range-status", "deb", "__pycache__", "inspect-modern-reporter-fail",
    "STAR-2.7.8a.tar.gz", "STAR-Fusion.v1.10.1.tar.gz", "GRCh37_gencode_v19_CTAT_lib_Mar012021.plug-n-play.tar.gz",
    "original_ctat.py", "original_profiles.py", "original_references.py", "original_compare.py",
    "original_runtime.py", "original_cleanup.py", "original_diagnostics.py", "original_retain.py",
    "ORIGINAL-COMPARISON.json", "ORIGINAL-DIAGNOSTICS.json", "ORIGINAL-RUNTIME.json", "ORIGINAL-REFERENCES.json",
    "ORIGINAL-RETENTION.json", "ORIGINAL-RESTORE.json", "direct.log", "direct-retry.log", "direct-extra.log",
    "direct-inspect.log", "direct-skbr3.log", "fi-direct.log", "ctat.log", "references.log", "restore.log",
    "report-era-private.log", "report-era-install.log", "python-deps.log", "bt474-missing-carp.log",
    "inspect-new-igv-compatibility.log", "inspect-restored.log", "packaged-inspect-rerun.log", "diagnostics.log",
    "package-group-0.log", "package-group-1.log", "package-group-2.log", "package-group-3.log", "science-close.log",
    "incomplete-private-science-links.tar.gz"
}


def state():
    assert STAGE.parent == Path("/tmp") and STAGE.resolve(strict=True) == STAGE and STAGE.lstat().st_uid == os.getuid()
    names = {p.name for p in STAGE.iterdir()}
    assert names.issubset(TOP), sorted(names - TOP)
    assert {"direct","packaged","ctat-extracted","ORIGINAL-COMPARISON.json","ORIGINAL-RETENTION.json"}.issubset(names)
    records = {}
    for base, dirs, files in os.walk(STAGE, followlinks=False):
        for name in sorted(dirs + files):
            p = Path(base) / name
            metadata = p.lstat()
            assert metadata.st_uid == os.getuid() and (stat.S_ISDIR(metadata.st_mode) or stat.S_ISREG(metadata.st_mode) or stat.S_ISLNK(metadata.st_mode)), p
            target = os.readlink(p) if p.is_symlink() else None
            records[str(p.relative_to(STAGE))] = (metadata.st_mode, metadata.st_size, metadata.st_mtime_ns, metadata.st_blocks, target)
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
    assert digest(RUNTIME / "STAR-Fusion") == runtime["entry_point_sha256"]
    assert digest(RUNTIME / "FusionInspector/FusionInspector") == runtime["fusioninspector_sha256"]
    assert digest(RUNTIME / "bin/STAR") == runtime["star_sha256"]
    assert subprocess.check_output([RUNTIME / "bin/star-fusion","--version"],text=True).strip() == "STAR-Fusion version: 1.10.1"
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
    assert not STAGE.exists() and archive.is_file() and (RUNTIME / "bin/star-fusion").is_file()
    receipt = STORE / "ORIGINAL-CLEANUP.json"
    save(receipt, dict(status="PASS", published_commit=published, removed_stage=str(STAGE), removed_top_level=sorted(names),
        entries=len(before), logical_file_bytes=sum(v[1] for v in before.values() if stat.S_ISREG(v[0])),
        allocated_bytes=sum(v[3]*512 for v in before.values()), free_before=free,free_after=after,measured_delta=after-free,
        runtime="$HOME/.local/opt/omicsmatic/star-fusion/1.10.1", private_retention=keep["private_archive"], archived_members=len(members),
        inventory_sha256=digest(inventory),private_inventory=inventory.name,
        verified_reference_generations=[r["uri"]+"#"+r["generation"] for r in refs]))
    print(receipt, after-free)


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("--published",required=True);main(cli.parse_args().published)
