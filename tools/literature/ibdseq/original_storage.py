"""Retain real IBD/HBD results privately and safely retire the completed original comparison stage."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import tarfile

from original_compare import ENGINE_SHA, PROFILES, REFERENCE, VCF_SHA, sha

ROOT = Path("/tmp/omicsmatic-ibdseq-original-20261208")
STORE = Path.home() / ".local/share/omicsmatic/ibdseq/r1206-ceu"
ARCHIVE = STORE / "measured-ceu-results.tar.gz"
INDEX = STORE / "members.json"
RETAIN = STORE / "retention.json"
COMP = "ORIGINAL-COMPARISON.json"


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2)
        f.write("\n")


def members():
    with tarfile.open(ARCHIVE, "r|gz") as tar:
        seen = {}
        for item in tar:
            assert item.isfile() and not Path(item.name).is_absolute() and ".." not in Path(item.name).parts
            assert item.name not in seen
            with tar.extractfile(item) as stream:
                seen[item.name] = hashlib.file_digest(stream, "sha256").hexdigest()
    return seen


def retain():
    STORE.mkdir(parents=True, exist_ok=True, mode=0o700)
    assert STORE.resolve(strict=True) == STORE and not any(p.exists() for p in (INDEX, ARCHIVE, RETAIN))
    verified = json.loads((ROOT / COMP).read_bytes())
    assert verified["status"] == "PASS" and set(verified["cases"]) == set(PROFILES)
    paths = [ROOT / n for n in [COMP, "original_compare.py", "original_storage.py", "samples.txt", "markers.txt"]]
    for who in ["direct", "package"]:
        for profile in PROFILES:
            base = ROOT / who / profile
            for ext in ["ibd", "hbd", "r2.filtered", "log"]:
                paths.append(base / ("segments." + ext))
            if who == "package":
                for extra in ["manifest.yaml", "analysis-status.json", "caller.log", "WARNINGS.md"]:
                    if (base / extra).is_file():
                        paths.append(base / extra)
    index = {str(p.relative_to(ROOT)): sha(p) for p in paths}
    with tarfile.open(ARCHIVE, "x:gz") as tar:
        for p in paths:
            tar.add(p, arcname=str(p.relative_to(ROOT)), recursive=False)
    assert members() == index
    save(INDEX, index)
    save(RETAIN, dict(status="PASS", members=len(index), private_archive=str(ARCHIVE), archive_bytes=ARCHIVE.stat().st_size,
                      archive_sha256=sha(ARCHIVE), member_index_sha256=sha(INDEX), full_readback=True,
                      comparison_sha256=sha(ROOT / COMP), reference_generation=REFERENCE,
                      restore="Verify archive and member index, and extract to a private directory. Restore the published CEU reference at the recorded generation and verify VCF_SHA. Recover the upstream JAR with ENGINE_SHA from the publisher and run original_compare.py."))
    print("Private archive verified", len(index), sha(ARCHIVE))


def idle():
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.name == str(os.getpid()) or proc.stat().st_uid != os.getuid():
                continue
            args = (proc / "cmdline").read_bytes().split(b"\0")
            if any(a.decode(errors="ignore").startswith(str(ROOT) + "/") for a in args):
                raise RuntimeError("A process still references the stage: " + proc.name)
            for fd in [proc / "cwd", proc / "exe", *(proc / "fd").glob("*")]:
                try:
                    v = os.readlink(fd)
                    assert v != str(ROOT) and not v.startswith(str(ROOT) + "/"), proc.name
                except OSError:
                    continue
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue


def inventory():
    assert ROOT.resolve(strict=True) == ROOT and ROOT.stat().st_uid == os.getuid() and not ROOT.is_mount()
    expected = {"direct", "package", "samples.txt", "markers.txt", COMP, "original_compare.py", "original_storage.py",
                "ibdseq.r1206.jar", "ibdseq-r1206.jar", "ceu.vcf.gz"}
    assert {p.name for p in ROOT.iterdir()} == expected
    result = {}
    for p in ROOT.rglob("*"):
        st = p.lstat()
        assert (stat.S_ISDIR(st.st_mode) or stat.S_ISREG(st.st_mode)) and st.st_uid == os.getuid()
        assert st.st_dev == ROOT.stat().st_dev
        result[str(p.relative_to(ROOT))] = (st.st_mode, st.st_size, st.st_mtime_ns, st.st_dev, st.st_ino, st.st_blocks)
    return result


def cleanup(published):
    assert len(published) == 40 and all(c in "0123456789abcdef" for c in published)
    idle()
    before = inventory()
    saved = json.loads(RETAIN.read_bytes())
    assert sha(INDEX) == saved["member_index_sha256"] and sha(ARCHIVE) == saved["archive_sha256"]
    assert members() == json.loads(INDEX.read_bytes()) and sha(ROOT / COMP) == saved["comparison_sha256"]
    assert sha(ROOT / "ibdseq.r1206.jar") == ENGINE_SHA and sha(ROOT / "ceu.vcf.gz") == VCF_SHA
    with subprocess.Popen(["gcloud", "storage", "cat", REFERENCE], stdout=subprocess.PIPE) as cloud:
        assert hashlib.file_digest(cloud.stdout, "sha256").hexdigest() == VCF_SHA and cloud.wait() == 0
    assert inventory() == before and shutil.rmtree.avoids_symlink_attacks
    idle()
    assert not (STORE / "cleanup.json").exists()
    free = shutil.disk_usage(ROOT).free
    shutil.rmtree(ROOT)
    after = shutil.disk_usage(ROOT.parent).free
    assert not ROOT.exists()
    save(STORE / "cleanup.json", dict(status="PASS", publication=published, removed_root=str(ROOT), entries=len(before),
        removed_top_level=sorted({Path(n).parts[0] for n in before}), free_before=free, free_after=after, free_change=after-free,
        logical_bytes=sum(x[1] for x in before.values() if stat.S_ISREG(x[0])),
        allocated_bytes=sum({(x[3], x[4]): x[5]*512 for x in before.values()}.values()),
        private_archive=str(ARCHIVE), private_archive_sha256=saved["archive_sha256"],
        member_count=saved["members"], reference=REFERENCE, restore=saved["restore"]))
    print("Removed original CEU comparison scratch. Free bytes changed by", after-free)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=["retain", "cleanup"])
    cli.add_argument("--published")
    args = cli.parse_args()
    os.umask(0o077)
    if args.action == "retain":
        retain()
    else:
        cleanup(args.published)
