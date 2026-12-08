"""Retain measured hapROH outputs and retire only the released and fully verified comparison stage."""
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

STORE = Path.home() / ".local/share/omicsmatic/haproh/0.70-levant"
ARCHIVE = STORE / "measured-roh-results.tar.gz"
INDEX = STORE / "members.json"
RECEIPT = STORE / "retention.json"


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


def retain():
    STORE.mkdir(parents=True, exist_ok=True, mode=0o700)
    assert STORE.resolve(strict=True) == STORE and STORE.stat().st_uid == os.getuid()
    assert not any(p.exists() for p in (ARCHIVE, INDEX, RECEIPT))
    assert json.loads((ROOT / "ORIGINAL-COMPARISON.json").read_bytes())["status"] == "PASS"
    selected = [ROOT / "ORIGINAL-COMPARISON.json", ROOT / "ORIGINAL-TARGET-REFERENCE.json"]
    selected.extend(ROOT / "packed" / f"chr{ch}.json" for ch in (20,22))
    for lane in ("direct", "package"):
        for case, (iid, chs, nref, seed, low) in CASES.items():
            run = ROOT / lane / case
            selected.append(run / (iid + "_roh_full.csv"))
            for ch in chs:
                folder = run / iid / f"chr{ch}"
                selected.extend(folder / name for name in ("roh.csv", "map.csv", "pos.csv", "hap.csv", "posterior0.csv"))
            if lane == "direct":
                selected.append(run.parent / (case + ".console"))
            else:
                selected.extend(run / name for name in ("caller.log", "manifest.yaml", "analysis-status.json"))
                if (run / "WARNINGS.md").is_file():
                    selected.append(run / "WARNINGS.md")
    for case in ("seeded","unseeded","vignette"):
        selected.extend(ROOT / "bridges" / case / name for name in ("panel.tsv.gz","parameters.json"))
    index = {str(p.relative_to(ROOT)): sha(p) for p in selected}
    with tarfile.open(ARCHIVE, "x:gz") as archive:
        for p in selected:
            archive.add(p, arcname=str(p.relative_to(ROOT)), recursive=False)
    assert archived_members() == index
    save(INDEX, index)
    save(RECEIPT, dict(status="PASS", private_archive=str(ARCHIVE), bytes=ARCHIVE.stat().st_size, members=len(index),
         archive_sha256=sha(ARCHIVE), index_sha256=sha(INDEX), full_readback=True,
         comparison_sha256=sha(ROOT / "ORIGINAL-COMPARISON.json"), reference_sha256=sha(ROOT / "ORIGINAL-TARGET-REFERENCE.json"),
         restore="Verify the private archive and member index before extracting privately. Restore each genotype file from ORIGINAL-TARGET-REFERENCE.json using the numbered GCS generation and SHA-256, restore packed chr20/chr22 from the recorded generations and the original 1000GP reference from the study archive. Rebuild the private runtime and rerun original_compare.py."))
    print("Verified", len(index), "scientific result files in", ARCHIVE)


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


def inventory():
    top = {"direct", "package", "packed", "targets", "bridges", "runtime", "call_original.py", "source-files.json",
           "original_compare.py", "original_storage.py", "original_reference.py", "original_bridge.py", "original_pack_reference.py",
           "ORIGINAL-TARGET-REFERENCE.json", "ORIGINAL-COMPARISON.json"}
    assert ROOT.is_dir() and ROOT.resolve(strict=True) == ROOT and not ROOT.is_mount() and ROOT.stat().st_uid == os.getuid()
    assert {p.name for p in ROOT.iterdir()} == top
    links = {"runtime/venv/lib64": "lib", "runtime/venv/bin/python3.12": "python3",
             "runtime/venv/bin/python": "python3", "runtime/venv/bin/python3": "/usr/bin/python3"}
    state = {}
    found = set()
    for p in ROOT.rglob("*"):
        rel = str(p.relative_to(ROOT))
        st = p.lstat()
        assert st.st_uid == os.getuid() and st.st_dev == ROOT.stat().st_dev
        if stat.S_ISLNK(st.st_mode):
            assert rel in links and os.readlink(p) == links[rel]
            found.add(rel)
        else:
            assert stat.S_ISREG(st.st_mode) or stat.S_ISDIR(st.st_mode)
        state[rel] = (st.st_mode, st.st_size, st.st_mtime_ns, st.st_dev, st.st_ino, st.st_blocks)
    assert found == set(links)
    return state


def cleanup(publication):
    assert len(publication) == 40 and all(c in "0123456789abcdef" for c in publication)
    idle()
    files = inventory()
    record = json.loads(RECEIPT.read_bytes())
    assert sha(ARCHIVE) == record["archive_sha256"] and sha(INDEX) == record["index_sha256"]
    index = json.loads(INDEX.read_bytes())
    assert archived_members() == index and all(sha(ROOT / p) == digest for p, digest in index.items())
    smoke = ROOT / "runtime/final-release-smoke"
    final_record = STORE / "final-release.json"
    if smoke.exists() or final_record.exists():
        final = json.loads(final_record.read_bytes())
        artifact = Path(final["archive"])
        assert artifact.parent == STORE and sha(artifact) == final["archive_sha256"]
        recovered = {}
        with tarfile.open(artifact, "r|gz") as archive:
            for member in archive:
                assert member.isfile() and member.name not in recovered
                with archive.extractfile(member) as src:
                    recovered[member.name] = hashlib.file_digest(src,"sha256").hexdigest()
        assert recovered == final["archive_members"] and all(sha(smoke/n) == h for n,h in recovered.items())
    assert sha(ROOT / "runtime/haproh-0.70.tar.gz") == "731b187de1e1c302d1fb606d9ce8f7cac495d9bfcd6a515fd34f175665622673"
    refs = json.loads((ROOT / "ORIGINAL-TARGET-REFERENCE.json").read_bytes())["objects"]
    refs = {str(ROOT / "targets" / name): value for name,value in refs.items()}
    for ch in (20,22):
        ref = ROOT / "packed" / f"chr{ch}.hdf5"
        refs[str(ref)] = json.loads(ref.with_suffix(".json").read_bytes())
    for name, v in refs.items():
        assert sha(Path(name)) == v["sha256"]
        with subprocess.Popen(["gcloud", "storage", "cat", v["generation"]], stdout=subprocess.PIPE) as cloud:
            assert hashlib.file_digest(cloud.stdout, "sha256").hexdigest() == v["sha256"] and cloud.wait() == 0
    assert files == inventory() and not (STORE / "cleanup.json").exists() and shutil.rmtree.avoids_symlink_attacks
    idle()
    free = shutil.disk_usage(ROOT).free
    shutil.rmtree(ROOT)
    after = shutil.disk_usage(ROOT.parent).free
    assert not ROOT.exists()
    save(STORE / "cleanup.json", dict(status="PASS", publication=publication, removed_stage=str(ROOT),
         removed_top_level=sorted({Path(p).parts[0] for p in files}), entries=len(files),
         logical_bytes=sum(st[1] for st in files.values() if stat.S_ISREG(st[0])),
         allocated_bytes=sum({(st[3],st[4]): st[5]*512 for st in files.values()}.values()),
         free_before=free, free_after=after, free_change=after-free,
         private_archive=record["private_archive"], private_archive_sha256=record["archive_sha256"], scientific_members=len(index), final_smoke_receipt=str(final_record) if final_record.exists() else None,
         references=[entry["generation"] for entry in refs.values()], restore=record["restore"]))
    print("hapROH Linux original lane recovered", after-free, "bytes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["retain","cleanup"])
    parser.add_argument("--published")
    args = parser.parse_args()
    os.umask(0o077)
    if args.action == "retain":
        retain()
    else:
        cleanup(args.published)
