"""Retain measured human IBDseq comparisons and retire verified temporary files."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import tarfile

ROOT = Path("/tmp/omicsmatic-ibdseq-native-20261208")
BASE = Path.home() / ".local/share/omicsmatic/ibdseq/native-v1"
ARCHIVE = BASE / "human-ibdseq-pedigree-scores.tar.gz"
INDEX = BASE / "members.json"
RETENTION = BASE / "retention.json"


def digest(stream):
    h = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1 << 20), b""):
        h.update(chunk)
    return h.hexdigest()


def sha(path):
    with path.open("rb") as f:
        return digest(f)


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


def members():
    data = {}
    with tarfile.open(ARCHIVE, "r|gz") as tar:
        for entry in tar:
            assert entry.isfile() and not Path(entry.name).is_absolute() and ".." not in Path(entry.name).parts
            assert entry.name not in data
            with tar.extractfile(entry) as f:
                data[entry.name] = {"bytes": entry.size, "sha256": digest(f)}
    return data


def verify():
    saved = json.loads(RETENTION.read_bytes())
    index = json.loads(INDEX.read_bytes())
    assert sha(ARCHIVE) == saved["archive_sha256"] and sha(INDEX) == saved["index_sha256"]
    assert index == members() and len(index) == saved["member_count"]
    return saved


def retain():
    BASE.mkdir(parents=True, exist_ok=True, mode=0o700)
    assert BASE.resolve() == BASE and not any(p.exists() for p in (ARCHIVE, INDEX, RETENTION))
    result = ROOT / "measured/comparison.json"
    report = json.loads(result.read_bytes())
    assert report["status"] == "PASS" and report["prespecified_pairs"] == 111
    assert report["jar_sha256"] == sha(ROOT / "omicsmatic-0.4.1.jar") and len(report["profiles"]) == 5
    assert all(p["compared_marker_scores"] > 0 for p in report["profiles"].values())
    assert report["inputs"]["pairs"] == sha(ROOT / "measured/pairs.tsv")
    paths = [ROOT / n for n in ("native_compare.py", "IbdseqScoreOracle.java", "native_evidence.py")]
    paths.extend(p for p in sorted((ROOT / "measured").rglob("*")) if p.is_file())
    index={str(p.relative_to(ROOT)): {"bytes":p.stat().st_size,"sha256":sha(p)} for p in paths}
    with tarfile.open(ARCHIVE,"x:gz") as tar:
        for p in paths: tar.add(p,arcname=str(p.relative_to(ROOT)),recursive=False)
    assert members()==index
    save(INDEX,index)
    save(RETENTION,{"status":"PASS","private_archive":str(ARCHIVE),"archive_bytes":ARCHIVE.stat().st_size,
        "archive_sha256":sha(ARCHIVE),"private_member_index":str(INDEX),"index_sha256":sha(INDEX),
        "member_count":len(index),"full_readback":True,"summary_sha256":sha(result),
        "restore":"Verify the archive and index digests before extraction. Restore the measured public panel and pedigree using REVIEW-REFERENCES.json and the review archive. Check their hashes against measured/inputs.json. Run native_compare.py with the pinned r1206 JAR and the validated OmicsMatic build."})
    verify()
    print("Full readback", len(index), "members;", len(report["profiles"]), "scoring profiles")

def idle():
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.name == str(os.getpid()) or proc.stat().st_uid != os.getuid():
                continue
            seen = [(proc/"cmdline").read_bytes().decode(errors="replace")]
            for path in [proc/"cwd", *(proc/"fd").iterdir()]:
                try:
                    seen.append(os.readlink(path))
                except FileNotFoundError:
                    pass
            assert not any(str(ROOT) in value for value in seen), "Scratch still in use by " + proc.name
        except (PermissionError, FileNotFoundError, ProcessLookupError):
            continue


def cleanup(publication):
    assert len(publication) == 40 and all(c in "0123456789abcdef" for c in publication)
    assert ROOT.resolve() == ROOT and ROOT.stat().st_uid == os.getuid() and not ROOT.is_mount()
    assert shutil.rmtree.avoids_symlink_attacks
    retained = verify()
    result = ROOT / "measured/comparison.json"
    assert sha(result) == retained["summary_sha256"]
    summary = json.loads(result.read_bytes())
    expected = {"measured", "native_compare.py", "IbdseqScoreOracle.java", "native_evidence.py",
                "omicsmatic-0.4.1.jar", "transport"}
    assert {p.name for p in ROOT.iterdir()} == expected
    transport = ROOT / "transport"
    assert {p.name for p in transport.iterdir()} == {"transfer.py", "base.json.z", "delta.zip", "target.sha256"}
    assert (transport / "target.sha256").read_text().strip() == summary["jar_sha256"]
    assert sha(ROOT / "omicsmatic-0.4.1.jar") == summary["jar_sha256"]
    index = json.loads(INDEX.read_bytes())
    for path in ROOT.joinpath("measured").rglob("*"):
        if path.is_file():
            assert sha(path) == index[str(path.relative_to(ROOT))]["sha256"]
    assert not (BASE/"cleanup.json").exists()
    logical = allocated = files = 0
    for path in ROOT.rglob("*"):
        st = path.lstat()
        assert path.resolve().is_relative_to(ROOT) and st.st_uid == os.getuid() and st.st_dev == ROOT.stat().st_dev
        assert stat.S_ISDIR(st.st_mode) or stat.S_ISREG(st.st_mode)
        allocated += st.st_blocks * 512
        if path.is_file():
            logical += st.st_size
            files += 1
    idle()
    before = shutil.disk_usage(ROOT).free
    shutil.rmtree(ROOT)
    after = shutil.disk_usage(ROOT.parent).free
    assert not ROOT.exists()
    save(BASE/"cleanup.json", {"status": "PASS", "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
         "publication": publication, "removed_root": str(ROOT), "top_level": sorted(expected), "regular_files": files,
         "logical_bytes": logical, "allocated_bytes": allocated, "free_before": before, "free_after": after,
         "free_change": after-before, "active_consumers": 0, "private_archive": str(ARCHIVE),
         "archive_sha256": retained["archive_sha256"], "verified_members": retained["member_count"],
         "recovery": retained["restore"]})
    print(files, "files;", after-before, "bytes recovered")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["retain", "cleanup"])
    parser.add_argument("--publication", help="Previously verified GitHub main commit")
    args = parser.parse_args()
    os.umask(0o077)
    if args.action == "retain":
        retain()
    else:
        cleanup(args.publication)
