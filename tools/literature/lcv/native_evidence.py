"""Retain population-level GWAS fit outputs privately and retire this feature's verified scratch space."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import tarfile

ROOT = Path("/tmp/omicsmatic-lcv-native-20261208")
STORE = Path.home() / ".local/share/omicsmatic/lcv"

def select(revision):
    global BASE, ARCHIVE, INDEX, RETENTION, RESULT, JAR
    BASE = STORE / ("native-v1" if revision == "initial" else "native-v2")
    ARCHIVE = BASE / "population-gwas-comparisons.tar.gz"
    INDEX = BASE / "members.json"
    RETENTION = BASE / "retention.json"
    RESULT = "validated" if revision == "initial" else "validated-quoted"
    JAR = "omicsmatic-0.4.1.jar" if revision == "initial" else "omicsmatic-quoted.jar"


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
    summary_path = ROOT / RESULT / "NATIVE-COMPARISON.json"
    summary = json.loads(summary_path.read_bytes())
    assert summary["status"] == "PASS" and len(summary["profiles"]) == 6
    assert sha(ROOT / JAR) == summary["jar_sha256"]
    assert all(v["entries"] == 100 for v in summary["jackknife"].values())
    assert all(v["entries"] == 201 for v in summary["grid"].values())
    paths = [ROOT / "native_compare.py", ROOT / "native_moments.R", summary_path]
    paths.extend(sorted((ROOT / "direct-moments").glob("*.tsv")))
    for name, record in summary["profiles"].items():
        fit = ROOT / RESULT / "fits" / name
        assert sha(fit / "result.tsv") == record["native_result_sha256"]
        for filename in ["result.tsv", "jackknife.tsv", "posterior.tsv", "analysis-status.json", "manifest.yaml", "WARNINGS.md"]:
            p = fit / filename
            if filename != "WARNINGS.md" or p.exists():
                assert p.is_file()
                paths.append(p)
    index = {str(p.relative_to(ROOT)): {"bytes": p.stat().st_size, "sha256": sha(p)} for p in paths}
    with tarfile.open(ARCHIVE, "x:gz") as tar:
        for p in paths:
            tar.add(p, arcname=str(p.relative_to(ROOT)), recursive=False)
    assert members() == index
    save(INDEX, index)
    save(RETENTION, {"status": "PASS", "private_archive": str(ARCHIVE), "archive_bytes": ARCHIVE.stat().st_size,
                     "archive_sha256": sha(ARCHIVE), "private_member_index": str(INDEX), "index_sha256": sha(INDEX),
                     "member_count": len(index), "full_readback": True, "summary_sha256": sha(ROOT / RESULT / "NATIVE-COMPARISON.json"),
                     "restore": "Verify the archive SHA-256 and each member against members.json. Extract into a private directory. Recreate the aligned GWAS inputs and direct original fits using ORIGINAL.md and its source receipts. Run native_moments.R and native_compare.py with the qualified JAR."})
    verify()
    print(len(index), "archived files", ARCHIVE.stat().st_size, "bytes")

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
    records = {}
    for revision in ("initial", "quoted"):
        select(revision)
        retained = verify()
        assert sha(ROOT / RESULT / "NATIVE-COMPARISON.json") == retained["summary_sha256"]
        summary = json.loads((ROOT / RESULT / "NATIVE-COMPARISON.json").read_bytes())
        assert sha(ROOT / JAR) == summary["jar_sha256"]
        for relative, entry in json.loads(INDEX.read_bytes()).items():
            path = ROOT / relative
            assert path.stat().st_size == entry["bytes"] and sha(path) == entry["sha256"]
        records[revision] = {"archive": str(ARCHIVE), "sha256": retained["archive_sha256"],
                             "members": retained["member_count"]}
    expected = {"native_compare.py", "native_evidence.py", "native_moments.R", "omicsmatic-0.4.1.jar",
                "omicsmatic-quoted.jar", "direct-moments", "validated", "validated-quoted"}
    assert {p.name for p in ROOT.iterdir()} == expected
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
         "revision_archives": records, "recovery": retained["restore"]})
    print(files, "files;", after-before, "bytes recovered")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["retain", "cleanup"])
    parser.add_argument("--revision", choices=["initial","quoted"], default="quoted")
    parser.add_argument("--publication", help="Previously verified GitHub main commit")
    args = parser.parse_args()
    os.umask(0o077)
    if args.action == "retain":
        select(args.revision)
        retain()
    else:
        cleanup(args.publication)
