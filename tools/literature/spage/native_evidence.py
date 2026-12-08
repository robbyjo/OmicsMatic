"""Retain public-mouse fit outputs privately and retire this feature's verified scratch space."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import tarfile

ROOT = Path("/tmp/omicsmatic-spage-native-20261208")
BASE = Path.home() / ".local/share/omicsmatic/spage/native-v1"
ARCHIVE = BASE / "mouse-predictions.tar.gz"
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
    comparisons = sorted((ROOT/"corrected").glob("*/comparison.json"))
    assert len(comparisons) == 8
    rows = [json.loads(p.read_bytes()) for p in comparisons]
    assert len({r["case"] for r in rows}) == 8 and len({r["jar_sha256"] for r in rows}) == 1
    assert all(r["status"] == "PASS" for r in rows)
    summary = {"status": "PASS", "dataset": "Authors' mouse osmFISH and Allen SSp RNA benchmark",
               "cases": rows, "predictions_compared_across_cases": sum(r["predictions_compared"] for r in rows),
               "max_absolute_difference": max(r["max_absolute_difference"] for r in rows),
               "max_absolute_rho_difference": max(r.get("max_absolute_rho_difference", 0) for r in rows)}
    sensitivity = [json.loads(p.read_bytes()) for p in sorted((ROOT/"verified").glob("*/comparison.json"))]
    assert len(sensitivity) == 8
    summary["full_svd_sensitivity"] = sensitivity
    summary["sensitivity_note"] = "The initial JAR used full PCA for every shape. Both full-size 15-vector profiles differed from the historical randomized solver; the corrected defaults above use the original solver policy."
    save(ROOT/"NATIVE-COMPARISON.json", summary)
    paths = [ROOT/"native_compare.py", ROOT/"NATIVE-COMPARISON.json"]
    for subdir in ["verified", "corrected"]:
        paths.extend(p for p in sorted((ROOT/subdir).rglob("*")) if p.is_file() and p.suffix != ".log")
    index = {str(p.relative_to(ROOT)): {"bytes": p.stat().st_size, "sha256": sha(p)} for p in paths}
    with tarfile.open(ARCHIVE, "x:gz") as tar:
        for p in paths:
            tar.add(p, arcname=str(p.relative_to(ROOT)), recursive=False)
    assert members() == index
    save(INDEX, index)
    save(RETENTION, {"status": "PASS", "private_archive": str(ARCHIVE), "archive_bytes": ARCHIVE.stat().st_size,
                     "archive_sha256": sha(ARCHIVE), "private_member_index": str(INDEX), "index_sha256": sha(INDEX),
                     "member_count": len(index), "full_readback": True, "summary_sha256": sha(ROOT/"NATIVE-COMPARISON.json"),
                     "restore": "Verify the archive SHA-256 and each member against members.json. Extract into a private directory. Restore the source inputs using ORIGINAL-REFERENCES.json and original_inputs.py; replay with native_compare.py."})
    verify()
    print(summary["predictions_compared_across_cases"], summary["max_absolute_difference"], len(index))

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
    assert sha(ROOT/"NATIVE-COMPARISON.json") == retained["summary_sha256"]
    summary = json.loads((ROOT/"NATIVE-COMPARISON.json").read_bytes())
    expected = {"native_compare.py", "native_evidence.py", "omicsmatic-final.jar", "omicsmatic-corrected.jar",
                "results", "verified", "corrected", "NATIVE-COMPARISON.json"}
    assert {p.name for p in ROOT.iterdir()} == expected
    assert sha(ROOT/"omicsmatic-corrected.jar") == summary["cases"][0]["jar_sha256"]
    assert sha(ROOT/"omicsmatic-final.jar") == summary["full_svd_sensitivity"][0]["jar_sha256"]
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
