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

ROOT = Path("/tmp/omicsmatic-tissue-native-20261208")
BASE = Path.home() / ".local/share/omicsmatic/tissue/native-v1"
ARCHIVE = BASE / "mouse-calibration.tar.gz"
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
    rows = {p.parent.name: json.loads(p.read_bytes())
            for p in sorted((ROOT / "qualified").glob("*/comparison.json"))}
    profiles = ["p009-full", "p009-small", "p009-uniform", "release-full", "release-small",
                "release-weighted-graph"]
    mi = ["p009-full-mi", "release-full-mi"]
    assert set(rows) == set(profiles + mi + ["crossfit"])
    jars = {r["jar_sha256"] for r in rows.values()}
    assert jars == {sha(ROOT / "omicsmatic-qualified.jar")}
    assert all(r["status"] == "PASS" for r in rows.values())
    intervals = [v for p in profiles for v in rows[p]["numeric"].values()]
    panel_mi = [v for p in mi for v in rows[p]["profiles"].values()]
    exp = {p: rows[p]["graph"] for p in profiles if rows[p].get("graph")}
    assert len(exp) == 5 and all(g["extra_edges"] == g["missing_edges"] == 0 for g in exp.values())
    initial = {p.parent.name: json.loads(p.read_bytes())
               for p in sorted((ROOT / "pilot").glob("*/comparison.json"))}
    assert len(initial) == 4 and sum(r["status"] == "DISCREPANCY" for r in initial.values()) == 2
    assert all(r["graph"] == {"source_edges": 5062, "extra_edges": 3, "missing_edges": 3}
               for r in initial.values() if r["status"] == "DISCREPANCY")
    summary = {
        "status": "PASS", "jar_sha256": jars.pop(),
        "dataset": "Published mouse osmFISH spatial measurements and Allen cortex RNA reference",
        "interval_profiles": profiles, "compared_fields": ["groups", "scores", "residuals", "variability", "lower", "upper"],
        "interval_profile_values": sum(v["values"] for v in intervals),
        "interval_profile_max_abs": max(v["maximum_absolute_difference"] for v in intervals),
        "multiple_imputation_values": sum(v["values"] for v in panel_mi),
        "multiple_imputation_max_abs": max(v["max_abs"] for v in panel_mi),
        "crossfit": rows["crossfit"]["comparison"], "native_graphs": exp,
        "qualified": rows, "initial_graph_sensitivity": initial,
        "initial_finding": "The initial index substituted three of 5,062 directed edges at distance ties. The supplied source graphs reproduced the interval fits. The final implementation matches all directed edges in both panel sizes."
    }
    save(ROOT / "NATIVE-COMPARISON.json", summary)
    paths = [ROOT / "native_compare.py", ROOT / "native_workflows.py", ROOT / "NATIVE-COMPARISON.json"]
    for subdir in ["crossfit-initial", "pilot", "kdtree", "release-kdtree", "qualified"]:
        paths.extend(p for p in sorted((ROOT / subdir).rglob("*")) if p.is_file() and p.suffix != ".log")
    index = {str(p.relative_to(ROOT)): {"bytes": p.stat().st_size, "sha256": sha(p)} for p in paths}
    with tarfile.open(ARCHIVE, "x:gz") as tar:
        for p in paths:
            tar.add(p, arcname=str(p.relative_to(ROOT)), recursive=False)
    assert members() == index
    save(INDEX, index)
    save(RETENTION, {"status": "PASS", "private_archive": str(ARCHIVE), "archive_bytes": ARCHIVE.stat().st_size,
                     "archive_sha256": sha(ARCHIVE), "private_member_index": str(INDEX), "index_sha256": sha(INDEX),
                     "member_count": len(index), "full_readback": True, "summary_sha256": sha(ROOT/"NATIVE-COMPARISON.json"),
                     "restore": "Verify the archive SHA-256 and each member against members.json. Extract into a private directory. Restore the source inputs using ORIGINAL-REFERENCES.json and original_inputs.py; restore the pre-MI RNG states using ORIGINAL.md. Replay with native_compare.py and native_workflows.py."})
    verify()
    print(summary["interval_profile_values"], summary["interval_profile_max_abs"], summary["crossfit"], summary["multiple_imputation_max_abs"], len(index))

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
    expected = {"native_compare.py", "native_workflows.py", "native_evidence.py", "NATIVE-COMPARISON.json",
                "omicsmatic-final.jar", "omicsmatic-qualified.jar", "omicsmatic-kdtree.jar", "omicsmatic-pilot.jar",
                "crossfit-initial", "crossfit-initial.log", "pilot", "qualified", "release-kdtree", "kdtree"}
    assert {p.name for p in ROOT.iterdir()} == expected
    assert sha(ROOT/"omicsmatic-qualified.jar") == summary["jar_sha256"]
    assert sha(ROOT/"omicsmatic-pilot.jar") == summary["initial_graph_sensitivity"]["p009-native"]["jar_sha256"]
    for relative, entry in json.loads(INDEX.read_bytes()).items():
        path = ROOT / relative
        assert path.stat().st_size == entry["bytes"] and sha(path) == entry["sha256"]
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
