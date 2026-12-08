"""Retain human PBMC ligand-activity and expression outputs privately and retire this feature's verified scratch space."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import tarfile

ROOT = Path("/tmp/omicsmatic-nichenet-native-20261208")
BASE = Path.home() / ".local/share/omicsmatic/nichenet/native-v1"
ARCHIVE = BASE / "pbmc-activities.tar.gz"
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
    benchmark = ROOT/"benchmark"
    expression = ROOT/"expression-final"
    scored = sorted(benchmark.glob("*/parity.json"))
    candidate = sorted(benchmark.glob("*/candidate-check.json"))
    assert len(scored)==4 and len(candidate)==2
    source = expression/"expression-check.json"
    # The pilot verifier reached every numeric check, then failed serializing its hash on Python 3.10.
    # Require identical observed results from the complete rerun before treating pilot files as disposable.
    repeated = [p for p in expression.glob("*/*") if p.name in {"expressed.txt","detection.tsv"}]
    assert len(repeated)==8 and all(sha(p)==sha(ROOT/"expression"/p.relative_to(expression)) for p in repeated)
    checks = [*scored,*candidate,source]
    results = [json.loads(path.read_bytes()) for path in checks]
    hashes = {r["jar_sha256"] for r in results}
    assert all(r["status"]=="PASS" for r in results) and len(hashes)==1
    summary = {"status":"PASS","jar_sha256":hashes.pop(),
               "dataset":"Healthy human peripheral blood (PBMC3k), measured B-cell, monocyte and T-cell populations",
               "expression":results[-1],
               "candidate_checks":{p.parent.name:json.loads(p.read_bytes()) for p in candidate},
               "native_vs_original":{p.parent.name:json.loads(p.read_bytes()) for p in scored}}
    save(ROOT/"NATIVE-COMPARISON.json",summary)
    paths=[ROOT/"NATIVE-COMPARISON.json",ROOT/"native_compare.py",source]
    paths += sorted(p for p in benchmark.rglob("*") if p.is_file())
    paths += sorted(p for p in expression.glob("*/*") if p.is_file())
    index = {str(p.relative_to(ROOT)): {"bytes":p.stat().st_size,"sha256":sha(p)} for p in paths}
    with tarfile.open(ARCHIVE,"x:gz") as tar:
        for p in paths:
            tar.add(p,arcname=str(p.relative_to(ROOT)),recursive=False)
    assert members()==index
    save(INDEX,index)
    save(RETENTION,{"status":"PASS","private_archive":str(ARCHIVE),"archive_bytes":ARCHIVE.stat().st_size,
        "archive_sha256":sha(ARCHIVE),"private_member_index":str(INDEX),"index_sha256":sha(INDEX),
        "member_count":len(index),"full_readback":True,"summary_sha256":sha(ROOT/"NATIVE-COMPARISON.json"),
        "restore":"Verify SHA-256 of the archive, check each member against members.json, and extract to a private directory. Rebuild the measured expression and candidate inputs from ORIGINAL-REFERENCES.json and the original input scripts. Run native_compare.py with the recorded JAR and upstream result tables."})
    verify()
    print("Verified",len(index),"members; expression checks",len(results[-1]["checks"]))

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
    expected = {"native_compare.py", "native_evidence.py", "omicsmatic-0.4.1.jar",
                "benchmark", "expression", "expression-final", "benchmark.log", "expression.log", "expression-final.log", "NATIVE-COMPARISON.json"}
    assert {p.name for p in ROOT.iterdir()} == expected
    assert sha(ROOT/"omicsmatic-0.4.1.jar") == summary["jar_sha256"]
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
