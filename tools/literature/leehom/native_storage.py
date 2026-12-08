"""Retain leeHom study products privately and retire the isolated, published validation stage."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import tarfile

ROOT = Path("/tmp/omicsmatic-leehom-native-20261208")
BASE = Path.home()/".local/share/omicsmatic/leehom/native-v1"
ARCHIVE = BASE/"residual-study-pilots.tar.gz"
INDEX = BASE/"members.json"
RECEIPT = BASE/"retention.json"
SCRIPTS = ("native_compare.py", "native_study_compare.py", "native_storage.py")
CASES = ("altai-p025", "altai-p071", "altai-multi", "default", "prior", "single", "single-default", "key", "phred64")
STUDIES = ("P025", "P071")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def save(path, data):
    with path.open("x", encoding="utf-8") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


def archive_members():
    members = {}
    with tarfile.open(ARCHIVE, "r|gz") as archive:
        for item in archive:
            name = Path(item.name)
            assert item.isfile() and not name.is_absolute() and ".." not in name.parts and item.name not in members
            with archive.extractfile(item) as stream:
                members[item.name] = {"sha256": hashlib.file_digest(stream, "sha256").hexdigest(), "bytes": item.size}
    return members


def retain():
    BASE.mkdir(parents=True, exist_ok=True, mode=0o700)
    assert BASE.resolve() == BASE and BASE.stat().st_uid == os.getuid()
    jar_sha = sha(ROOT/"final-transport/verified.jar")
    final = ROOT/"final-cases"
    benchmarks = {}
    retained = [ROOT/name for name in SCRIPTS]
    for name in CASES:
        stage = "bench-"+name
        report = final/stage/"comparison.json"
        obs = json.loads(report.read_bytes())
        assert obs["status"] == "PASS" and obs["case"] == name and obs["jar_sha256"] == jar_sha
        earlier = ROOT/("bench-prior-verified" if name=="prior" else stage)/"comparison.json"
        if name!="altai-multi":
            old = json.loads(earlier.read_bytes())
            assert old["native_counts"]==obs["native_counts"] and old["outputs"]==obs["outputs"]
        benchmarks[name] = obs
        retained.append(report)
    studies = {}
    for paper in STUDIES:
        stage = final/("study-"+paper)
        report = json.loads((stage/"comparison.json").read_bytes())
        assert report["paper"] == paper and report["status"] == "PASS" and report["jar_sha256"] == jar_sha
        old = json.loads((ROOT/stage.name/"comparison.json").read_bytes())
        assert old["clusters"]==report["clusters"] and old["outputs"]==report["outputs"]
        studies[paper] = report
        retained.extend(p for p in sorted(stage.rglob("*")) if p.is_file())
    members = {}
    for path in retained:
        assert path.resolve() == path and path.is_file() and path.is_relative_to(ROOT)
        members[path.relative_to(ROOT).as_posix()] = {"sha256": sha(path), "bytes": path.stat().st_size}
    with tarfile.open(ARCHIVE, "x:gz", compresslevel=5) as archive:
        for name in members:
            archive.add(ROOT/name, arcname=name, recursive=False)
    assert members == archive_members()
    save(INDEX, members)
    save(BASE/"comparison.json", {"status":"PASS", "jar_sha256":jar_sha, "benchmarks":benchmarks, "studies":studies})
    save(RECEIPT, {"status":"PASS","private_archive":str(ARCHIVE),"archive_sha256":sha(ARCHIVE),
        "archive_bytes":ARCHIVE.stat().st_size,"members":len(members),"member_index":str(INDEX),
        "index_sha256":sha(INDEX),"aggregate_report_sha256":sha(BASE/"comparison.json"),"full_member_readback":True,
        "restore":"On the authorized host verify archive SHA-256, then read and verify each member against members.json. The studies' primary inputs and original Altai benchmark references are in the study and original reference receipts. The per-case decoded hashes reproduce the benchmark qualification."})
    print("Retained", len(members), "members with full readback")


def idle():
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if int(proc.name) == os.getpid() or proc.stat().st_uid != os.getuid():
                continue
            used = [(proc/"cmdline").read_bytes().decode(errors="replace")]
            for item in [proc/"cwd", *(proc/"fd").iterdir()]:
                try:
                    used.append(os.readlink(item))
                except FileNotFoundError:
                    pass
            assert not any(str(ROOT) in value for value in used), "Active consumer "+proc.name
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue


def retire(publication):
    assert len(publication) == 40 and all(c in "0123456789abcdef" for c in publication)
    saved = json.loads(RECEIPT.read_bytes())
    index = json.loads(INDEX.read_bytes())
    assert saved["archive_sha256"] == sha(ARCHIVE) and saved["index_sha256"] == sha(INDEX)
    assert archive_members() == index and all(sha(ROOT/name) == row["sha256"] for name,row in index.items())
    expected = set(SCRIPTS) | {"transport", "final-transport", "final-cases", "numeric.jar", "dev-pairs.tsv", "__pycache__", "bench-prior-verified"}
    expected.update("bench-"+c for c in CASES if c!="altai-multi")
    expected.update("study-"+p for p in STUDIES)
    assert {p.name for p in ROOT.iterdir()} == expected
    assert {p.name for p in (ROOT/"__pycache__").iterdir()} == {"native_compare.cpython-312.pyc"}
    transport = ROOT/"transport"
    assert {p.name for p in transport.iterdir()} == {"delta.zip","verified.jar","base.json.z","target.sha256","transfer.py"}
    assert sha(transport/"verified.jar") == (transport/"target.sha256").read_text().strip()
    final = ROOT/"final-transport"
    assert {p.name for p in final.iterdir()} == {"delta.zip","verified.jar","target.sha256"}
    assert sha(final/"verified.jar") == (final/"target.sha256").read_text().strip()
    assert {p.name for p in (ROOT/"final-cases").iterdir()} == {"bench-"+c for c in CASES} | {"study-"+s for s in STUDIES}
    idle()
    files = size = allocated = 0
    for path in ROOT.rglob("*"):
        info = path.lstat()
        assert path.resolve() == path and path.is_relative_to(ROOT) and info.st_uid == os.getuid()
        assert info.st_dev == ROOT.stat().st_dev and (stat.S_ISDIR(info.st_mode) or stat.S_ISREG(info.st_mode))
        allocated += info.st_blocks*512
        if path.is_file():
            size += info.st_size
            files += 1
    assert not (BASE/"cleanup.json").exists()
    before = shutil.disk_usage(ROOT).free
    shutil.rmtree(ROOT)
    after = shutil.disk_usage(ROOT.parent).free
    assert not ROOT.exists()
    save(BASE/"cleanup.json", {"status":"PASS","publication":publication,"removed_root":str(ROOT),
        "top_level":sorted(expected),"regular_files":files,"logical_bytes":size,"allocated_bytes":allocated,
        "free_before":before,"free_after":after,"free_change":after-before,"active_consumers":0,
        "private_archive":str(ARCHIVE),"protected_members":len(index),"utc":datetime.datetime.now(datetime.timezone.utc).isoformat()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("retain","retire"))
    parser.add_argument("--publication")
    args = parser.parse_args()
    os.umask(0o077)
    if args.action == "retain":
        retain()
    else:
        retire(args.publication)
