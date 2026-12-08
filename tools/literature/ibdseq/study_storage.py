"""Keep scientific outputs privately and retire only the unchanged P078 validation stage."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tarfile

STAGE = Path("/tmp/omicsmatic-ibdseq-study-20261208")
STORE = Path.home() / ".local/share/omicsmatic/ibdseq/study-v1"
ARCHIVE = STORE / "P078-IBDseq-study.tar.gz"
PANEL = ("hazelton-gt", "hazelton-gp99", "negative-diploid", "eur-merged", "eur-transversions")

def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()

def save(path, data):
    with path.open("x") as output:
        json.dump(data, output, indent=2, sort_keys=True)
        output.write("\n")

def snapshot():
    assert STAGE.is_dir() and STAGE.resolve() == STAGE and STAGE.parent == Path("/tmp")
    out = {}
    for p in [STAGE, *STAGE.rglob("*")]:
        st = p.lstat()
        assert st.st_uid == os.getuid() and not p.is_symlink() and not p.is_mount()
        assert p.is_dir() or p.is_file()
        if p.is_file():
            out[str(p.relative_to(STAGE))] = [st.st_size, st.st_mtime_ns]
    return out

def reference_check():
    import importlib.util
    spec = importlib.util.spec_from_file_location("gcs_readback", STAGE / "gcs_pin.py")
    api = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(api)
    receipt = json.loads((STAGE / "publication/STUDY-REFERENCES.json").read_bytes())
    assert len(receipt["objects"]) == 3
    for r in receipt["objects"]:
        assert r["complete_generation_readback"]
        again = api.pin(api.session(), STAGE, r["uri"], r["local"], r["source"], r["attribution"], r["generation"])
        assert again == r

def selected():
    files = snapshot()
    reports = {f"publication/STUDY-{name}.json" for name in ("AUTHOR-CODE", "FIGURES", "COMPARISON", "REFERENCES")}
    for name in reports:
        assert json.loads((STAGE / name).read_bytes())["status"] == "PASS"
    keep = reports | {"publication/STUDY-FIGURES.tsv","source-panels.json","reference-source.json","merged-source.json"}
    duplicates = {}
    disposable = {"gcs_pin.py","eur.ids","positions.tsv","fig28.png","fig29.png","eur-fetch.log",
                  "reference-retain.log","author-code.log","pdf-tools-install.log","STUDY-FIGURE-STATISTICS.tsv"}
    external = {"phase3.panel","eur-matched.vcf.gz","eur-matched.vcf.gz.tbi"}
    for name in PANEL:
        keep.add(name + ".vcf")
        keep.add("direct/" + name + ".log")
        disposable.update(("direct/" + name + ".stdout","packaged/" + name + ".stdout"))
        for ext in ("ibd","hbd","r2.filtered"):
            src = "direct/" + name + "." + ext
            dest = "packaged/" + name + "/segments." + ext
            keep.add(src)
            if sha(STAGE / dest) == sha(STAGE / src):
                duplicates[dest] = src
            else:
                keep.add(dest)
        keep.add("packaged/" + name + "/manifest.yaml")
        disposable.update({"packaged/" + name + "/" + f for f in ("analysis-status.json","segments.log","caller.log","WARNINGS.md")})
    for tag in ("all","transversions"):
        dest = "packaged-prep/" + tag + "/"
        keep.update(dest + f for f in ("panel-summary.tsv","manifest.yaml"))
        disposable.update((dest + "analysis-status.json", "packaged-prep/" + tag + ".stdout"))
        # The native VCF's additional metadata is scientifically relevant for exact replay.
        keep.add(dest + "panel.vcf")
    assert keep.issubset(files)
    unexplained = [k for k in files if k not in keep | set(duplicates) | disposable | external
                   and not k.startswith("pdf-tools/") and not ("/" not in k and k.startswith("study_") and k.endswith(".py"))]
    assert not unexplained, unexplained
    return sorted(keep), duplicates

def verify():
    index = json.loads((STORE / "members.json").read_bytes())
    seen = set()
    with tarfile.open(ARCHIVE, "r|gz") as archive:
        for member in archive:
            assert member.isfile() and member.name not in seen
            size, checksum = index[member.name]
            assert member.size == size
            assert hashlib.file_digest(archive.extractfile(member), "sha256").hexdigest() == checksum
            seen.add(member.name)
    assert seen == set(index)
    return index

def retain():
    os.umask(0o077)
    STORE.mkdir(parents=True, exist_ok=True, mode=0o700)
    assert not ARCHIVE.exists()
    reference_check()
    keep, duplicates = selected()
    members = {k:[(STAGE / k).stat().st_size,sha(STAGE / k)] for k in keep}
    with tarfile.open(ARCHIVE, "x:gz", compresslevel=1) as archive:
        for k in keep:
            archive.add(STAGE / k, arcname=k, recursive=False)
    save(STORE / "members.json", members)
    save(STORE / "identical-files.json", duplicates)
    assert verify() == members
    report = dict(status="PASS", private_host_directory="~/.local/share/omicsmatic/ibdseq/study-v1/",
                  archive=ARCHIVE.name, archive_bytes=ARCHIVE.stat().st_size, archive_sha256=sha(ARCHIVE),
                  members=len(members), member_bytes=sum(v[0] for v in members.values()),
                  member_inventory_sha256=sha(STORE / "members.json"), full_member_sha256_readback=True,
                  duplicate_inventory_sha256=sha(STORE / "identical-files.json"), byte_identical_aliases=len(duplicates),
                  restore="On the authorized host, verify the archive SHA-256, extract in a private new directory and check every entry of members.json. Copy the retained source of each alias in identical-files.json to its original destination if exact packaged files are needed. Restore reusable EUR references using STUDY-REFERENCES.json. Unmodified shared P078 inputs remain in the private IBIS vault, as documented in its STUDY-PRIVATE-RETENTION.json.")
    save(STORE / "STUDY-PRIVATE-RETENTION.json", report)
    shutil.copyfile(STAGE / "study_storage.py", STORE / "study_storage.py")
    save(STORE / "stage-snapshot.json", snapshot())

def clean(commit):
    assert len(commit) == 40 and set(commit) <= set("0123456789abcdef")
    assert STAGE != Path.cwd() and STAGE not in Path.cwd().parents
    reference_check()
    members = verify()
    retained = json.loads((STORE / "STUDY-PRIVATE-RETENTION.json").read_bytes())
    assert sha(ARCHIVE) == retained["archive_sha256"] and sha(STORE / "members.json") == retained["member_inventory_sha256"]
    assert sha(STORE / "identical-files.json") == retained["duplicate_inventory_sha256"]
    snap = snapshot()
    assert snap == json.loads((STORE / "stage-snapshot.json").read_bytes())
    for proc in Path("/proc").glob("[0-9]*"):
        if proc.name == str(os.getpid()):
            continue
        try:
            links = [proc / "cwd", proc / "exe", *list((proc / "fd").iterdir())]
        except (PermissionError, FileNotFoundError):
            continue
        for link in links:
            try:
                value = os.readlink(link)
            except OSError:
                continue
            assert value != str(STAGE) and not value.startswith(str(STAGE) + "/"), proc.name
    allocated = 512 * sum(p.lstat().st_blocks for p in [STAGE,*STAGE.rglob("*")])
    free_before = shutil.disk_usage(STAGE.parent).free
    shutil.rmtree(STAGE)
    free_after = shutil.disk_usage(STAGE.parent).free
    assert not STAGE.exists() and sha(ARCHIVE) == retained["archive_sha256"]
    save(STORE / "STUDY-CLEANUP.json", dict(status="PASS", publication_commit=commit,
         removed_path=str(STAGE), files=len(snap), logical_file_bytes=sum(v[0] for v in snap.values()),
         allocated_bytes=allocated, free_before=free_before, free_after=free_after, measured_free_space_change=free_after-free_before,
         preserved_scientific_members=len(members), verified_reference_generations=3, checked_for_open_handles=True,
         recovery="STUDY-PRIVATE-RETENTION.json and STUDY-REFERENCES.json"))

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["retain","verify","clean"])
    p.add_argument("--commit")
    a = p.parse_args()
    if a.mode == "clean":
        clean(a.commit)
    elif a.mode == "retain":
        retain()
    else:
        verify()
