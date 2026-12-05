"""Verify that the private upstream archive restores every released LAVA control input."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import tarfile
import tempfile

COMMIT = "6f993a3ca3a3708e6237bd2835449282ee65b901"
EXPECTED = "aaf5a0533e81ab09463ab8c8c53d97fa015139657939d3396913be2588196037"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def retain(prefix, work, archive):
    os.umask(0o077)
    records = json.loads((work / "ORIGINAL-INPUTS.json").read_text())
    if records["commit"] != COMMIT or sha(archive) != EXPECTED:
        raise ValueError("Unexpected tag or original LAVA archive")
    dest = prefix / "private-source" / f"LAVA-{COMMIT}.tar.gz"
    dest.parent.mkdir(mode=0o700, exist_ok=True)
    if not dest.exists():
        # The exclusive hard link publishes a complete file without replacing an existing archive.
        with tempfile.NamedTemporaryFile(dir=dest.parent) as staged:
            with archive.open("rb") as incoming:
                shutil.copyfileobj(incoming, staged)
            staged.flush()
            os.fsync(staged.fileno())
            if sha(Path(staged.name)) != EXPECTED:
                raise ValueError("Private archive staging checksum mismatch")
            try:
                os.link(staged.name, dest)
            except FileExistsError:
                pass
    if dest.is_symlink() or dest.stat().st_mode & 0o077 or sha(dest) != EXPECTED:
        raise ValueError("Private archive checksum, type or permissions changed")
    checked = []
    with tarfile.open(dest) as tar:
        for rec in records["files"]:
            member = tar.getmember(f"LAVA-{COMMIT}/" + rec["file"])
            with tar.extractfile(member) as data:
                digest = hashlib.file_digest(data, "sha256").hexdigest()
            if (member.size,digest) != (rec["bytes"],rec["sha256"]):
                raise ValueError(f"Private archive cannot restore {rec['file']}")
            checked.append(rec["file"])
    return {"tool":"LAVA", "tag":"v0.1.0", "commit":COMMIT,
            "private_archive":str(dest), "bytes":dest.stat().st_size, "sha256":EXPECTED,
            "mode":oct(dest.stat().st_mode & 0o777), "verified_members":checked,
            "input_manifest_sha256":sha(work/"ORIGINAL-INPUTS.json"),
            "upstream":f"https://codeload.github.com/josefin-werme/LAVA/tar.gz/{COMMIT}",
            "restore":f"mkdir -m 700 RESTORE && tar -xzf '{dest}' -C RESTORE",
            "access":"Retain the single private upstream archive beside the installed runtime because the package declares All rights reserved. Restore original control inputs here. No GCS or GitHub copy of the upstream payload or derived control rows."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("prefix","work","archive"):
        p.add_argument("--"+key, type=Path, required=True)
    a = p.parse_args()
    receipt = retain(a.prefix.expanduser().resolve(), a.work.resolve(), a.archive.resolve())
    (a.work / "PRIVATE-REFERENCE-RESTORE.json").write_text(json.dumps(receipt,indent=2) + "\n")
