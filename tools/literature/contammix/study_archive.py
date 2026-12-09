"""Archive private study inputs and outputs and re-read every recorded member."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import tarfile
import tempfile


def file_digest(path):
    with path.open("rb") as reader:
        return hashlib.file_digest(reader, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    a = parser.parse_args()
    stage = a.stage.resolve(strict=True)
    target = a.out
    target.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    if target.exists():
        raise FileExistsError("Archive already exists")
    selected = {stage / n for n in ["index-sources.json", "aliases.json", "authors.json", "p071-inputs.json",
                                    "p071-headers.json", "empirical-aggregate.json", "references-all.json"]}
    selected.update(stage.glob("empirical/*/MT.bam"))
    selected.update(stage.glob("empirical-p071/*/mt-count"))
    cases = sorted(stage.glob("empirical*/*/source.mn"))
    if len(cases) != 7:
        raise ValueError("Expected seven finished scientific controls")
    for counts in cases:
        d = counts.parent
        for name in ["source.mn", "remapped.bam", "consensus.fasta", "panel.fasta", "control.json",
                     "original-trace.tsv", "native-posterior/trace.tsv", "native-posterior/summary.tsv"]:
            selected.add(d / name)
        selected.update(q for q in (d / "native-posterior").iterdir() if q.is_file())
        selected.update(q for q in (d / "native-counts").iterdir() if q.is_file() and q.name != "counts.mn")
        if counts.read_bytes() != (d / "native-counts/counts.mn").read_bytes():
            raise ValueError("Cannot replace native counts with verified identical source counts")
        if (d / "rcrs.bam").is_file():
            selected.add(d / "rcrs.bam")
    original, = stage.glob("empirical/*/original-adapter-control")
    selected.update(q for q in original.rglob("*") if q.is_file())
    members = {}
    for path in sorted(selected):
        name = path.relative_to(stage).as_posix()
        if not path.is_file() or path.is_symlink() or path.resolve(strict=True) != stage / name:
            raise ValueError("Expected a regular private study file directly below its stage")
        members[name] = {"bytes": path.stat().st_size, "sha256": file_digest(path)}
    manifest = (json.dumps(members, indent=2) + "\n").encode()
    with tempfile.NamedTemporaryFile(dir=target.parent, delete=False, prefix=".pending-") as fh:
        tmp = Path(fh.name)
    try:
        with tarfile.open(tmp, "w:gz", compresslevel=5) as bundle:
            for name in members:
                bundle.add(stage / name, arcname=name, recursive=False)
            header = tarfile.TarInfo("MEMBERS.json")
            header.size, header.mode = len(manifest), 0o600
            bundle.addfile(header, io.BytesIO(manifest))
        with tarfile.open(tmp, "r:gz") as bundle:
            if set(bundle.getnames()) != set(members) | {"MEMBERS.json"}:
                raise ValueError("Private archive inventory mismatch")
            for entry in bundle:
                if not entry.isfile():
                    raise ValueError("Unexpected archive member type")
                with bundle.extractfile(entry) as payload:
                    if entry.name == "MEMBERS.json":
                        if payload.read() != manifest:
                            raise ValueError("Archived manifest mismatch")
                    elif (hashlib.file_digest(payload, "sha256").hexdigest() != members[entry.name]["sha256"]
                          or entry.size != members[entry.name]["bytes"]):
                        raise ValueError("Private archive readback failed")
        os.link(tmp, target)
    finally:
        tmp.unlink(missing_ok=True)
    # The shareable receipt contains totals, the archive digest and its general
    # recovery location. The membership digest is public. The manifest is private.
    receipt = {
        "archive": "~/.local/share/omicsmatic/contammix/study-v1/" + target.name,
        "archive_bytes": target.stat().st_size, "sha256": file_digest(target),
        "study_files": len(members), "member_manifest_sha256": hashlib.sha256(manifest).hexdigest(),
        "verification": "All original private member sizes and SHA-256 digests matched after opening the compressed archive. The complete original-adapter control is included. Exact native count bytes can be restored from the matching source.mn in each case.",
        "restore": "On the authorized Linux host, verify the archive SHA-256, create a mode-700 private directory, and extract the archive into it. MEMBERS.json contains the private input/output checksums."
    }
    a.receipt.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
