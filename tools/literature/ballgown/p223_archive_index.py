"""Archive the verified public HISAT2 reference and verify a complete immutable GCS readback."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

DEST = "gs://fhs-data/joehanes/omicsmatic/references/ballgown/p223-grch38-v1/grch38_genome.tar.gz"


def archive(folder):
    raw = folder / "grch38_genome.tar.gz"
    source = json.loads((folder / "references.json").read_text())
    expected = source["index_sha256"]
    with raw.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != expected:
            raise ValueError("Local genome index differs from its qualified source")
    copy = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(raw), DEST],
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if copy.returncode and not any(msg in copy.stdout.lower() for msg in ("412", "precondition")):
        raise RuntimeError(copy.stdout[-1600:])
    obj = json.loads(subprocess.check_output(["gcloud", "storage", "objects", "describe", DEST, "--format=json"]))
    generation = str(obj["generation"])
    uri = DEST + "#" + generation
    sha = hashlib.sha256()
    length = 0
    with subprocess.Popen(["gcloud", "storage", "cat", uri], stdout=subprocess.PIPE) as read:
        while data := read.stdout.read(4 * 1024 * 1024):
            length += len(data)
            sha.update(data)
        if read.wait():
            raise RuntimeError("Incomplete GCS readback")
    if sha.hexdigest() != expected or length != int(obj["size"]) or length != source["index_bytes"]:
        raise ValueError("Immutable GCS readback does not match publisher-verified input")
    return dict(status="PASS", source=source, uri=DEST, generation=generation, bytes=length, sha256=expected,
                crc32c=obj.get("crc32c_hash", obj.get("crc32c")), complete_generation_readback=True,
                restore=f"gcloud storage cp '{uri}' grch38_genome.tar.gz")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = archive(args.directory.resolve())
    with args.out.open("x") as output:
        output.write(json.dumps(result, indent=2) + "\n")
