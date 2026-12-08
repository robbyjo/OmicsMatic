"""Fetch the tagged Srubnaya demo, verify Git blobs and archive the reusable inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

COMMIT = "73739bef65b3725315417e70ad8edf6aca21f7b3"
URL = "https://raw.githubusercontent.com/GuntherLab/READv2/" + COMMIT + "/"
GCS = "gs://fhs-data/joehanes/omicsmatic/references/readv2/" + COMMIT + "/"
BLOBS = {
    "Srubnaya.subset_bed.bed": (4604963, "7e98ff3ec640dbecbf0244b36dca8489dd5977b5"),
    "Srubnaya.subset_bed.bim": (39912254, "f3b7e3dcb4d3654468118dcc1705973d3fdb0f25"),
    "Srubnaya.subset_bed.fam": (338, "4ec4f293678dc62eb7bc6e9cf0b29c5c840e302b"),
}


def collect(directory):
    details = {}
    for name, (size, blob) in BLOBS.items():
        path = directory / name
        if not path.exists():
            with urllib.request.urlopen(URL + name, timeout=120) as response:
                data = response.read()
            assert len(data) == size
            with path.open("xb") as out:
                out.write(data)
        data = path.read_bytes()
        assert len(data) == size and hashlib.sha1(b"blob %d\0" % size + data).hexdigest() == blob
        digest = hashlib.sha256(data).hexdigest()
        uri = GCS + name
        put = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri],
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if put.returncode and b"412" not in put.stdout:
            raise RuntimeError(put.stdout.decode())
        stat = json.loads(subprocess.check_output(["gcloud", "storage", "objects", "describe", uri, "--format=json"]))
        generation = str(stat["generation"])
        assert int(stat["size"]) == size
        pinned = uri + "#" + generation
        with subprocess.Popen(["gcloud", "storage", "cat", pinned], stdout=subprocess.PIPE) as process:
            assert hashlib.file_digest(process.stdout, "sha256").hexdigest() == digest and process.wait() == 0
        details[name] = dict(source=URL + name, git_blob=blob, bytes=size, sha256=digest, generation=pinned)
    report = dict(status="PASS", source_commit=COMMIT, objects=details, full_readback=True,
                  restore="Run gcloud storage cp 'GENERATION_URI' . for each object and verify its SHA-256.")
    dest = directory.parent / "ORIGINAL-REFERENCE.json"
    dest.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    collect(parser.parse_args().directory.resolve(strict=True))
