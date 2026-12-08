"""Fetch the tagged Levant Chalcolithic vignette, verify Git blobs and archive the reusable inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

COMMIT = "2bae0cafe34636f8ddd978c0478e509e04c13011"
URL = "https://raw.githubusercontent.com/hringbauer/hapROH/" + COMMIT + "/Notebooks/Vignettes/ExampleData/"
GCS = "gs://fhs-data/joehanes/omicsmatic/references/haproh/levant/" + COMMIT + "/"
BLOBS = {
    "Levant_ChL.geno": (59184672, "fa2777f2c181492790d32e11848a9c1a6aa15f73"),
    "Levant_ChL.snp": (77679819, "8204d96a33ef38e9bc38ac03693626312126f672"),
    "Levant_ChL.ind": (784, "6836a5b0f823983a47161bfa891780c93ed96ecf"),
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
    dest = directory.parent / "ORIGINAL-TARGET-REFERENCE.json"
    dest.write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    collect(parser.parse_args().directory.resolve(strict=True))
