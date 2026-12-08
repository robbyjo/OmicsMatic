"""Fetch the tagged Altai Neandertal benchmark, verify Git blobs and archive the reusable inputs."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

COMMIT = "31f16ec94400ffc6c2fdd8879b0b0c09fa8a12e0"
URL = "https://raw.githubusercontent.com/grenaud/leeHom/" + COMMIT + "/testData/"
GCS = "gs://fhs-data/joehanes/omicsmatic/references/leehom/altai/" + COMMIT + "/"
BLOBS = {'rawAncientDNA.bam': (10118976, '50cc8d6405e38327a7f2b5e287097cd62ac208c2'), 'rawAncientDNA.f1.gz': (4633132, 'a58df7e729bbfe78d14c84ff1d9b5e2190c40062'), 'rawAncientDNA.f2.gz': (4434696, 'dff2fbf2ea42f3ff334c3f9f231f6489bab04ff4')}


def collect(directory):
    details = {}
    for name, (size, blob) in BLOBS.items():
        path = directory / name
        if not path.exists():
            cached = directory.parent / "runtime/source/testData" / name
            if cached.is_file():
                data = cached.read_bytes()
            else:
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
