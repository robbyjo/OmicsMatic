"""Mirror the two public academic references and hash each complete pinned generation."""
import base64
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

SOURCES = [
    ("12742874", "deeprvat.zip", 233941914, "00727de93729bc4b1caf03552a74b38d38d05d20120f557b642c81f99de4a18b"),
    ("12772611", "pretrained_models.zip", 1127520, "ec5ab8cb06685c4bd24409238152a624765a592c88972b897c3c685de9648ee7"),
]


def hashes(path):
    sha = hashlib.sha256()
    md5 = hashlib.md5()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1 << 20), b""):
            sha.update(chunk)
            md5.update(chunk)
    return sha.hexdigest(), base64.b64encode(md5.digest()).decode()


def mirror(directory, gcloud):
    records = []
    for record, name, size, expected in SOURCES:
        source = directory / name
        digest, md5 = hashes(source)
        if digest != expected or source.stat().st_size != size:
            raise ValueError("Unexpected public archive bytes for " + name)
        uri = "gs://fhs-data/joehanes/omicsmatic/references/deeprvat/zenodo-" + record + "/" + name
        present = subprocess.run([gcloud, "storage", "objects", "describe", uri, "--format=json"],
                                 capture_output=True, text=True)
        if present.returncode:
            subprocess.run([gcloud, "storage", "cp", "--if-generation-match=0", str(source), uri], check=True)
        meta = json.loads(subprocess.check_output([gcloud, "storage", "objects", "describe", uri, "--format=json"]))
        pinned = uri + "#" + str(meta["generation"])
        # GCS composite uploads have CRC32C metadata and omit the object-level MD5.
        cloud_md5 = meta.get("md5_hash", meta.get("md5Hash"))
        if int(meta["size"]) != size or (cloud_md5 is not None and cloud_md5 != md5):
            raise ValueError("Unexpected GCS metadata for " + name)
        with tempfile.TemporaryDirectory(dir=directory) as stage:
            local = Path(stage) / name
            subprocess.run([gcloud, "storage", "cp", pinned, str(local)], check=True)
            if local.stat().st_size != size or hashes(local) != (expected, md5):
                raise ValueError("Generation-specific readback failed for " + name)
        records.append(dict(source="https://zenodo.org/records/" + record, name=name, bytes=size,
                            doi="10.5281/zenodo." + record, uri=uri, generation=str(meta["generation"]),
                            sha256=expected, crc32c=meta.get("crc32c_hash", meta.get("crc32c")),
                            full_generation_readback=True,
                            restore=f"gcloud storage cp '{pinned}' '{name}'"))
    return {"references": records, "attribution": "Clarke et al., Nature Genetics (2024), DOI 10.1038/s41588-024-01919-z",
            "license": "The authors release the code under MIT and pretrained models under CC BY-NC 4.0."}


if __name__ == "__main__":
    print(json.dumps(mirror(Path(sys.argv[1]), sys.argv[2]), indent=2))
