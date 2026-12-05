"""Archive a public original and read its complete generation back by hash and size."""
import json
import os
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "hicpro_contacts"))
from archive import readback


def mirror_original(path, relative, row, prefix):
    name = path.name
    expected = row["bytes"]
    uri = prefix + relative
    command = ["gcloud", "storage", "objects", "describe", uri, "--format=json"]
    meta = subprocess.run(command, capture_output=True)
    if meta.returncode:
        env = dict(os.environ, CLOUDSDK_STORAGE_PARALLEL_COMPOSITE_UPLOAD_ENABLED="False")
        copy = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri], capture_output=True, env=env)
        meta = subprocess.run(command, capture_output=True)
        if meta.returncode:
            raise RuntimeError((copy.stderr + meta.stderr).decode(errors="replace"))
    description = json.loads(meta.stdout)
    generation = str(description["generation"])
    if not generation.isdecimal() or int(description["size"]) != expected:
        raise ValueError("GCS generation or size differs: " + name)
    pinned = uri + "#" + generation
    readback(pinned, (expected, row["sha256"]))
    return dict(**row, uri=uri, generation=generation, gcs_crc32c=description.get("crc32c_hash", description.get("crc32c")),
                full_generation_readback_verified=True, restore=["gcloud", "storage", "cp", pinned, name])
