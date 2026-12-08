"""Restore the exact reusable study inputs, original code and fitted clocks in a fresh study directory."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.parse import quote
from urllib.request import urlopen

SOURCES = {
    "tree.json": ("spatial_aging_clocks", "6fc8c3fb245d52b0c5b7abcc06e9d781d950169c", "source"),
    "package-tree.json": ("SpatialAgingClock", "2b832f43da5c9426f246178a557d0b688e4b0546", "pkg"),
}


def restore(root, receipt):
    root.mkdir(parents=True, exist_ok=False)
    for name in ("data", "refs", "analysis"):
        (root / name).mkdir()
    for obj in json.loads(receipt.read_bytes())["objects"]:
        dest = root / obj["local"]
        subprocess.run(["gcloud", "storage", "cp", obj["uri"] + "#" + obj["generation"], str(dest)], check=True)
        data = dest.read_bytes()
        assert len(data) == obj["bytes"] and hashlib.sha256(data).hexdigest() == obj["sha256"]
    for manifest, (repo, revision, subdir) in SOURCES.items():
        tree = json.loads((root / "refs" / manifest).read_bytes())
        assert tree["sha"] == revision
        for node in tree["tree"]:
            key = node["path"]
            if node["type"] != "blob":
                continue
            if subdir == "pkg":
                used = key.startswith("spatialclock/clocks/")
            else:
                used = key.endswith((".py", ".sh", ".slurm", ".txt")) or key.startswith(("3E_", "4A_", "4C_", "6B_")) and key.endswith(".ipynb")
            if used:
                url = f"https://raw.githubusercontent.com/sunericd/{repo}/{revision}/" + quote(key)
                with urlopen(url, timeout=90) as res:
                    data = res.read()
                git_object = b"blob " + str(len(data)).encode() + b"\0" + data
                assert len(data) == node["size"] and hashlib.sha1(git_object).hexdigest() == node["sha"]
                dest = root / "refs" / subdir / key
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(data)
    url = "https://raw.githubusercontent.com/scverse/squidpy/v1.2.3/squidpy/gr/_build.py"
    with urlopen(url, timeout=60) as res:
        source = res.read()
    assert hashlib.sha256(source).hexdigest() == "99b3ddbc9183e5b6cc1b9d58001516d1f9bf902c79c81a83cbe27916134f27b2"
    (root / "refs/squidpy-1.2.3-build.py").write_bytes(source)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("fresh_directory", type=Path)
    parser.add_argument("reference_receipt", type=Path)
    args = parser.parse_args()
    restore(args.fresh_directory, args.reference_receipt)
