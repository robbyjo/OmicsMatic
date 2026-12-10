"""Verify the MACS3 source distribution, including its vendored headers, against the immutable upstream Git objects."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile
import urllib.request


def tree(repository, commit):
    url = f"https://api.github.com/repos/{repository}/git/trees/{commit}?recursive=1"
    with urllib.request.urlopen(url, timeout=90) as response:
        payload = json.load(response)
    if payload["truncated"] or payload["sha"] != commit:
        # GitHub's recursive endpoint resolves commit IDs to tree IDs; verify the resolved root explicitly.
        commit_url = f"https://api.github.com/repos/{repository}/git/commits/{commit}"
        with urllib.request.urlopen(commit_url, timeout=90) as response:
            original = json.load(response)
        if payload["truncated"] or original["sha"] != commit or original["tree"]["sha"] != payload["sha"]:
            raise ValueError("Incomplete or unverified Git tree")
    return {entry["path"]: entry for entry in payload["tree"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    lock = json.loads(Path(__file__).with_name("runtime_lock.json").read_text())
    with args.archive.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != lock["distributions"][-1]["sha256"]:
            raise ValueError("MACS3 source archive does not match the locked SHA-256")
    main_tree = tree("macs3-project/MACS", lock["source_commit"])
    prefix = "MACS3/fermi-lite/lib/"
    module_commit = main_tree[prefix[:-1]]["sha"]
    module_tree = tree("simd-everywhere/simde-no-tests", module_commit)
    matched = {"release": 0, "submodule": 0}
    selected = {}
    with tarfile.open(args.archive) as tar:
        for member in tar:
            name = member.name.split("/", 1)[-1]
            if not member.isfile() or not (name.startswith("MACS3/") or name in ("bin/macs3", "setup.py", "pyproject.toml", "LICENSE")):
                continue
            in_submodule = name.startswith(prefix)
            expected = module_tree[name[len(prefix):]] if in_submodule else main_tree[name]
            contents = tar.extractfile(member).read()
            blob = hashlib.sha1(b"blob " + str(len(contents)).encode() + b"\0" + contents).hexdigest()
            if expected["type"] != "blob" or expected["sha"] != blob or expected["size"] != member.size:
                raise ValueError(f"Source mismatch: {name}")
            if "HMMR" in name or name in ("MACS3/Commands/hmmratac_cmd.py", "bin/macs3", "LICENSE"):
                selected[name] = hashlib.sha256(contents).hexdigest()
            matched["submodule" if in_submodule else "release"] += 1
    receipt = {"status": "PASS", "version": "3.0.3", "commit": lock["source_commit"],
               "submodule_commit": module_commit, "matched_files": matched,
               "scope": "All files under MACS3/ plus bin/macs3, LICENSE, setup.py and pyproject.toml in the verified sdist.",
               "selected_sha256": selected}
    with args.out.open("x") as output:
        output.write(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
