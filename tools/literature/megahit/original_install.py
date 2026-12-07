"""Install the exact original Linux release assets with their corresponding GPL notices."""

import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import subprocess
import tarfile


RELEASES = {
    "1.1.4": dict(commit="b70d24b8d719af9161e5329005bc41111110dc18",
                  asset="megahit_v1.1.4_LINUX_CPUONLY_x86_64-bin.tar.gz",
                  asset_sha256="920299e5b9e91508be6918388b318af1ba8fcd2b1b58352564e9a2ac2df5bdfb",
                  source_sha256="6be6db99911e4684076f37d1c7488a630e43a117a198e03bf04f17349d928eee",
                  original_banner="MEGAHIT v1.1.3"),
    "1.2.9": dict(commit="d729cca1e201ca16749b67f750b0bc5465c9a990",
                  asset="MEGAHIT-1.2.9-Linux-x86_64-static.tar.gz",
                  asset_sha256="7e5710f62b0743471c5d6938ebc28132dcea2104ccdbeafb4f2ca8dbb47728d3",
                  source_sha256="27746ad6df39962d3b715d928d6800a46ed3096cadfc1f76aacd7fa5265011f8",
                  original_banner="MEGAHIT v1.2.9"),
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def put(path, raw, mode):
    if path.exists():
        if path.is_symlink() or path.read_bytes() != raw:
            raise FileExistsError(path)
        return
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with path.open("xb") as dest:
        dest.write(raw)
    path.chmod(mode)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", choices=RELEASES, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--python", type=Path, default=Path("/usr/bin/python3"))
    opts = parser.parse_args()
    version = opts.release
    info = RELEASES[version]
    asset = opts.inputs / info["asset"]
    source = opts.inputs / ("megahit-" + version + "-source.tar.gz")
    assert sha(asset.read_bytes()) == info["asset_sha256"] and sha(source.read_bytes()) == info["source_sha256"]
    prefix = opts.prefix.resolve()
    prefix.mkdir(mode=0o700, parents=True, exist_ok=True)
    members = {}
    with tarfile.open(source) as distribution:
        stem = "megahit-" + info["commit"] + "/"
        for name in ["LICENSE", "README.md"]:
            put(prefix/name, distribution.extractfile(stem+name).read(), 0o644)
    with tarfile.open(asset) as distribution:
        for entry in distribution:
            parts = PurePosixPath(entry.name).parts[1:]
            if not parts or entry.isdir():
                continue
            if version == "1.1.4" and len(parts)==1 and parts[0].startswith("megahit"):
                parts = ("bin", parts[0])
            if parts[0] not in {"bin","share"}:
                continue
            assert not PurePosixPath(*parts).is_absolute() and ".." not in parts
            dest = prefix.joinpath(*parts)
            if entry.issym():
                assert parts == ("bin","megahit_toolkit") and entry.linkname == "megahit_core_no_hw_accel"
                if dest.is_symlink():
                    assert os.readlink(dest) == entry.linkname
                else:
                    dest.symlink_to(entry.linkname)
                continue
            assert entry.isfile()
            data = distribution.extractfile(entry).read()
            put(dest, data, 0o755 if parts[0]=="bin" else 0o644)
            if parts[0] == "bin":
                members[dest.name] = sha(data)
    python = prefix/"bin/python"
    if not python.exists():
        python.symlink_to(opts.python)
    assert python.resolve(strict=True) == opts.python.resolve(strict=True)
    env = {**os.environ, "PATH":str(prefix/"bin")+os.pathsep+os.environ["PATH"]}
    proc = subprocess.run([prefix/"bin/megahit","--version"],env=env,capture_output=True,check=True)
    printed = (proc.stdout+proc.stderr).decode().strip()
    assert printed == info["original_banner"]
    if version=="1.2.9":
        members["megahit_toolkit"] = sha((prefix/"bin/megahit_toolkit").read_bytes())
    receipt = dict(status="PASS",release=version,**info,executable_sha256=members,
                   original_version_output=printed,python_interpreter=str(python.resolve()),
                   python_version=subprocess.check_output([python,"--version"],text=True).strip())
    put(prefix/"ORIGINAL-BUILD.json", (json.dumps(receipt,indent=2)+"\n").encode(), 0o644)
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
