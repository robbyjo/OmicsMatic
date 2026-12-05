"""Install or verify original CELLECT 1.3.0 sources and two locked Linux x86-64 environments."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import platform
import shutil
import subprocess
import tarfile
import urllib.request

COMMIT = "01fbc33df0be0ea2d2a7ca04f5ce470a6de33931"
LDSC = "d869cfd1e9fe1abc03b65c00b8a672bd530d0617"
RELEASES = {
    "CELLECT": ("perslab/CELLECT", COMMIT, "9fedd581397f1c4ddb1c5a19c5469cbe06dc1ec22dc7a0e64ccb843e229cd7ab"),
    "ldsc": ("pascaltimshel/ldsc", LDSC, "490d7904022bd62d12d936167254735ddcd6d252ac7dfbc3462e0083c34f7579"),
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def source(prefix, cache, name, verify):
    repo, commit, digest = RELEASES[name]
    url = "https://codeload.github.com/" + repo + "/tar.gz/" + commit
    archive = cache / (name + ".tar.gz")
    if not archive.exists():
        cache.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(url, timeout=90) as response, archive.open("xb") as output:
            shutil.copyfileobj(response, output)
    if sha(archive.read_bytes()) != digest:
        raise ValueError("Unexpected original source archive digest. Restore " + url)
    members = {}
    with tarfile.open(archive) as tar:
        for entry in tar:
            path = PurePosixPath(entry.name)
            if not entry.isfile() or len(path.parts) < 2:
                continue
            if path.is_absolute() or ".." in path.parts:
                raise ValueError("Unsafe path in original source archive")
            relative = Path(*path.parts[1:])
            if name == "CELLECT" and relative.parts[0] not in ("scripts", "rules", "envs", "example", "README.md", "cellect-ldsc.snakefile"):
                continue
            if name == "ldsc" and relative.suffix != ".py" and str(relative) not in ("LICENSE", "README.md"):
                continue
            key = Path(name) / relative
            dest = prefix / key
            value = tar.extractfile(entry).read()
            if not dest.exists() and not verify:
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(value)
            if not dest.is_file() or sha(dest.read_bytes()) != sha(value):
                raise ValueError("Missing or changed upstream file: " + str(key))
            if key.suffix == ".py":
                members[str(key)] = sha(value)
    return members


def environment(prefix, name, cache, mamba, verify):
    lock = Path(__file__).resolve().with_name(name + ".lock")
    target = prefix / name
    if not (target / "bin/python").is_file() and not verify:
        if not mamba:
            raise ValueError("Supply --micromamba /path/to/micromamba to create the locked environments.")
        subprocess.run([mamba, "create", "--no-rc", "-y", "-p", target, "--file", lock],
                       env=dict(os.environ, MAMBA_ROOT_PREFIX=str(cache / "mamba")), check=True)
    expected = set(lock.read_text().splitlines()[1:])
    found = set()
    for entry in (target / "conda-meta").glob("*.json"):
        data = json.loads(entry.read_text())
        found.add(data["url"] + "#" + data["md5"])
    if found != expected or not found:
        raise ValueError("Installed packages differ from " + str(lock))
    if name == "ldsc-python":
        test = [target / "bin/python", prefix / "ldsc/ldsc.py", "--help"]
    else:
        test = [target / "bin/python", "-c", "import pandas, numpy, pybedtools"]
    subprocess.run(test, check=True, stdout=subprocess.DEVNULL,
                   env=dict(os.environ, PATH=str(target / "bin") + os.pathsep + os.environ["PATH"], PYTHONNOUSERSITE="1"))
    return {"packages": len(found), "lock_sha256": sha(lock.read_bytes())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, default=Path.home() / ".local/opt/omicsmatic/cellect/1.3.0")
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--micromamba")
    parser.add_argument("--verify-existing", action="store_true")
    args = parser.parse_args()
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        parser.error("The pinned release environments require Linux x86-64.")
    prefix = args.prefix.expanduser().resolve()
    prefix.mkdir(parents=True, exist_ok=True)
    original = {}
    for name in RELEASES:
        original.update(source(prefix, args.cache.resolve(), name, args.verify_existing))
    envs = {name: environment(prefix, name, args.cache.resolve(), args.micromamba, args.verify_existing)
            for name in ("annotation-python", "ldsc-python")}
    versions = {}
    for tool in ("bedtools", "bedops", "bedmap"):
        program = prefix / "annotation-python/bin" / tool
        output = subprocess.check_output([program, "--version"], stderr=subprocess.STDOUT).decode()
        versions[tool] = output.strip().splitlines()
    record = {"version": "1.3.0", "cellect_commit": COMMIT, "ldsc_commit": LDSC,
              "source_archive_sha256": {name: spec[2] for name, spec in RELEASES.items()},
              "upstream_files_sha256": dict(sorted(original.items())),
              "environments": envs, "interval_tools": versions}
    dest = prefix / "RUNTIME.json"
    tmp = dest.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(record, sort_keys=True, indent=2) + "\n")
    os.replace(tmp, dest)
    print(dest)


if __name__ == "__main__":
    main()
