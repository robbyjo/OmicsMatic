"""Install the authors' tagged LAVA in a private R library. Keep their sources outside Git."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tarfile
import urllib.request

SOURCES = {
    "keep": ("cran/keep", "0c49cffce185df001ae33d14ccd1faa49e9f336f", "1.0"),
    "matrixsampling": ("cran/matrixsampling", "c17386b60affd3f112e73b2c6d002444a1e6af8b", "2.0.0"),
    "snpStats": ("bioc/snpStats", "34f88007c139555f3517574c0e4f4b6ad8265701", "1.60.0"),
    "LAVA": ("josefin-werme/LAVA", "6f993a3ca3a3708e6237bd2835449282ee65b901", "0.1.0"),
}
ARCHIVE_SHA256 = {
    "keep": "1fbc28b60cc7b5ac09a801abac64bc19ff304d978af0a77678125360361594f1",
    "matrixsampling": "99c562f526eb6e0ef5a14f455d362cd21cf533d54a5cdf9507494d668a243500",
    "snpStats": "da7fece5acbd0001f8de0f8f9b29c7b51f1ecafd6a81ab0eacbe5f53207c1e19",
    "LAVA": "aaf5a0533e81ab09463ab8c8c53d97fa015139657939d3396913be2588196037",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fetch(name, scratch):
    repo, revision, version = SOURCES[name]
    url = f"https://codeload.github.com/{repo}/tar.gz/{revision}"
    archive = scratch / f"{name}-{revision}.tar.gz"
    if not archive.exists():
        part = archive.with_suffix(".partial")
        with urllib.request.urlopen(url, timeout=180) as response, part.open("xb") as target:
            shutil.copyfileobj(response, target)
        part.rename(archive)
    archive_sha = sha(archive)
    if archive_sha != ARCHIVE_SHA256[name]:
        raise ValueError(f"source archive checksum mismatch for {name}: {archive_sha}")
    folder = scratch / f"{repo.split('/')[-1]}-{revision}"
    with tarfile.open(archive) as source:
        if any(not item.name.startswith(folder.name + "/") and item.name != folder.name
               for item in source.getmembers()):
            raise ValueError(f"unexpected archive root in {archive}")
        source.extractall(scratch, filter="data")
    desc = (folder / "DESCRIPTION").read_text()
    for field in (f"Package: {name}", f"Version: {version}"):
        if field not in desc.splitlines():
            raise ValueError(f"unexpected {name} metadata: {field}")
    return folder, {"repository": repo, "commit": revision, "version": version, "url": url,
                    "source_archive_sha256": archive_sha, "source_bytes": archive.stat().st_size,
                    "description_sha256": sha(folder / "DESCRIPTION"),
                    "license": next(line[9:].strip() for line in desc.splitlines() if line.startswith("License: ")),
                    "source_r_sha256": {str(f.relative_to(folder)): sha(f)
                                        for f in sorted((folder / "R").glob("*")) if f.is_file()}}


def install(prefix, scratch):
    os.umask(0o077)
    prefix, scratch = prefix.expanduser().resolve(), scratch.resolve()
    rscript = Path(shutil.which("Rscript")).resolve()
    rcmd = Path(shutil.which("R")).resolve()
    library = prefix / "library"
    library.mkdir(parents=True, exist_ok=True)
    scratch.mkdir(parents=True, exist_ok=True)
    env = {**os.environ, "R_LIBS_USER": str(library), "MAKEFLAGS": "-j2"}
    records = {}
    for name in SOURCES:
        folder, records[name] = fetch(name, scratch)
        subprocess.run([rcmd, "CMD", "INSTALL", "--no-multiarch", "-l", library, folder],
                       env=env, check=True)
    wrapper = prefix / "bin" / "Rscript"
    wrapper.parent.mkdir(exist_ok=True)
    wrapper.write_text("#!/bin/sh\nexport R_LIBS_USER=" + shlex.quote(str(library)) +
                       '\nexec ' + shlex.quote(str(rscript)) + ' "$@"\n')
    wrapper.chmod(0o700)
    expr = """p <- c('LAVA','snpStats','matrixsampling','keep','data.table','Matrix','survival','BiocGenerics')
    for (n in p) stopifnot(requireNamespace(n,quietly=TRUE))
    stopifnot(identical(as.character(packageVersion('LAVA')),'0.1.0'))
    cat(jsonlite::toJSON(list(r=R.version.string,packages=setNames(lapply(p,function(n)
      list(version=as.character(packageVersion(n)),path=find.package(n))),p)),auto_unbox=TRUE))"""
    probe = json.loads(subprocess.check_output([wrapper, "--vanilla", "-e", expr], text=True))
    for name, (_, _, version) in SOURCES.items():
        if probe["packages"][name]["version"] != version or Path(probe["packages"][name]["path"]).parent != library:
            raise ValueError(f"unexpected installed library for {name}")
    installed_package = library / "LAVA"
    manifest = {"tool": "LAVA", "version": "0.1.0", "tag": "v0.1.0", "commit": SOURCES["LAVA"][1],
                "private_runtime": str(prefix), "rscript": str(wrapper), "wrapper_sha256": sha(wrapper),
                "system_rscript_sha256": sha(rscript), **probe, "source_packages": records,
                "installed_science_sha256": {rel: sha(installed_package / rel) for rel in
                                             ("DESCRIPTION", "NAMESPACE", "R/LAVA.rdb", "R/LAVA.rdx")},
                "terms": "The tagged DESCRIPTION says All rights reserved. Its README instructs installation from GitHub and use of its vignette. Private installation only. No upstream source or reference redistributed."}
    (prefix / "RUNTIME.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    args = parser.parse_args()
    install(args.prefix, args.scratch)
