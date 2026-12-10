#!/usr/bin/env python3
"""Install an authenticated rtracklayer source release into a new private R library."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import zipfile

RELEASES = {
    "1.62.0": ("3.18", "c28217936c81248f2576af8327356324ccf7101b04f3358d049f0a839dd8b0cb"),
    "1.72.0": ("3.23", "dd885d8a0fe7fe0805ca73abf5f6523554f59108a578ed3c1db21efa2f5348df"),
}
ZLIB = "zlib-1.3.2-hc0fcb76_4.conda"
ZLIB_HASH = "82cc3327a428ecee3b615b9df2e9ec3574738f2972e7ce27e1852a948bd7adae"


def source(name, url, digest, directory, scratch, downloads):
    if directory:
        p = directory / name
    else:
        p = scratch / name
        # Bioconductor's archived redirectors can deny urllib's default client.
        # Use the actual curl client used by Bioconda, verifying TLS and pinned content.
        request = subprocess.run(["curl", "--fail", "--location", "--proto", "=https",
                                  "--proto-redir", "=https", "--connect-timeout", "20", "--max-time", "300",
                                  "--retry", "1", "--silent", "--show-error", "--output", str(p),
                                  "--write-out", "%{url_effective}", url], check=True,
                                 text=True, stdout=subprocess.PIPE)
        downloads.append(dict(file=name, requested_url=url, resolved_url=request.stdout, sha256=digest))
    if hashlib.sha256(p.read_bytes()).hexdigest() != digest:
        raise ValueError("Unexpected source SHA-256 for " + name)
    return p.resolve()


def conda_headers(archive, root, runtime):
    # Only materialize these exact regular header members and one local linker alias.
    with zipfile.ZipFile(archive) as z:
        pkg, = [n for n in z.namelist() if n.startswith("pkg-") and n.endswith(".tar.zst")]
        data = subprocess.run(["zstd", "-dqc"], input=z.read(pkg), check=True, stdout=subprocess.PIPE).stdout
    with tarfile.open(fileobj=io.BytesIO(data)) as tar:
        (root / "include").mkdir()
        for name in ("zlib.h", "zconf.h"):
            m = tar.getmember("include/" + name)
            if not m.isfile():
                raise ValueError("Expected a regular development header " + name)
            (root / "include" / name).write_bytes(tar.extractfile(m).read())
    (root / "lib").mkdir()
    (root / "lib" / "libz.so").symlink_to(runtime)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edition", choices=RELEASES, default="1.62.0")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--library", required=True, type=Path, help="new private library")
    parser.add_argument("--jobs", default=2, type=int)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--archives", type=Path, help="directory of authenticated source archives")
    mode.add_argument("--download", action="store_true", help="download from the original public source")
    args = parser.parse_args()
    if not 1 <= args.jobs <= 32:
        parser.error("--jobs must be in 1..32")
    name = "rtracklayer_" + args.edition + ".tar.gz"
    bioc, digest = RELEASES[args.edition]
    url = f"https://bioconductor.org/packages/{bioc}/bioc/src/contrib/{name}"
    dest = args.library.absolute()
    if dest.exists():
        parser.error("--library must identify a new directory")
    rscript = Path(shutil.which(args.rscript) or args.rscript).absolute()
    rhome = Path(subprocess.check_output([rscript, "--vanilla", "-e", "cat(R.home())"], text=True))
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".rtracklayer-install-", dir=dest.parent) as tmp:
        tmp = Path(tmp)
        library = tmp / "library"
        library.mkdir()
        downloads = []
        src = source(name, url, digest, args.archives, tmp, downloads)
        env = {**os.environ, "MAKEFLAGS": "-j" + str(args.jobs),
               "PATH": str(rscript.parent) + os.pathsep + os.environ.get("PATH", ""),
               "R_LIBS_USER": str(library)}
        flags = []
        if args.edition == "1.62.0":
            flags.append("CFLAGS += -std=gnu17")
        prefix = rscript.parent.parent
        zruntime = prefix / "lib/libz.so.1"
        headers = zruntime.is_file() and not (prefix / "include/zlib.h").exists() and (prefix / "conda-meta").is_dir()
        if headers:
            pin = prefix / "conda-meta/libzlib-1.3.2-hc0fcb76_4.json"
            if not pin.is_file():
                raise ValueError("Install zlib development headers matching your Conda libzlib, "
                                 "or restore the documented historical 1.3.2 hc0fcb76_4 runtime")
            z = source(ZLIB, "https://conda.anaconda.org/conda-forge/linux-64/" + ZLIB, ZLIB_HASH,
                       args.archives, tmp, downloads)
            conda_headers(z, tmp, zruntime)
            flags.extend([f'CPPFLAGS += -I"{tmp}/include"', f'LDFLAGS += -L"{tmp}/lib"'])
        if flags:
            makevars = tmp / "Makevars"
            makevars.write_text("\n".join(flags) + "\n")
            env["R_MAKEVARS_USER"] = str(makevars)
        subprocess.run([rhome / "bin/R", "CMD", "INSTALL", "--no-multiarch",
                        "--library=" + str(library), str(src)], env=env, cwd=tmp, check=True)
        probe = """suppressPackageStartupMessages(library(rtracklayer))
a <- commandArgs(TRUE)
stopifnot(as.character(packageVersion("rtracklayer")) == a[1],
          normalizePath(find.package("rtracklayer")) == normalizePath(file.path(a[2], "rtracklayer")))
cat("R", as.character(getRversion()), "\\n")
for(p in sort(loadedNamespaces())) cat(p, as.character(packageVersion(p)), "\\n")"""
        ident = subprocess.check_output([rscript, "--vanilla", "-e", probe, args.edition, library], env=env, text=True)
        report = dict(status="PASS", source=name, sha256=digest, url=url,
                      input_mode="download" if args.download else "archives", downloads=downloads,
                      private_library=str(dest), rscript=str(rscript), gnu17=bool(flags and args.edition=="1.62.0"),
                      additional_zlib_headers=headers, loaded_versions=dict(x.split() for x in ident.splitlines()))
        (library / "install.json").write_text(json.dumps(report, indent=2) + "\n")
        library.rename(dest)
    print(json.dumps(report))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        sys.exit("Installation failed. Check the compatible R/Bioconductor dependencies, compiler, development headers and source archive. " + str(exc))
