#!/usr/bin/python3
"""Prepare or verify the original nf-core ChIP-seq/ATAC-seq 1.2.1 OCI image without a daemon."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import stat
import subprocess
import sys
import tempfile
import urllib.error
import urllib.request as http

PINS = {
    "chipseq": ("0f487ed76dc947793ab48527d8d3025f5f3060a5", "9e5d02c59cc4318764d84d0d8494a2c98c17640e64841229e7c16d27dfcd6202"),
    "atacseq": ("1b3a832db5a53c92c2c89a4d6d79455e860461ad", "cb843b04a06abd3538f0dfc0e0e4f08c691a79e895638811096c3a94d4767d5c"),
}
DEBS = {
    "pool/universe/p/proot/proot_5.1.0-1.3_amd64.deb": "01a5d27c4ac16e184bdb356c9e69fa7d494325ac653c4cd64fae4c3fc63cdbbb",
    "pool/main/t/talloc/libtalloc2_2.4.2-1build2_amd64.deb": "c9728388084bdccdbcfb3e97358535431855f4ce57992c2a775534dc1bd4935f",
    "pool/universe/u/umoci/umoci_0.4.7+ds-4ubuntu0.24.04.3_amd64.deb": "3e943ee618a610c8fec181c7f2aa06f149e5292dfe73b70bf64901db744a776d",
}


class Missing(Exception):
    pass


def write_json(file, value):
    file.write_text(json.dumps(value, sort_keys=True, indent=2) + "\n")


def digest(file):
    h = hashlib.sha256()
    with file.open("rb") as stream:
        for chunk in iter(lambda: stream.read(2**21), b""):
            h.update(chunk)
    return h.hexdigest()


def require_download(url, target, expected, size, repo, allow):
    if target.is_file():
        if (size is None or target.stat().st_size == size) and digest(target) == expected:
            return
        raise ValueError(f"Cached artifact differs at {target}; select a new cache")
    if not allow:
        raise Missing(f"Missing {target.name}. Supply the exact cache object or use --allow-download where permitted.")
    headers = {}
    if repo:
        auth = "https://auth.docker.io/token?service=registry.docker.io&scope=repository:nfcore/" + repo + ":pull"
        with http.urlopen(auth, timeout=60) as r:
            headers = {"Authorization": "Bearer " + json.load(r)["token"], "Accept": "application/vnd.docker.distribution.manifest.v2+json"}
    with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as out:
        partial = Path(out.name)
        try:
            with http.urlopen(http.Request(url, headers=headers), timeout=180) as response:
                shutil.copyfileobj(response, out, 2**21)
            out.flush()
            if digest(partial) != expected or size is not None and partial.stat().st_size != size:
                raise ValueError(f"Upstream checksum/size differs for {target.name}")
            os.replace(partial, target)
        finally:
            partial.unlink(missing_ok=True)


def inventory(prefix, stream):
    # Ignore dates, UID/GID and inode numbers, which depend on local unpacking.
    # Encode names/link targets as JSON strings so delimiters and newlines remain unambiguous.
    entries = 0
    root = prefix / "image/rootfs"
    digests = {}
    for folder, dirs, files in os.walk(root, followlinks=False):
        dirs.sort()
        for name in sorted(dirs + files):
            p = Path(folder) / name
            st = p.lstat()
            if stat.S_ISLNK(st.st_mode):
                kind, data = "l", json.dumps(os.readlink(p), ensure_ascii=True)
            elif stat.S_ISDIR(st.st_mode):
                kind, data = "d", "-"
            elif stat.S_ISREG(st.st_mode):
                identity = (st.st_dev, st.st_ino)
                if identity not in digests:
                    digests[identity] = digest(p)
                kind, data = "f", f"{st.st_size}:" + digests[identity]
            else:
                raise ValueError(f"Unsupported special entry in original user-space image: {p.relative_to(root)}")
            relative = json.dumps(p.relative_to(root).as_posix(), ensure_ascii=True)
            stream.write(f"{relative}\t{kind}\t{st.st_mode & 0o7777:o}\t{data}\n".encode())
            entries += 1
    return entries


class Fingerprint:
    def __init__(self, target=None):
        self.sha256 = hashlib.sha256()
        self.target = target

    def write(self, block):
        self.sha256.update(block)
        if self.target is not None:
            self.target.write(block)


HOSTS = b"127.0.0.1 localhost\n::1 localhost ip6-localhost ip6-loopback\n"


def resolver_view(prefix, create=False):
    original = prefix / "image/rootfs/etc"
    view = prefix / "resolver-etc"
    if os.path.lexists(original / "hosts"):
        raise ValueError("Unexpected hosts entry in the original OCI image")
    if create:
        shutil.copytree(original, view, symlinks=True)
        (view / "hosts").write_bytes(HOSTS)
        (view / "hosts").chmod(0o644)
    if not view.is_dir() or view.is_symlink():
        raise ValueError("Verified resolver directory is missing or linked")
    def entries(root):
        rows = {}
        for p in root.rglob("*"):
            m = p.lstat().st_mode
            name = p.relative_to(root).as_posix()
            if stat.S_ISREG(m):
                entry = ("file", m & 0o7777, digest(p))
            elif stat.S_ISLNK(m):
                entry = ("link", m & 0o7777, os.readlink(p))
            elif stat.S_ISDIR(m):
                entry = ("directory", m & 0o7777, "")
            else:
                raise ValueError("Unsupported original /etc entry " + name)
            rows[name] = entry
        return rows
    expected = entries(original)
    expected["hosts"] = ("file", 0o644, hashlib.sha256(HOSTS).hexdigest())
    actual = entries(view)
    if actual != expected:
        raise ValueError("The resolver view differs from original /etc and the pinned local-only hosts file")
    encoded = json.dumps(actual, sort_keys=True, separators=(",", ":")).encode()
    return {"path":"resolver-etc", "entries":len(actual), "sha256":hashlib.sha256(encoded).hexdigest(),
            "hosts_sha256":hashlib.sha256(HOSTS).hexdigest()}


def canary(prefix):
    with tempfile.TemporaryDirectory(prefix="omicsmatic-epigenomics-health-") as wd:
        env = {**os.environ, "HOME": wd, "TMPDIR": wd}
        cmd = "set -euo pipefail; command -v bwa; samtools --version | sed -n '1p'; bedtools --version; macs2 --version; Rscript -e 'cat(as.character(packageVersion(\"DESeq2\")),\"\\n\")'"
        cmd += "; getent ahostsv4 localhost >/dev/null; Rscript -e 'cl <- parallel::makeCluster(2L); stopifnot(all(unlist(parallel::clusterCall(cl, function() 2L+3L)) == 5L)); parallel::stopCluster(cl); cat(\"PSOCK 2/2\", intToUtf8(10), sep=\"\")'"
        try:
            run = subprocess.run([str(prefix / "bin/exec"), "/bin/bash", "-c", cmd], cwd=wd, env=env, capture_output=True, text=True, timeout=120)
        except (PermissionError, subprocess.TimeoutExpired, OSError) as e:
            raise Missing(f"User-space image execution is unavailable: {e}. Select a permitted Linux host.") from e
        if run.returncode or "/opt/conda/envs/nf-core-" not in run.stdout:
            raise Missing("Original PRoot scientific smoke check failed. Select a host permitting this unprivileged executable and tracing. " + run.stderr[-600:])
        return run.stdout.splitlines()


def prepare(args):
    if not args.allow_install:
        raise Missing("Installation requires --allow-install or supply an existing verified --verify PREFIX.")
    if not shutil.which("dpkg-deb"):
        raise Missing("Use a compatible x86_64 Linux installation host that supplies dpkg-deb.")
    prefix, cache = args.prefix, args.cache
    if prefix.exists() or prefix == cache or prefix in cache.parents or cache in prefix.parents:
        raise ValueError("Choose a new installation prefix and independent cache")
    if shutil.disk_usage(cache.parent).free < 8 * 2**30:
        raise Missing("Allow at least 8 GiB free for an original image and temporary downloads.")
    cache.mkdir(parents=True, exist_ok=True)
    pool = cache / "blobs"
    pool.mkdir(exist_ok=True)
    revision, pinned_manifest = PINS[args.pipeline]
    base = "https://registry-1.docker.io/v2/nfcore/" + args.pipeline
    manifest_path = cache / (args.pipeline + "-manifest.json")
    require_download(base + "/manifests/sha256:" + pinned_manifest, manifest_path, pinned_manifest, None, args.pipeline, args.allow_download)
    manifest = json.loads(manifest_path.read_bytes())
    descriptors = [manifest["config"], *manifest["layers"]]
    def pull(descriptor):
        d = descriptor["digest"]
        require_download(base + "/blobs/" + d, pool / d[7:], d[7:], descriptor["size"], args.pipeline, args.allow_download)
    with ThreadPoolExecutor(max_workers=3) as jobs:
        list(jobs.map(pull, descriptors))
    for name, expected in DEBS.items():
        require_download("https://archive.ubuntu.com/ubuntu/" + name, cache / Path(name).name, expected, None, None, args.allow_download)
    prefix.mkdir(parents=True)
    support = prefix / "support"
    support.mkdir()
    for name in DEBS:
        subprocess.run(["dpkg-deb", "-x", str(cache / Path(name).name), str(support)], check=True)
    layout = cache / ("oci-" + args.pipeline)
    blobs = layout / "blobs/sha256"
    blobs.mkdir(parents=True, exist_ok=True)
    oci = "application/vnd.oci.image."
    converted = []
    for i, row in enumerate(descriptors):
        d = row["digest"][7:]
        if not (blobs / d).exists():
            os.link(pool / d, blobs / d)
        if digest(blobs / d) != d:
            raise ValueError("OCI layout blob changed")
        converted.append({"digest": row["digest"], "size": row["size"], "mediaType": oci + ("config.v1+json" if i == 0 else "layer.v1.tar+gzip")})
    local_manifest = {"schemaVersion": 2, "mediaType": oci + "manifest.v1+json", "config": converted[0], "layers": converted[1:]}
    encoded = json.dumps(local_manifest, separators=(",", ":")).encode()
    local_digest = hashlib.sha256(encoded).hexdigest()
    (blobs / local_digest).write_bytes(encoded)
    write_json(layout / "oci-layout", {"imageLayoutVersion": "1.0.0"})
    write_json(layout / "index.json", {"schemaVersion": 2, "manifests": [{"mediaType": local_manifest["mediaType"], "digest": "sha256:" + local_digest, "size": len(encoded), "annotations": {"org.opencontainers.image.ref.name": "release"}}]})
    subprocess.run([str(support / "usr/bin/umoci"), "unpack", "--rootless", "--image", str(layout) + ":release", str(prefix / "image")], check=True)
    config_hash = descriptors[0]["digest"][7:]
    config = json.loads((pool / config_hash).read_bytes())
    if config["architecture"] != "amd64" or config["os"] != "linux":
        raise ValueError("Original image is not Linux amd64")
    write_json(prefix / "guest-environment.json", config["config"]["Env"])
    (prefix / "bin").mkdir()
    for src, name in [(Path(__file__).with_name("oci_exec.py"), "exec"), (Path(__file__), "verify")]:
        shutil.copyfile(src, prefix / "bin" / name)
        (prefix / "bin" / name).chmod(0o755)
    paths = {"launcher": "bin/exec", "verifier": "bin/verify", "proot": "support/usr/bin/proot", "umoci": "support/usr/bin/umoci",
             "talloc": "support/usr/lib/x86_64-linux-gnu/libtalloc.so.2.4.2", "guest_environment": "guest-environment.json",
             "environment_export": "image/rootfs/nf-core-" + args.pipeline + "-1.2.1.yml"}
    checked = {name: digest(prefix / path) for name, path in paths.items()}
    resolver = resolver_view(prefix, create=True)
    probe = canary(prefix)
    with (prefix / "inventory.tsv.gz").open("wb") as output:
        with gzip.GzipFile(filename="", mode="wb", fileobj=output, mtime=0, compresslevel=6) as packed:
            stored = Fingerprint(packed)
            count = inventory(prefix, stored)
    result = {"schema_version": 1, "pipeline": "nf-core/" + args.pipeline, "version": "1.2.1", "source_commit": revision,
              "manifest_sha256": pinned_manifest, "config_sha256": config_hash, "launcher_sha256": checked["launcher"],
              "verifier_sha256": checked["verifier"], "guest_environment_sha256": checked["guest_environment"],
              "environment_export_sha256": checked["environment_export"], "paths": paths,
              "support": {key + "_sha256": checked[key] for key in ("proot", "umoci", "talloc")},
              "inventory": {"file": "inventory.tsv.gz", "entries": count, "sha256": digest(prefix / "inventory.tsv.gz"), "uncompressed_sha256": stored.sha256.hexdigest()},
              "layers": manifest["layers"], "resolver": resolver, "scientific_canary": probe}
    write_json(prefix / "RUNTIME.json", result)
    return result


def verify(prefix):
    if not (prefix / "RUNTIME.json").is_file():
        raise Missing("Original release is missing. Run prepare_oci.py for this pipeline into a new prefix before analysis.")
    rec = json.loads((prefix / "RUNTIME.json").read_bytes())
    revision, manifest = PINS[rec["pipeline"].removeprefix("nf-core/")]
    if rec["schema_version"] != 1 or rec["version"] != "1.2.1" or rec["source_commit"] != revision or rec["manifest_sha256"] != manifest:
        raise ValueError("Release identity differs from pin")
    for name, value in rec["paths"].items():
        if Path(value).is_absolute() or ".." in Path(value).parts:
            raise ValueError("Runtime fingerprint path escapes its prefix")
        expected = rec["support"][name + "_sha256"] if name in ("proot", "umoci", "talloc") else rec[name + "_sha256"]
        if digest(prefix / value) != expected:
            raise ValueError("Installed software changed at " + value)
    table = rec["inventory"]
    if table["file"] != "inventory.tsv.gz" or digest(prefix / table["file"]) != table["sha256"]:
        raise ValueError("Installed inventory differs")
    live = Fingerprint()
    if inventory(prefix, live) != table["entries"] or live.sha256.hexdigest() != table["uncompressed_sha256"]:
        raise ValueError("Original OCI root filesystem content, paths, modes or links changed")
    if resolver_view(prefix) != rec["resolver"]:
        raise ValueError("Resolver directory differs from the installed original release view")
    if canary(prefix) != rec["scientific_canary"]:
        raise ValueError("Original scientific package startup changed")
    return rec


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path)
    parser.add_argument("--pipeline", choices=sorted(PINS))
    parser.add_argument("--prefix", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--allow-install", action="store_true")
    parser.add_argument("--allow-download", action="store_true")
    args = parser.parse_args()
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        raise Missing("Use an authorized Linux x86_64 host with PRoot-compatible tracing and glibc 2.38+.")
    if args.verify or Path(__file__).name == "verify":
        result = verify((args.verify or Path(__file__).resolve().parents[1]).resolve())
    else:
        if not args.prefix or not args.cache or not args.pipeline:
            parser.error("Pass --pipeline, --prefix and --cache for setup, or --verify PREFIX")
        args.prefix, args.cache = args.prefix.resolve(), args.cache.resolve()
        result = prepare(args)
    print(json.dumps({"status": "PASS", "pipeline": result["pipeline"], "entries": result["inventory"]["entries"], "inventory_sha256": result["inventory"]["sha256"]}))


if __name__ == "__main__":
    try:
        main()
    except (Missing, PermissionError, urllib.error.URLError) as exc:
        print("SKIP3. " + str(exc) + " Supply the required files on a permitted host and retry.", file=sys.stderr)
        raise SystemExit(3)
    except (ValueError, KeyError, OSError, subprocess.SubprocessError) as exc:
        print("FAIL2. " + str(exc) + " Check original files and use new setup paths; no analysis was admitted.", file=sys.stderr)
        raise SystemExit(2)
