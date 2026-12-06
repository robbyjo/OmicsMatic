#!/usr/bin/env python3
"""Install and verify the original Intervene 0.6.5 Linux runtime and release tag."""
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile

MANIFEST = "936817596f2e8cec901c264c7178adec98f96c17b9b1f8bde62d07bf2ba7e0df"
COMMIT = "623caefec8cdcf329c390e1d3b718a2c76c30f15"
ARCHIVE = "c1ca1586a66c146d592822cc76327c4e9136a7a5b234e11f45bc5f6106dd89fa"
REGISTRY = "https://quay.io/v2/biocontainers/intervene/"
SUPPORT = {
    "proot": ("usr/bin/proot", "9f6fc9a29f9338aee2df61d16f84fb498d0c1c541c4e52bd648843108790853b"),
    "umoci": ("usr/bin/umoci", "1d322e1f1d8b5c23991b76c390fc35d1cabbbac06cd553d0a4eaf37510c75cb8"),
    "libtalloc.so.2": ("usr/lib/x86_64-linux-gnu/libtalloc.so.2", "5e4fb8691231a2431f5126f79c884bdc0678ef08b2c3d5f9c5017365589dbf4b"),
}


def common():
    filename = Path(__file__).with_name("prepare_oci.py")
    if not filename.is_file():
        filename = Path(__file__).resolve().parents[3] / "src/main/resources/org/jlinalg/omics/nfcore-epigenomics121-oci/prepare_oci.py"
    spec = importlib.util.spec_from_file_location("omicsmatic_original_oci", filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fetch(url, path, expected, size, allowed):
    if not path.exists():
        if not allowed:
            raise FileNotFoundError("Supply the original cached file or enable --allow-download: " + path.name)
        with tempfile.NamedTemporaryFile(dir=path.parent) as stream:
            subprocess.run(["curl", "-fsSL", "--retry", "3", "--max-time", "900", "-H",
                            "Accept: application/vnd.docker.distribution.manifest.v2+json", url, "-o", stream.name], check=True)
            if api.digest(Path(stream.name)) != expected:
                raise ValueError("Downloaded SHA-256 differs: " + url)
            os.link(stream.name, path)
    if api.digest(path) != expected or (size is not None and path.stat().st_size != size):
        raise ValueError("Cached artifact failed verification: " + path.name)
    return path


def setup(args):
    if not args.allow_install:
        raise FileNotFoundError("Enable --allow-install for a new private runtime, or use --verify on an existing one.")
    args.cache.mkdir(parents=True, exist_ok=True)
    archive = fetch("https://codeload.github.com/asntech/intervene/tar.gz/" + COMMIT,
                    args.cache / ARCHIVE, ARCHIVE, None, args.allow_download)
    manifest = json.loads(fetch(REGISTRY + "manifests/sha256:" + MANIFEST, args.cache / MANIFEST, MANIFEST,
                                None, args.allow_download).read_bytes())
    descriptors = [manifest["config"], *manifest["layers"]]
    for desc in descriptors:
        digest = desc["digest"].split(":")[1]
        fetch(REGISTRY + "blobs/" + desc["digest"], args.cache / digest, digest, desc["size"], args.allow_download)
    args.prefix.mkdir(parents=True, exist_ok=False)
    prefix = args.prefix
    with tempfile.TemporaryDirectory(prefix="intervene-prepare-", dir=args.cache) as temporary:
        temp = Path(temporary)
        support_from = args.support_from
        if support_from is None:
            support_from = temp / "support"
            for name, expected in api.DEBS.items():
                deb = fetch("https://archive.ubuntu.com/ubuntu/" + name, args.cache / Path(name).name,
                            expected, None, args.allow_download)
                subprocess.run(["dpkg-deb", "-x", str(deb), str(support_from)], check=True)
        (prefix / "support").mkdir()
        for name, (relative, digest) in SUPPORT.items():
            original = support_from / relative
            if api.digest(original) != digest:
                raise ValueError("Unqualified OCI helper " + name)
            shutil.copy2(original, prefix / "support" / name)
        layout = temp / "layout"
        blobs = layout / "blobs/sha256"
        blobs.mkdir(parents=True)
        entries = []
        for i, descriptor in enumerate(descriptors):
            d = descriptor["digest"][7:]
            if not (blobs / d).is_file():
                os.link(args.cache / d, blobs / d)
            kind = "config.v1+json" if i == 0 else "layer.v1.tar+gzip"
            entries.append({**descriptor, "mediaType": "application/vnd.oci.image." + kind})
        media = "application/vnd.oci.image.manifest.v1+json"
        local = json.dumps({"schemaVersion": 2, "mediaType": media, "config": entries[0], "layers": entries[1:]},
                           separators=(",", ":")).encode()
        sha = hashlib.sha256(local).hexdigest()
        (blobs / sha).write_bytes(local)
        (layout / "oci-layout").write_text('{"imageLayoutVersion":"1.0.0"}')
        (layout / "index.json").write_text(json.dumps({"schemaVersion": 2, "manifests": [
            {"mediaType": media, "size": len(local), "digest": "sha256:" + sha,
             "annotations": {"org.opencontainers.image.ref.name": "intervene"}}]}))
        subprocess.run([str(prefix / "support/umoci"), "unpack", "--rootless", "--image", str(layout) + ":intervene",
                        str(prefix / "image")], check=True)
        with tarfile.open(archive) as tar:
            tar.extractall(temp / "source", filter="data")
        source = temp / "source" / ("intervene-" + COMMIT)
        shutil.copytree(source, prefix / "source", symlinks=True)
    (prefix / "bin").mkdir()
    for name in ("intervene", "intervene-tag", "exec"):
        dest = prefix / "bin" / name
        shutil.copyfile(Path(__file__).with_name("original_exec.py"), dest)
        dest.chmod(0o755)


def qualify(prefix):
    expected = api.digest(Path(__file__).with_name("original_exec.py"))
    for tool in ("intervene", "intervene-tag", "exec"):
        if api.digest(prefix / "bin" / tool) != expected:
            raise ValueError("Unqualified launcher " + tool)
    for name, (_, digest) in SUPPORT.items():
        if api.digest(prefix / "support" / name) != digest:
            raise ValueError("OCI helper changed: " + name)
    rootfs = api.Fingerprint()
    entries = api.inventory(prefix, rootfs)
    source = {}
    for path in sorted((prefix / "source").rglob("*")):
        if path.is_file():
            source[path.relative_to(prefix / "source").as_posix()] = api.digest(path)
    packages = []
    for path in sorted((prefix / "image/rootfs/usr/local/conda-meta").glob("*.json")):
        j = json.loads(path.read_bytes())
        packages.append({k: j.get(k) for k in ("name", "version", "build", "channel", "url", "md5", "sha256")})
    versions = {}
    for tool in ("intervene", "intervene-tag"):
        cmd = subprocess.run([str(prefix / "bin" / tool), "--version"], capture_output=True, text=True, check=True, timeout=90)
        versions[tool] = (cmd.stdout + cmd.stderr).strip()
        if versions[tool] != "intervene version 0.6.5":
            raise ValueError("Original edition changed")
    return {"schema_version": 1, "version": "0.6.5", "tag_commit": COMMIT, "tag_archive_sha256": ARCHIVE,
            "original_oci_manifest_sha256": MANIFEST, "oci_tag": "quay.io/biocontainers/intervene:0.6.5--pyh3252c3a_1",
            "original_rootfs_entries": entries, "original_rootfs_inventory_sha256": rootfs.sha256.hexdigest(),
            "source_files": len(source), "source_tree_sha256": hashlib.sha256(json.dumps(source, sort_keys=True).encode()).hexdigest(),
            "launcher_sha256": expected, "version_checks": versions, "packages": packages, "support": SUPPORT}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--support-from", type=Path)
    parser.add_argument("--allow-install", action="store_true")
    parser.add_argument("--allow-download", action="store_true")
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--expected", type=Path, help="Require complete agreement with the published RUNTIME.json")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        api = common()
        if platform.system() != "Linux" or platform.machine() != "x86_64":
            raise FileNotFoundError("Use a compatible Linux x86_64 host with ordinary PRoot execution permission.")
        if not args.verify:
            if args.cache is None:
                raise FileNotFoundError("Supply a private --cache directory for setup.")
            setup(args)
        data = qualify(args.prefix.resolve())
        if args.expected and json.loads(args.expected.read_bytes()) != json.loads(json.dumps(data)):
            raise ValueError("The complete original root filesystem, source or package inventory differs from the qualified runtime.")
        with args.out.open("x") as stream:
            json.dump(data, stream, indent=2)
            stream.write("\n")
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        missing = isinstance(error, (FileNotFoundError, PermissionError))
        sys.exit((print(("SKIP3: original runtime unavailable. " if missing else "FAIL2: original runtime verification failed. ")
                        + str(error) + " Supply the pinned dependencies or a fresh compatible setup and retry before using results.",
                        file=sys.stderr) or (3 if missing else 2)))
