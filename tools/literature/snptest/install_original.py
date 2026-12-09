#!/usr/bin/env python3
"""Install an independently licensed, hash-pinned private Oxford SNPTEST 2.5.6 distribution."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import shutil
import sys
import tarfile
import tempfile
import urllib.request

NAME = "snptest_v2.5.6_CentOS_Linux7.8-x86_64_dynamic.tgz"
URL = "https://www.chg.ox.ac.uk/~gav/resources/" + NAME
EXE = "snptest_v2.5.6"
ARCHIVE = "c2c829def961dd2f6377c388d8aa22cab17945961c47e39c4a94493466c0a52e"
EXE_SHA = "fe687e940d66022b8846fcc102a2d34cc4307e83caa6d4783fb75e643b2cd859"
LICENSE = "b37e95a7d7da476d36e1e411da303a1156e3de4390cd5067ad0906012b3bc420"
IMAGE = "sickleinafrica/snptest"
MANIFEST = "sha256:177569c21a1d8aa3a2d97c30481ef2e52d7ba9cdd8c593335a1d63f15b6d5a01"
LAYER = "sha256:1a7119340fc4985fe4440b88067ef45b9ded9366b762620f87d8e15db487e006"


def checked(data, digest, size):
    if len(data) != size or hashlib.sha256(data).hexdigest() != digest.removeprefix("sha256:"):
        raise ValueError("Size or SHA-256 differs from the pinned Oxford release or its archival source")
    return data


def fetch(url, limit, headers=None):
    req = urllib.request.Request(url, headers={"User-Agent":"OmicsMatic-academic-runtime", **(headers or {})})
    with urllib.request.urlopen(req, timeout=60) as response:
        data = response.read(limit+1)
    if len(data) > limit:
        raise ValueError("Response is larger than the expected source")
    return data


def archived():
    token = json.loads(fetch("https://auth.docker.io/token?service=registry.docker.io&scope=repository:"+IMAGE+":pull", 100000))["token"]
    hdr = {"Authorization":"Bearer "+token, "Accept":"application/vnd.docker.distribution.manifest.v2+json"}
    base = "https://registry-1.docker.io/v2/"+IMAGE+"/"
    manifest = fetch(base+"manifests/"+MANIFEST, 100000, hdr)
    if "sha256:"+hashlib.sha256(manifest).hexdigest() != MANIFEST:
        raise ValueError("Unexpected archival manifest")
    layer, = [v for v in json.loads(manifest)["layers"] if v["digest"] == LAYER]
    data = checked(fetch(base+"blobs/"+LAYER, 9120109, hdr), LAYER, layer["size"])
    with tarfile.open(fileobj=io.BytesIO(data),mode="r:gz") as t:
        member, = [x for x in t.getmembers() if x.name == NAME and x.isfile()]
        return t.extractfile(member).read()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True, help="New private installation directory")
    source = p.add_mutually_exclusive_group()
    source.add_argument("--archive", type=Path, help="Existing unmodified Oxford tarball")
    source.add_argument("--academic-archive", action="store_true", help="Use the pinned public archival copy of the original Oxford tarball")
    p.add_argument("--accept-private-academic-terms", action="store_true",
                   help="I am authorized and accept the bundled Oxford Genetics Software Suite noncommercial academic terms")
    a = p.parse_args()
    if not a.accept_private_academic_terms:
        print("SKIP3. Review the Oxford SNPTEST license and obtain permission before installation. See docs/literature/snptest/ORIGINAL.md.",file=sys.stderr)
        return 3
    dest = a.out.absolute()
    try:
        if dest.exists() or dest.is_symlink():
            raise FileExistsError("Choose a new destination")
        if not dest.parent.is_dir():
            raise FileNotFoundError("Create the private parent directory")
        if a.archive:
            if a.archive.stat().st_size != 9127193:
                raise ValueError("The supplied archive differs from the verified size")
            data = a.archive.read_bytes()
        elif a.academic_archive:
            data = archived()
        else:
            data = fetch(URL, 9127193)
        checked(data, ARCHIVE, 9127193)
        with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
            stage = Path(tmp)/"distribution"
            stage.mkdir(mode=0o700)
            with tarfile.open(fileobj=io.BytesIO(data),mode="r:gz") as t:
                for m in t.getmembers():
                    if not m.isfile():
                        continue
                    relative = Path(*Path(m.name).parts[1:])
                    if relative not in (Path("LICENCE"),Path(EXE)) and relative.parent != Path("example"):
                        continue
                    if len(relative.parts)>2 or relative.is_absolute() or ".." in relative.parts:
                        raise ValueError("Unexpected archive member path")
                    target = stage/relative
                    target.parent.mkdir(mode=0o700, exist_ok=True)
                    with target.open("xb") as out, t.extractfile(m) as src:
                        shutil.copyfileobj(src,out)
                    target.chmod(0o700 if relative == Path(EXE) else 0o600)
            checked((stage/EXE).read_bytes(), EXE_SHA, 5379504)
            checked((stage/"LICENCE").read_bytes(), LICENSE, 2939)
            dest.mkdir(mode=0o700)
            try:
                stage.rename(dest/"distribution")
            except OSError:
                dest.rmdir()
                raise
        print(f"Installed verified private SNPTEST 2.5.6 at {dest/'distribution'/EXE}\nUse this file with --snptest or SNPTEST_BIN.")
        return 0
    except (OSError,KeyError) as e:
        print(f"SKIP3. {e}. Supply a verified --archive or use --academic-archive if Oxford's download is unavailable. Choose a new private writable path.",file=sys.stderr)
        return 3
    except (ValueError,tarfile.TarError) as e:
        print(f"FAIL2. {e}. Verify the original archive and retry with a fresh directory.",file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
