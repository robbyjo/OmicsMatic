#!/usr/bin/env python3
"""Download the unmodified 2016 SourceForge binary into a privately chosen file."""
import argparse
import hashlib
import os
from pathlib import Path
import sys
import tempfile
import urllib.error
import urllib.request

URL = "https://downloads.sourceforge.net/project/aracne-ap/Aracne.jar"
LICENSE = "https://sourceforge.net/p/aracne-ap/wiki/Home/#license"
SIZE = 3_184_968
SHA256 = "7fefa7ff7b908decfba46a0c1517f709cb1a7494b287afab85d7da758f2da5d1"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="New private file, e.g. /private/path/Aracne.jar")
    parser.add_argument("--accept-private-academic-terms", action="store_true",
                        help="I satisfy the nonprofit eligibility requirement and accept the upstream terms at " + LICENSE)
    args = parser.parse_args()
    if not args.accept_private_academic_terms:
        print("SKIP3. Read the license, establish eligibility and accept its private academic terms before downloading. " + LICENSE, file=sys.stderr)
        return 3
    dst = args.out.absolute()
    tmp = None
    try:
        if dst.exists() or dst.is_symlink():
            raise FileExistsError("Destination already exists: " + str(dst))
        if not dst.parent.is_dir():
            raise FileNotFoundError("Create the private parent directory first: " + str(dst.parent))
        request = urllib.request.Request(URL, headers={"User-Agent": "OmicsMatic-academic-runtime"})
        with tempfile.NamedTemporaryFile(dir=dst.parent, delete=False) as f:
            tmp = Path(f.name)
            digest = hashlib.sha256()
            length = 0
            with urllib.request.urlopen(request, timeout=60) as src:
                while block := src.read(1 << 17):
                    length += len(block)
                    if length > SIZE:
                        raise ValueError("Response exceeds the verified release size")
                    digest.update(block)
                    f.write(block)
        if length != SIZE or digest.hexdigest() != SHA256:
            raise ValueError("Release byte count or SHA-256 differs from the verified 2016-04-01 archive")
        os.link(tmp, dst)  # New destination only; same-volume private file, with no overwrite.
        print(f"Installed verified ARACNe-AP at {dst}\nSHA-256 {SHA256}\nSupply Java 8 with --java8 and this file with --jar.")
        return 0
    except (OSError, urllib.error.URLError) as error:
        print(f"SKIP3. {error}. Use a private writable directory and the official source or provide your existing verified JAR.", file=sys.stderr)
        return 3
    except ValueError as error:
        print(f"FAIL2. {error}. Check the release at {URL} before retrying.", file=sys.stderr)
        return 2
    finally:
        if tmp is not None:
            tmp.unlink(missing_ok=True)


if __name__ == "__main__":
    sys.exit(main())
