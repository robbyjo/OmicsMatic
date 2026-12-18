"""Install an unmodified private Bgi-LUSH subset only when use is permitted."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile
import urllib.error
import urllib.request


def install(args):
    files = json.loads(Path(__file__).with_name("sources.json").read_text())["upstream"]
    if args.out.exists() or args.out.is_symlink():
        raise ValueError("Use a new private directory")
    if not args.noncommercial:
        raise PermissionError("Review the Bgi-LUSH license first. Use --noncommercial only if permitted")
    with tempfile.TemporaryDirectory(dir=args.out.parent) as folder:
        tree = Path(folder) / "runtime"
        tree.mkdir(mode=0o700)
        for name, pin in files["files"].items():
            if name.startswith("example_data/") and not args.controls:
                continue
            target = tree / name
            target.parent.mkdir(parents=True, exist_ok=True)
            source = ((args.source / name).open("rb") if args.source else
                      urllib.request.urlopen(files["base"] + name, timeout=120))
            with source, target.open("xb") as stream:
                shutil.copyfileobj(source, stream)
            with target.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            if target.stat().st_size != pin["bytes"] or digest != pin["sha256"]:
                raise ValueError("Wrong release or incomplete file " + name)
            target.chmod(0o700 if target.name in ("lush_hc", "lush_genotypegvcfs") else 0o600)
        if args.out.exists() or args.out.is_symlink():
            raise ValueError("Destination already exists")
        tree.rename(args.out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--source", type=Path, help="Use a local release instead of downloading")
    parser.add_argument("--noncommercial", action="store_true")
    parser.add_argument("--controls", action="store_true", help="Include upstream example files")
    try:
        install(parser.parse_args())
    except (PermissionError, FileNotFoundError, TimeoutError, urllib.error.URLError) as exc:
        sys.exit(print("SKIP3. Check permissions and release availability or skip.", exc, file=sys.stderr) or 3)
    except (OSError, ValueError) as exc:
        sys.exit(print("FAIL2. Check the pinned release and destination.", exc, file=sys.stderr) or 2)
