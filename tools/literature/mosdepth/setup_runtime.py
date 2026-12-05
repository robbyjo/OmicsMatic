"""Install or probe an official x86-64 Linux mosdepth release without changing system software."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

ASSETS = json.loads(Path(__file__).with_name("sources.json").read_text())
COMMITS = {"0.3.3": "be00d6fb24b0db0c653aa492b7702b7540f587ce",
           "0.3.5": "1bfeaa2891af6ce976e389ffb86bfe4112cb4215",
           "0.3.11": "e065a5f38ad6ff6c612a63d32f82fcfb6c00915d"}


def checked(path, pin):
    if not path.is_file() or path.is_symlink() or path.stat().st_size != pin["bytes"]:
        raise ValueError("Missing or incorrect file size for " + str(path))
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    if h.hexdigest() != pin["sha256"]:
        raise ValueError("SHA-256 mismatch for " + str(path))


def probe(home, version):
    exe = home / "bin/mosdepth"
    pin = ASSETS[version + "-mosdepth"]
    checked(exe, pin)
    banner = subprocess.check_output([exe, "--version"], text=True, timeout=30).strip()
    if banner != "mosdepth " + version:
        raise ValueError("Unexpected version banner: " + banner)
    return {"release": version, "commit": COMMITS[version], "binary_sha256": pin["sha256"], "version_banner": banner}


def setup(args):
    if platform.system() != "Linux" or platform.machine() not in ("x86_64", "amd64"):
        raise FileNotFoundError("Use the authorized x86-64 Linux host for this official binary.")
    home = (args.home or Path.home()/".local/opt/omicsmatic/mosdepth"/args.version).absolute()
    if home.is_symlink():
        raise ValueError("Choose an installation directory without a symlink at the target.")
    if home.exists():
        return probe(home, args.version)
    if not args.install:
        raise FileNotFoundError("Install with --install --download or --install --file <restored executable>.")
    if bool(args.file) == args.download:
        raise ValueError("Select one of --file or --download.")
    home.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=home.parent, prefix=".mosdepth-") as tmp:
        stage = Path(tmp)/"runtime"
        (stage/"bin").mkdir(parents=True)
        exe = stage/"bin/mosdepth"
        pin = ASSETS[args.version+"-mosdepth"]
        if args.file:
            checked(args.file, pin)
            shutil.copyfile(args.file, exe)
        else:
            with urlopen(pin["source"], timeout=120) as src, exe.open("xb") as dst:
                shutil.copyfileobj(src, dst)
        exe.chmod(0o755)
        info = probe(stage, args.version)
        (stage/"RUNTIME.json").write_text(json.dumps(info, indent=2)+"\n")
        try:
            stage.rename(home)
        except OSError:
            if not home.is_dir():
                raise
            return probe(home, args.version)
    return info


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--version", choices=COMMITS, required=True)
    ap.add_argument("--home", type=Path)
    ap.add_argument("--install", action="store_true")
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--file", type=Path)
    try:
        print(json.dumps(setup(ap.parse_args()), indent=2))
    except FileNotFoundError as exc:
        print("SKIP3: "+str(exc), file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        print("FAIL2: "+str(exc), file=sys.stderr)
        sys.exit(2)
