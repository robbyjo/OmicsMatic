"""Stream pinned server-side references to Java. No input sample leaves this machine."""
import argparse
import csv
import errno
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import urllib.request

ROOT = "https://igm-public-dropbox.s3.amazonaws.com/snvstory/resource_dir/"


def transfer(row, dest):
    size = int(row["bytes"])
    md = hashlib.sha256()
    chunk = 16 * 1024 * 1024
    print("Reading", row["path"], size, "bytes", file=sys.stderr, flush=True)
    for start in range(0, size, chunk):
        end = min(start + chunk, size)
        request = urllib.request.Request(ROOT + row["path"], headers={"Range": f"bytes={start}-{end-1}"})
        for attempt in range(3):
            try:
                with urllib.request.urlopen(request, timeout=120) as r:
                    data = r.read(end - start + 1)
                    if r.status != 206 or len(data) != end - start:
                        raise IOError("Incomplete model range")
                break
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(2)
        md.update(data)
        dest.write(data)
    dest.flush()
    if md.hexdigest() != row["sha256"]:
        raise ValueError("Reference SHA-256 changed. Check the upstream release.")


def run(args):
    command = [args.java, "-jar", args.jar, "snvstory"]
    shared = ["--models", args.models, "--build", args.build, "--no-log", "--no-config"]
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)/"refs"
        code = subprocess.call(command+["references", "--out", root, *shared])
        if code:
            return code
        with (root/"references.tsv").open(encoding="utf8", newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
    pins = json.loads(Path(__file__).with_name("resources.json").read_text())
    known = {p["path"]:(int(p["bytes"]),p["sha256"]) for p in pins}
    for row in rows:
        if known.get(row["path"]) != (int(row["bytes"]),row["sha256"]):
            raise ValueError("Use the matching resource manifest for this JAR.")
    print("Streaming",sum(int(r["bytes"]) for r in rows),"bytes",file=sys.stderr,flush=True)
    options = ["--input", args.input, "--resources", "-", "--xgb-input", args.xgb_input, "--out", args.out]
    if args.sample:
        options += ["--sample", args.sample]
    with subprocess.Popen(command+["predict",*options,*shared],stdin=subprocess.PIPE) as child:
        try:
            with child.stdin:
                for row in rows:
                    if child.poll() is not None:
                        return child.returncode
                    transfer(row,child.stdin)
        except OSError as exc:
            # On Windows a write to a closed child pipe may raise EINVAL.
            # Preserve the CLI's diagnostic and exit code, including SKIP3.
            if isinstance(exc, BrokenPipeError) or (sys.platform == "win32" and exc.errno == errno.EINVAL):
                code = child.wait()
                if code in (2, 3):
                    return code
            raise
        return child.wait()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "input", "out"):
        parser.add_argument("--"+name, required=True, type=Path)
    parser.add_argument("--sample")
    parser.add_argument("--models",choices=("continental","gnomad","all"),required=True)
    parser.add_argument("--build",choices=("37","38"),required=True)
    parser.add_argument("--xgb-input",choices=("int64","int32"),default="int64")
    options = parser.parse_args()
    if not options.jar.is_file():
        print("SKIP3. Restore the executable JAR and retry.", file=sys.stderr)
        sys.exit(3)
    try:
        sys.exit(run(options))
    except FileNotFoundError:
        print("SKIP3. Check --java and the bundled reference manifest.", file=sys.stderr)
        sys.exit(3)
    except (ValueError,OSError) as exc:
        print(f"FAIL2. {exc} Check network access and pins or restore a verified local resource_dir. "
              "Retry in a fresh output folder.",file=sys.stderr)
        sys.exit(2)
