"""Install source-locked SeSAMe packages into a user-selected R library."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--library", required=True, type=Path)
args = parser.parse_args()
library = args.library.resolve()
lock = Path(__file__).resolve().parents[3] / "docs/literature/sesame-studies/PACKAGE-LOCK.json"
library.mkdir(parents=True, exist_ok=True)
env = dict(os.environ, R_LIBS_USER=str(library))
with TemporaryDirectory() as tmp:
    for name, item in json.loads(lock.read_text()).items():
        with urlopen(item["url"], timeout=90) as response:
            data = response.read()
        if len(data) != item["bytes"] or hashlib.sha256(data).hexdigest() != item["sha256"]:
            raise SystemExit("ERROR. Source archive differs for " + name)
        archive = Path(tmp) / (name + ".tar.gz")
        archive.write_bytes(data)
        subprocess.run(["R","CMD","INSTALL","-l",str(library),str(archive)],env=env,check=True)
subprocess.run(["Rscript","--vanilla","-e",
    'library(sesame); stopifnot(as.character(packageVersion("sesame"))=="1.12.9",as.character(packageVersion("sesameData"))=="1.12.0")'],
    env=env, check=True)
