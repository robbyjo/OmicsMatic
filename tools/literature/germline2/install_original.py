"""Install the official GERMLINE2 v1.0 release binaries in a new Linux directory."""
import argparse
import hashlib
import platform
from pathlib import Path
import subprocess
import urllib.request

COMMIT = "502d2bde29a0f747ecee86d667cfa24c423043a1"
ROOT = "https://raw.githubusercontent.com/gusevlab/germline2/" + COMMIT + "/"
FILES = {
    "LICENSE": "3188e1823e50d6ddc84b2daf25055601761e79f3d3d5fc7590804bc9d22a4539",
    "g2": "c70e89cee268b295cfdd53a435269a4dc61de691848c38d5d18d600f4606af42",
    "parse_bmatch": "643b3adc2c90f26f4e6e0e9a42262b46f7e292b6bf2d801b5817ebbbdeac170d",
}


def install(directory):
    if platform.system()!="Linux" or platform.machine().lower() not in ("x86_64","amd64"):
        raise SystemExit("SKIP3. The published binaries require Linux x86-64. Use an existing Linux host, or build the tagged source and supply --g2 and --parser.")
    directory.mkdir(parents=True,exist_ok=False)
    created = []
    try:
        for name, expected in FILES.items():
            with urllib.request.urlopen(ROOT+name,timeout=90) as source:
                data=source.read()
            if hashlib.sha256(data).hexdigest()!=expected:
                raise ValueError("Upstream checksum differs for "+name)
            target=directory/name
            with target.open("xb") as out:
                created.append(target)
                out.write(data)
            target.chmod(0o644 if name=="LICENSE" else 0o755)
        for name, marker in (("g2","Usage: g2"),("parse_bmatch","[BMATCH FILE]")):
            probe=subprocess.run([str((directory/name).resolve())],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                                 timeout=20,check=True,text=True)
            if marker not in probe.stdout:
                raise RuntimeError("Unexpected release help for "+name)
    except BaseException:
        for f in created:
            f.unlink()
        directory.rmdir()
        raise
    print("GERMLINE2 v1.0 installed with its MIT license in",directory.resolve())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("new_directory",type=Path)
    install(p.parse_args().new_directory)
