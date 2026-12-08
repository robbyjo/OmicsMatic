"""Describe the original 3.5.0 environment and exact installation inputs."""
import hashlib,json,subprocess,sys
from pathlib import Path

COMMIT = "8ed062d16e4724aae38a1806cc1ba7d6055b6be7"
SOURCE = "https://codeload.github.com/ablab/IsoQuant/tar.gz/" + COMMIT
RUNTIME = Path.home()/".local/opt/omicsmatic/isoquant/3.5.0"

def sha(path):
    with Path(path).open("rb") as source:
        return hashlib.file_digest(source,"sha256").hexdigest()

def save(path,obj):
    Path(path).write_text(json.dumps(obj,indent=2,sort_keys=True)+"\n")

def output(cmd):
    return subprocess.check_output(list(map(str,cmd)),text=True).strip()

if __name__=="__main__":
    root=Path(sys.argv[1]).resolve()
    r=RUNTIME
    assert output([r/"bin/isoquant","--version"])=="IsoQuant 3.5.0"
    py=r/"venv/bin/python"
    packages=json.loads(output([py,"-m","pip","list","--format=json"]))
    save(root/"ORIGINAL-RUNTIME.json",dict(status="PASS",release="3.5.0",commit=COMMIT,source=SOURCE,
        source_archive_sha256=sha(root/"isoquant-3.5.0.tar.gz"),license="GNU General Public License version 2",license_sha256=sha(r/"source/LICENSE"),
        python=output([py,"--version"]),python_distributions=sorted(x["name"]+"=="+x["version"] for x in packages),
        entry_point_sha256=sha(r/"source/isoquant.py"),minimap2=output([r/"bin/minimap2","--version"]),
        minimap2_sha256=sha(r/"bin/minimap2"),samtools=output(["samtools","--version-only"]),bedtools=output(["bedtools","--version"]),
        launcher="$HOME/.local/opt/omicsmatic/isoquant/3.5.0/bin/isoquant"))
