"""Match the exact original plotting implementation in each installed wheel to its tagged commit."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen
import hashlib
import io
import json
import sys
import tarfile
import zipfile

root=Path(sys.argv[1]).resolve()
pins={"0.11.1":"96a5350005d07bcd84316dfe8a8d2032f90a647b","0.11.2":"703259f2dca711205f81d2d8f9e3fa45774eb0da",
      "0.12.2":"55a328ba4301f429aa454f5824861323caf91cd0"}
def verify(item):
    version,commit=item
    url="https://codeload.github.com/mwaskom/seaborn/tar.gz/"+commit
    archive=tarfile.open(fileobj=io.BytesIO(urlopen(url,timeout=90).read()),mode="r:gz")
    source_prefix=archive.getnames()[0]+"/"
    wheel,=root.glob("wheels/seaborn-"+version+"-*.whl")
    with zipfile.ZipFile(wheel) as z:
        files=sorted(n for n in z.namelist() if n.startswith("seaborn/") and n.endswith(".py") and "/tests/" not in n)
        verified={}
        release_only, changed = {}, {}
        upstream = set(archive.getnames())
        for name in files:
            content = z.read(name)
            fingerprint = hashlib.sha256(content).hexdigest()
            if source_prefix+name not in upstream:
                release_only[name] = fingerprint
                continue
            tracked = archive.extractfile(source_prefix+name).read()
            if tracked != content:
                changed[name] = {"wheel_sha256":fingerprint,"tag_sha256":hashlib.sha256(tracked).hexdigest()}
            else:
                verified[name] = fingerprint
        expected = ["algorithms","axisgrid","distributions","matrix","regression","relational","_statistics"]
        for module in expected:
            assert "seaborn/"+module+".py" in verified, (version,module,changed)

        lic,=[n for n in z.namelist() if ".dist-info/LICENSE" in n]
        licensed=z.read(lic)
        for word in [b"Redistribution and use",b"Neither the name",b"THIS SOFTWARE IS PROVIDED"]:
            assert word in licensed
        return {"release":version,"commit":commit,"repository":"https://github.com/mwaskom/seaborn",
                "source":url,"license":"BSD-3-Clause","license_sha256":hashlib.sha256(licensed).hexdigest(),
                "wheel":wheel.name,"wheel_sha256":hashlib.sha256(wheel.read_bytes()).hexdigest(),
                "byte_identical_runtime_modules":verified,"wheel_only_python_modules":release_only,"other_byte_differences":changed}
with ThreadPoolExecutor(3) as p:
    releases=list(p.map(verify,pins.items()))
(root/"ORIGINAL-SOURCE.json").write_text(json.dumps({"status":"PASS","releases":releases},indent=2)+"\n")
