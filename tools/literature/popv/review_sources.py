"""Retrieve exact public software, ontology and three nonhuman Tabula Muris releases."""
import concurrent.futures
import hashlib
import json
from pathlib import Path
import urllib.request
import zipfile

ORGANS={"Spleen":"56561cb5aa9388a1517dd13a47b329854f8ee4fe","Lung":"d86a573352dc385ffe071dec578270bc5134843c",
        "Bone_Marrow":"e7222fdba8cba0a2647ccf50f0f2fdb303db69e5"}
ORIGINAL="1aed0ffaf2464b1af7e2abd508e4f144262ed82a"


def obtain(root):
    refs=root/"refs"; refs.mkdir(exist_ok=True,parents=True)
    objects={}
    def fetch(rel,url):
        f=refs/rel; f.parent.mkdir(exist_ok=True,parents=True)
        if not f.exists():
            with urllib.request.urlopen(url,timeout=90) as response:f.write_bytes(response.read())
        with f.open("rb") as h: digest=hashlib.file_digest(h,"sha256").hexdigest()
        objects[rel]=dict(source=url,bytes=f.stat().st_size,sha256=digest)
        return f
    jobs=[]
    for organ,rev in ORGANS.items():
        base=f"https://huggingface.co/popV/tabula_muris_{organ}_Smart-seq2/resolve/{rev}/"
        for name in ("minified_ref_adata.h5ad","popv_output/predictions.csv","metadata.json","README.md","accuracies.json"):
            jobs.append((organ+"/"+name.rsplit("/",1)[-1],base+name))
    jobs.append(("cl.obo","https://raw.githubusercontent.com/YosefLab/popV/"+ORIGINAL+"/ontology/cl.obo"))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(lambda pair:fetch(*pair),jobs))
    for name,ver in (("popv","0.2.2"),("networkx","3.1"),("obonet","1.0.0"),("anndata","0.8.0"),("natsort","8.3.1")):
        url=f"https://pypi.org/pypi/{name}/{ver}/json"
        with urllib.request.urlopen(url) as f: release=json.load(f)
        (wheel,)=[w for w in release["urls"] if w["filename"].endswith(".whl")]
        path=fetch(wheel["filename"],wheel["url"])
        assert objects[wheel["filename"]]["sha256"]==wheel["digests"]["sha256"]
        with zipfile.ZipFile(path) as archive:
            for entry in archive.namelist():
                if entry.endswith("/"): continue
                p=root/"work"/"vendor"/entry
                assert (root/"work"/"vendor") in p.resolve().parents
                p.parent.mkdir(exist_ok=True,parents=True); p.write_bytes(archive.read(entry))
    for path in ("popv/_utils.py","popv/reproducibility/_accuracy.py"):
        with urllib.request.urlopen("https://raw.githubusercontent.com/YosefLab/popV/"+ORIGINAL+"/"+path) as f:
            assert f.read()==(root/"work/vendor"/path).read_bytes()
    for organ in ORGANS:
        assert json.loads((refs/organ/"metadata.json").read_text())["organism"]=="Mus musculus"
        assert "popV:0.6.0" in (refs/organ/"README.md").read_text()
    (root/"source-inventory.json").write_text(json.dumps(objects,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    import sys
    obtain(Path(sys.argv[1]).resolve())
