"""Pin public open reference inputs and original Python source wheels, verifying each generation."""
import concurrent.futures
import hashlib
import json
import subprocess
import sys
import urllib.request
from pathlib import Path

root = Path(sys.argv[1]).resolve()
bucket = "gs://fhs-data/joehanes/omicsmatic/references/seaborn/original"
items = []
for wheel in sorted(root.glob("wheels/seaborn-*.whl")):
    version = wheel.name.split("-")[1]
    info = json.load(urllib.request.urlopen("https://pypi.org/pypi/seaborn/%s/json" % version))
    entry, = [x for x in info["urls"] if x["filename"] == wheel.name]
    assert entry["digests"]["sha256"] == hashlib.sha256(wheel.read_bytes()).hexdigest()
    items.append((wheel, entry["url"], bucket + "/" + wheel.name, None))
items.append((root / "refs/penguins.csv",
              "https://raw.githubusercontent.com/allisonhorst/palmerpenguins/8957207b78d6ccd1b4654a9dd9c9041b657478ab/inst/extdata/penguins.csv",
              bucket + "/palmerpenguins-8957207/penguins.csv", None))
items.append((root / "refs/pasilla_gene_counts.tsv",
              "https://raw.githubusercontent.com/bioc/pasilla/748200e03ebbf3cd21ee282c3d774add6fa06e3b/inst/extdata/pasilla_gene_counts.tsv",
              "gs://fhs-data/joehanes/omicsmatic/references/ashr/2.2-63/refs/pasilla_gene_counts.tsv", "1796650565792398"))

def verify(item):
    path, url, uri, known_generation = item
    if not known_generation:
        subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri], check=False)
    obj = json.loads(subprocess.check_output(["gcloud", "storage", "objects", "describe", uri + ("#" + known_generation if known_generation else ""), "--format=json"]))
    gen = str(obj["generation"])
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    pinned = uri + "#" + gen
    with subprocess.Popen(["gcloud", "storage", "cat", pinned], stdout=subprocess.PIPE) as p:
        assert hashlib.file_digest(p.stdout, "sha256").hexdigest() == digest and p.wait() == 0
    assert int(obj["size"]) == path.stat().st_size
    return dict(path=str(path.relative_to(root)), source=url, bytes=path.stat().st_size, sha256=digest,
                generation=gen, crc32c=obj.get("crc32c_hash") or obj["crc32c"], uri=uri,
                full_generation_readback=True, restore=["gcloud", "storage", "cp", pinned, str(path.relative_to(root))])

with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
    objects = list(pool.map(verify, items))
(root / "ORIGINAL-REFERENCES.json").write_text(json.dumps({"status": "PASS", "objects": objects}, indent=2) + "\n")
