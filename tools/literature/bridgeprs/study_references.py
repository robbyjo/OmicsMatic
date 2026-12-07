"""Restore the public BridgePRS paper, deposited model weights and Phase 3 chr22 reference."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import sys
import time
from urllib.error import HTTPError, URLError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cellect"))
from archive_references import Storage

COMMIT = "a21b660fe64cbc6d12a92cf460dee34efd2fb8bf"
TREE = f"https://api.github.com/repos/clivehoggart/BridgePRS_data/git/trees/{COMMIT}?recursive=1"
RAW = f"https://raw.githubusercontent.com/clivehoggart/BridgePRS_data/{COMMIT}/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10786716.1/"
PHASE3 = "https://1000genomes.s3.amazonaws.com/release/20130502/"
VCF = "ALL.chr22.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz"
PANEL = "integrated_call_samples_v3.20130502.ALL.panel"
BUCKET = "fhs-data"
PREFIX = "joehanes/omicsmatic/references/bridgeprs/p076-study-v1/"


def fetch(path, url, size=None, blob=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        partial = path.with_suffix(path.suffix + ".partial")
        for i in range(6):
            try:
                with urlopen(Request(url, headers={"User-Agent": "OmicsMatic-study"}), timeout=180) as src, partial.open("wb") as dest:
                    shutil.copyfileobj(src, dest, length=1024 * 1024)
                if size is not None and partial.stat().st_size != size:
                    raise ValueError(f"Downloaded size mismatch: {path.name}")
                partial.replace(path)
                break
            except (HTTPError, URLError, TimeoutError):
                if i == 5:
                    raise
                time.sleep(2**i)
    raw = path.read_bytes()
    if size is not None and len(raw) != size:
        raise ValueError(f"Input size mismatch: {path.name}")
    if blob and hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest() != blob:
        raise ValueError(f"Git source blob mismatch: {path.name}")
    return raw


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    tree = json.loads(fetch(args.refs / "tree.json", TREE))
    if tree["truncated"]:
        raise ValueError("Incomplete Git tree")
    extras = {"README.md", "biome_scripts/plink_score.sh", "biome_scripts/biome_var_explained.R", "biome_scripts/biome_var_explained_bbj.R",
              "eas_scripts/BridgePRS_BBJ.sh", "ukb_scripts/BridgePRS.sh"}
    items = [("tree.json", TREE, COMMIT, None, None)]
    for item in tree["tree"]:
        n = item["path"]
        if n in extras or (n.startswith("models/") and n.endswith(".dat")):
            items.append((n, RAW + quote(n), COMMIT, item["size"], item["sha"]))
    if sum(n.startswith("models/") for n, *_ in items) != 51:
        raise ValueError("Unexpected population/trait inventory")
    for n in ["PMC10786716.1.xml","PMC10786716.1.pdf","41588_2023_1583_MOESM1_ESM.pdf",
              "41588_2023_1583_Tab1_ESM.jpg","41588_2023_1583_Tab2_ESM.jpg"]:
        items.append((n, PMC+n, "PMC10786716.1", None, None))
    for n, size in [(VCF,214453750), (PANEL,55156)]:
        items.append((n, PHASE3+n,"1000 Genomes phase 3 20130502, chromosome 22 v5a",size,None))
    storage = Storage()
    def retain(item):
        name, url, version, size, blob = item
        raw = fetch(args.refs / name, url, size, blob)
        key = PREFIX + name
        endpoint = "https://storage.googleapis.com/storage/v1/b/" + BUCKET + "/o/" + quote(key, safe="")
        existing = storage.request(endpoint, allowed=(404,))
        if existing is None:
            query = urlencode({"name": key,"uploadType":"media","ifGenerationMatch":0})
            created = storage.request("https://storage.googleapis.com/upload/storage/v1/b/" + BUCKET + "/o?" + query, raw, allowed=(412,))
            if created is not None:
                created.close()
            existing = storage.request(endpoint)
        with existing as resp:
            obj = json.load(resp)
        generation = str(obj["generation"])
        checksum = hashlib.sha256(raw).hexdigest()
        with storage.request(endpoint + "?" + urlencode({"generation":generation,"alt":"media"})) as resp:
            received = hashlib.file_digest(resp, "sha256").hexdigest()
        if checksum != received or obj["size"] != str(len(raw)):
            raise ValueError(f"Source and complete stored generation differ: {name}")
        uri = f"gs://{BUCKET}/{key}"
        return dict(name=name, source_url=url, version=version, git_blob=blob, bytes=len(raw), sha256=checksum,
                    generation=generation, uri=uri, crc32c=obj["crc32c"], full_readback=True,
                    restore=["gcloud","storage","cp",uri+"#"+generation,name])
    with ThreadPoolExecutor(6) as pool:
        objects = list(pool.map(retain, items))
    result = dict(status="PASS", objects=objects, count=len(objects), bytes=sum(r["bytes"] for r in objects))
    args.out.write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
