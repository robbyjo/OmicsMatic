"""Restore the Meta-SAIGE publication's gene-mask results, notebooks and paper sources."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import sys
import time
from urllib.error import HTTPError, URLError
from urllib.parse import quote, urlencode, urlsplit
from urllib.request import Request, urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cellect"))
from archive_references import Storage

GCS = "gs://fhs-data/joehanes/omicsmatic/references/meta-saige/p106-published-study-v1/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12695641.1/"
ZENODO = "https://zenodo.org/api/records/"


def fetch(path, url, size=None, md5=None):
    if not path.exists():
        for attempt in range(6):
            try:
                with urlopen(Request(url, headers={"User-Agent": "OmicsMatic public study validation"}), timeout=120) as source:
                    content = source.read()
                if size is not None and (len(content) != size or hashlib.md5(content).hexdigest() != md5):
                    raise ValueError(f"Publisher digest differs for {path.name}")
                path.write_bytes(content)
                break
            except (HTTPError, URLError, TimeoutError) as err:
                if attempt == 5 or (isinstance(err, HTTPError) and err.code not in (403, 408, 429, 500, 502, 503, 504)):
                    raise
                delay = min(90, 2 ** (attempt + 1))
                if isinstance(err, HTTPError) and err.headers.get("Retry-After", "").isdigit():
                    delay = max(delay, int(err.headers["Retry-After"]))
                time.sleep(delay)
    if size is not None and (path.stat().st_size != size or hashlib.md5(path.read_bytes()).hexdigest() != md5):
        raise ValueError(f"Existing input differs from publication for {path.name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--download-only", action="store_true")
    args = parser.parse_args()
    args.refs.mkdir(parents=True, exist_ok=True)
    items = []
    for record, name, expected_files in [(17292561, "study-results.json", 83), (17292474, "study-code.json", 1)]:
        url = ZENODO + str(record)
        p = args.refs / name
        fetch(p, url)
        files = json.loads(p.read_bytes())["files"]
        if len(files) != expected_files:
            raise ValueError(f"Unexpected number of files in Zenodo {record}")
        items.append((name, url, None, None, f"Zenodo record {record}"))
        for entry in files:
            name = "study-code.zip" if record == 17292474 else entry["key"]
            items.append((name, entry["links"]["self"], entry["size"], entry["checksum"].removeprefix("md5:"), f"Zenodo record {record}"))
    for name, file in [("paper.xml", "PMC12695641.1.xml"), ("tables.xlsx", "41588_2025_2403_MOESM4_ESM.xlsx"), ("figure5.xlsx", "41588_2025_2403_MOESM8_ESM.xlsx")]:
        items.append((name, PMC + file, None, None, "PMC12695641.1"))

    storage = Storage()
    target = urlsplit(GCS)
    def restore(item):
        name, url, size, md5, version = item
        path = args.refs / name
        fetch(path, url, size, md5)
        if not args.download_only:
            raw = path.read_bytes()
            key = target.path.lstrip("/") + name
            api = "https://storage.googleapis.com"
            endpoint = api + "/storage/v1/b/" + target.netloc + "/o/" + quote(key, safe="")
            metadata = storage.request(endpoint, allowed=(404,))
            if metadata is None:
                query = urlencode(dict(name=key, uploadType="media", ifGenerationMatch=0))
                created = storage.request(api + "/upload/storage/v1/b/" + target.netloc + "/o?" + query, raw, allowed=(412,))
                if created is not None:
                    created.close()
                metadata = storage.request(endpoint)
            with metadata:
                info = json.load(metadata)
            gen = str(info["generation"])
            with storage.request(endpoint + "?" + urlencode(dict(generation=gen, alt="media"))) as retained:
                full = retained.read()
            if full != raw or len(full) != int(info["size"]):
                raise ValueError(f"GCS generation differs from complete public source: {name}#{gen}")
            uri = GCS + name
            return dict(name=name, source_url=url, version=version, publisher_md5=md5,
                        uri=uri, generation=gen, bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest(),
                        md5=hashlib.md5(raw).hexdigest(), crc32c=info["crc32c"], full_generation_readback_verified=True,
                        restore=["gcloud","storage","cp",uri+"#"+gen,name])

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        objects = list(pool.map(restore, items))
    if not args.download_only:
        result = dict(status="PASS", objects=objects, bytes=sum(o["bytes"] for o in objects), objects_count=len(objects))
        args.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
