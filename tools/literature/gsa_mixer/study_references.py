"""Create private version-pinned GCS copies of public, reusable P131 references."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
from urllib.parse import quote, urlencode
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cellect"))
from archive_references import Storage


PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13553304.1/"
GO = "https://release.geneontology.org/2023-03-06/"
SOURCES = {
    "PMC13553304.1.xml": PMC + "PMC13553304.1.xml",
    "41588_2026_2735_MOESM1_ESM.pdf": PMC + "41588_2026_2735_MOESM1_ESM.pdf",
    "41588_2026_2735_MOESM4_ESM.xlsx": PMC + "41588_2026_2735_MOESM4_ESM.xlsx",
    "study-code.zip": "https://zenodo.org/api/records/21711189/files/scripts.zip/content",
    "go-basic-2023-03-06.obo": GO + "ontology/go-basic.obo",
    "goa-human-2023-03-06.gaf.gz": GO + "annotations/goa_human.gaf.gz",
    "scz-reference-magma.gsa.out": "https://media.githubusercontent.com/media/precimed/gsa-mixer/v2.1.1/out_example/PGC_SCZ_0518_EUR_magma.gsa.out",
}


def main(args):
    storage = Storage()
    items = []
    for filename, origin in SOURCES.items():
        path = args.refs / filename
        data = path.read_bytes()
        sha256 = hashlib.sha256(data).hexdigest()
        md5 = base64.b64encode(hashlib.md5(data).digest()).decode()
        key = "joehanes/omicsmatic/references/gsa-mixer/P131/" + filename
        uri = "gs://fhs-data/" + key
        endpoint = "https://storage.googleapis.com/storage/v1/b/fhs-data/o/" + quote(key, safe="")
        descriptor = storage.request(endpoint, allowed=(404,))
        if descriptor is None:
            query = urlencode({"uploadType": "media", "name": key, "ifGenerationMatch": 0})
            descriptor = storage.request("https://storage.googleapis.com/upload/storage/v1/b/fhs-data/o?" + query, data, allowed=(412,))
        if descriptor is None:
            descriptor = storage.request(endpoint)
        with descriptor as req:
            meta = json.load(req)
        gen = meta["generation"]
        if int(meta["size"]) != len(data) or meta["md5Hash"] != md5 or not meta["crc32c"]:
            raise ValueError("Remote metadata mismatch: " + filename)
        with storage.request(endpoint + "?" + urlencode({"alt": "media", "generation": gen})) as req:
            remote = hashlib.file_digest(req, "sha256").hexdigest()
        if sha256 != remote:
            raise ValueError("Generation readback mismatch: " + filename)
        items.append(dict(name=filename, source=origin, bytes=len(data), sha256=sha256,
                          uri=uri, generation=gen, md5_base64=md5, crc32c=meta["crc32c"],
                          full_readback=True, restore=["gcloud", "storage", "cp", uri + "#" + gen, filename]))
    args.out.write_text(json.dumps({"status": "PASS", "objects": items, "count": len(items),
                                    "bytes": sum(r["bytes"] for r in items)}, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    main(parser.parse_args())
