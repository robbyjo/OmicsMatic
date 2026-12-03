"""Extract public per-method PIPs displayed by the Japan Omics Browser per gene and trait."""
import base64
from html.parser import HTMLParser
import json
import math
from pathlib import Path
import struct
import sys
import urllib.request

class BokehScripts(HTMLParser):
    def __init__(self):
        super().__init__()
        self.current = False
        self.documents = []

    def handle_starttag(self, tag, attrs):
        self.current = tag == "script" and dict(attrs).get("type") == "application/json"

    def handle_endtag(self, tag):
        if tag == "script":
            self.current = False

    def handle_data(self, data):
        if self.current:
            self.documents.append(json.loads(data))

def sources(obj):
    if isinstance(obj, list):
        for item in obj:
            yield from sources(item)
    elif isinstance(obj, dict):
        if obj.get("name") == "ColumnDataSource":
            entries = dict(obj["attributes"]["data"].get("entries", []))
            if {"variant_id_hg38", "pip_fm", "pip_susie", "category"} <= entries.keys():
                yield entries
        for item in obj.values():
            yield from sources(item)

def values(column):
    payload = column["array"]
    if isinstance(payload, list):
        return payload
    if column["dtype"] != "float64" or column["order"] != "little":
        raise ValueError("Unexpected published PIP encoding")
    return struct.unpack("<" + str(column["shape"][0]) + "d", base64.b64decode(payload["data"]))

def extract(gene, out):
    url = "https://japan-omics.jp/gene/JCTF?input_value=" + gene
    page = BokehScripts()
    with urllib.request.urlopen(url, timeout=60) as stream:
        page.feed(stream.read().decode())
    rows = {}
    for source in sources(page.documents):
        cols = [values(source[key]) for key in ("category", "variant_id_hg38", "pip_fm", "pip_susie")]
        for trait, variant, fm, susie in zip(*cols, strict=True):
            if not all(math.isfinite(x) and 0 <= x <= 1 for x in (fm, susie)):
                raise ValueError("Unexpected PIP sentinel in public display")
            key = trait, variant
            if key in rows and rows[key] != (fm,susie):
                raise ValueError("Conflicting results for one gene/trait/variant")
            rows[key] = (fm,susie)
    if not rows:
        raise ValueError("Found no per-method probabilities")
    with out.open("x", newline="\n") as f:
        f.write("trait\tvariant_hg38\tfinemap_pip\tsusie_pip\n")
        for (trait,variant),(fm,susie) in sorted(rows.items()):
            f.write(f"{trait}\t{variant}\t{fm}\t{susie}\n")

if __name__ == "__main__":
    extract(sys.argv[1], Path(sys.argv[2]))
