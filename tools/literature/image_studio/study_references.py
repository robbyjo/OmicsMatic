"""Pin unmodified CC BY 4.0 public study references in GCS and read back each exact generation."""
import argparse
import hashlib
import json
import subprocess
import urllib.request

BASE = "gs://fhs-data/joehanes/omicsmatic/references/image-studio/study-v1/"
PUBLIC = "https://pmc-oa-opendata.s3.amazonaws.com/"
SOURCES = {
    "p144-blots.pdf": ("PMC12597822.1/41588_2025_2374_MOESM3_ESM.pdf", "94b721da1f8baa5ccb41d88757dda62041c8d05073f849e3f6839cb82e5f4c3c"),
    "p144-source.xlsx": ("PMC12597822.1/41588_2025_2374_MOESM4_ESM.xlsx", "e7afeb97a60d0f052a597a9837d357d22ec248bfe7993dce72c5a31bec82560e"),
    "p174-article.pdf": ("PMC12824617.1/PMC12824617.1.pdf", "a7834bd79b411897f2f216f80c104dd5ecb14cb67d2691fc32631a3b9f1745cf"),
    "p174-fig2.jpg": ("PMC12824617.1/gr2.jpg", "b7cb40bcd728632159fcb86ce091a14934c3cb0ad0932b9f833fafd7a8a41f4d"),
    "p174-fig3.jpg": ("PMC12824617.1/gr3.jpg", "2f7baaed07e17215144abe5ba551f1ee95950080b2f18040ad25227b3037f8d3"),
}
CREDITS = {
    "p144": "Boscenco et al., Nature Genetics, doi:10.1038/s41588-025-02374-0",
    "p174": "Anderson et al., AJHG, doi:10.1016/j.ajhg.2025.12.004",
}


def pin(local, key, expected):
    source, uri = PUBLIC + key, BASE + key
    with urllib.request.urlopen(source, timeout=60) as stream:
        raw = stream.read()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("Study source checksum differs")
    describe = ["gcloud", "storage", "objects", "describe", uri, "--format=json"]
    meta = subprocess.run(describe, capture_output=True)
    if meta.returncode:
        subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", "-", uri],
                       input=raw, check=True, stdout=subprocess.DEVNULL)
        meta = subprocess.run(describe, capture_output=True, check=True)
    attributes = json.loads(meta.stdout)
    generation = str(attributes["generation"])
    pinned = uri + "#" + generation
    restored = subprocess.check_output(["gcloud", "storage", "cat", pinned])
    if len(raw) != int(attributes["size"]) or raw != restored:
        raise ValueError("Generation-pinned readback differs from verified original")
    return dict(local=local,source=source,uri=uri,generation=generation,bytes=len(raw),sha256=expected,
                license="https://creativecommons.org/licenses/by/4.0/", attribution=CREDITS[local[:4]],
                complete_generation_readback=True, restore=["gcloud","storage","cp",pinned,local])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    print(json.dumps(dict(status="PASS",scope="Unmodified published cell-line Western blot figures and associated source workbook.",objects=[pin(n,*values) for n,values in SOURCES.items()]),indent=2))
