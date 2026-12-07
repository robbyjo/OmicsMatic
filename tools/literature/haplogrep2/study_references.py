"""Check the unmodified public publisher sources against complete, generation-pinned GCS payloads."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
from urllib.error import HTTPError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

S3 = "https://pmc-oa-opendata.s3.amazonaws.com/"
GCS = "https://storage.googleapis.com/"
BUCKET = "fhs-data"
PREFIX = "joehanes/omicsmatic/references/"
# Reuse the actual first retained P071 workbook generation and the P041 PDF.
SOURCES = [
    ("P041", "10.1038/s41586-023-06831-w", "PMC10733150.1/41586_2023_6831_MOESM1_ESM.pdf",
     "58b68e684069ca7a21fc279096d3a984120731618b427dac76b22413e9c8bfec",
     "treeannotator/p041-published-figures-v1/P041-supp.pdf", "1796599650228129"),
    ("P045", "10.1038/s41586-025-09811-4", "PMC12872451.1/41586_2025_9811_MOESM3_ESM.xlsx",
     "36502c78fbf0968fd7164f7f2b175c2a87503a00ca961b652e0e02ece9c6bd22",
     "haplogrep2/published-workbooks-v1/P045.xlsx", None),
    ("P071", "10.1038/s41586-025-09799-x", "PMC12711557.1/41586_2025_9799_MOESM3_ESM.xlsx",
     "f5914343662b0ff7b17605b3c3deb64f26072c45f0cfe8cb7b0abeb423c0fc37",
     "ancibd/P071-public-inputs-v1/41586_2025_9799_MOESM3_ESM.xlsx", "1796444428864485"),
    ("P045-reporting", "10.1038/s41586-025-09811-4", "PMC12872451.1/41586_2025_9811_MOESM2_ESM.pdf",
     "0494c3520332dd07fac06434259cad822bb55c9ad06a6f6297409ab0cea76d4e",
     "haplogrep2/published-workbooks-v1/P045-reporting.pdf", None),
    ("P071-reporting", "10.1038/s41586-025-09799-x", "PMC12711557.1/41586_2025_9799_MOESM2_ESM.pdf",
     "be6598e5d455e83554d0b1c951e5d4faa0459a901a4fe2a1d1b656a166375d58",
     "ancibd/P071-public-inputs-v1/41586_2025_9799_MOESM2_ESM.pdf", "1796445712933358"),
    ("P071-prior", "10.3389/fgene.2022.909267", "PMC9185412.1/DataSheet2.xls",
     "4b1a49b2869e0e29ad696e32a10108e5cf36e7afe0f9c3a3be957bf4275807b8",
     "haplogrep2/published-workbooks-v1/P071-Xue-2022-TableS1.xls", None),
    ("P180", "10.1016/j.ajhg.2024.10.022", "PMC11739871.1/mmc2.xlsx",
     "cc7091c00f230cd4f53d4b1af89fa161ae05f03a412cea3bca5f9eaf7f1e257b",
     "haplogrep2/published-workbooks-v1/P180.xlsx", None),
]


def verify():
    token = subprocess.check_output(["gcloud","auth","print-access-token"], text=True).strip()
    def request(url, payload=None):
        req = Request(url, data=payload, headers={"Authorization":"Bearer "+token, "Content-Type":"application/octet-stream"})
        return urlopen(req, timeout=120)
    def original(params):
        pid,doi,filename,checksum,relative,generation = params
        key = PREFIX+relative
        source = S3+filename
        with urlopen(source, timeout=120) as response:
            raw = response.read()
        if sha256(raw).hexdigest()!=checksum:
            raise ValueError("Publisher source changed for "+pid)
        url = GCS+"storage/v1/b/"+BUCKET+"/o/"+quote(key,safe="")
        if generation is None:
            try:
                with request(url) as response:
                    generation=json.load(response)["generation"]
            except HTTPError as err:
                if err.code!=404:
                    raise
                try:
                    upload = GCS+"upload/storage/v1/b/"+BUCKET+"/o?"+urlencode(dict(uploadType="media", name=key, ifGenerationMatch=0))
                    with request(upload,raw) as response:
                        generation=json.load(response)["generation"]
                except HTTPError as conflict:
                    if conflict.code!=412:
                        raise
                    with request(url) as response:
                        generation=json.load(response)["generation"]
        with request(url+"?"+urlencode(dict(alt="media",generation=generation))) as response:
            contents = response.read()
        if contents!=raw:
            raise ValueError("Generation readback differs for "+pid)
        uri = "gs://"+BUCKET+"/"+key
        return dict(paper_id=pid, doi=doi, publisher_version=filename.split("/")[0], source_url=source, bytes=len(raw),
                    sha256=checksum, uri=uri, generation=generation, full_generation_readback_verified=True,
                    restore=["gcloud","storage","cp",uri+"#"+generation,pid+Path(filename).suffix])
    with ThreadPoolExecutor(4) as pool:
        objects = list(pool.map(original, SOURCES))
    return dict(status="PASS", objects=objects, bytes=sum(r["bytes"] for r in objects),
                unmodified_publisher_sources=len(SOURCES), additional_crosswalk_source="P071-prior is the 2022 Xue et al. precursor study and earns no additional cohort paper or reviewed use", previous_family_generations_reused=["P041","P071","P071-reporting"])


if __name__ == "__main__":
    print(json.dumps(verify(),indent=2))
