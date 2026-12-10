"""Fetch and pin the unchanged public inputs for P073 and P114 figure comparisons."""
import argparse
import hashlib
import json
import shutil
import subprocess
import urllib.request
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
GCS = "gs://fhs-data/joehanes/omicsmatic/references/ggplot2/p073-p114-v1/public-figure-inputs.zip"
SOURCES = {
    "p073.pdf": (PMC+"PMC11631754.1/PMC11631754.1.pdf", 7245156, "aed48e6c50f8ea77b1a67b5a745d14853e4448838a2ff3eb50f93639781a4348"),
    "p114.pdf": (PMC+"PMC13649597.1/PMC13649597.1.pdf", 5460591, "5c95346bc720d19be756179d6e9427acf69dde1af2bfe86239a972882884a098"),
    "41588_2024_2019_MOESM4_ESM.xlsx": (PMC+"PMC11631754.1/41588_2024_2019_MOESM4_ESM.xlsx", 395416, "8461899b50e85766188f0d98cb983558b0f0715d20b253900caf516684361b6e"),
    "41588_2024_2019_MOESM6_ESM.xlsx": (PMC+"PMC11631754.1/41588_2024_2019_MOESM6_ESM.xlsx", 1297589, "49b480095873b47799da7a4b34aedb3c83008d55650a1f472dfa1d68e47b6548"),
    "41588_2026_2732_MOESM4_ESM.xlsx": (PMC+"PMC13649597.1/41588_2026_2732_MOESM4_ESM.xlsx", 717995, "01b41be3a949dd56548907c04e604fa8029c7e83743aac1979fe1696fff6cdaa"),
    "gene_assoc_META.txt": ("https://zenodo.org/api/records/19057959/files/gene_assoc_META.txt/content", 221310, "a285dc4991a9b482c064361673384413a3aad65782bc0b5348a9334bad45a792"),
    "gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz": ("https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/constraint/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz?generation=1597936745580178", 4609488, "153031d34b6794e8e99eb0306bc3c50b13b18accda8b0ffef91c2623dd3affd5"),
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("inputs", type=Path)
    ap.add_argument("--archive", type=Path, help="Write a new private reference bundle and verify its GCS generation.")
    args = ap.parse_args()
    args.inputs.mkdir(exist_ok=True)
    for name,(url,size,digest) in SOURCES.items():
        path = args.inputs/name
        if not path.exists():
            tmp = path.with_suffix(path.suffix+".partial")
            with urllib.request.urlopen(url, timeout=120) as response, tmp.open("xb") as out:
                shutil.copyfileobj(response, out)
            if tmp.stat().st_size != size or sha(tmp) != digest:
                raise ValueError("Incomplete source download: "+name)
            tmp.rename(path)
        if path.stat().st_size != size or sha(path) != digest:
            raise ValueError("Source checksum mismatch: "+name)
    if args.archive is None:
        return
    args.archive.mkdir()
    local = args.archive/"public-figure-inputs.zip"
    with ZipFile(local, "x") as z:
        for name in sorted(SOURCES):
            info = ZipInfo(name)
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            z.writestr(info, (args.inputs/name).read_bytes(), compress_type=ZIP_DEFLATED, compresslevel=6)
    result = subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(local),GCS], capture_output=True, text=True)
    if result.returncode and "412" not in result.stderr:
        raise RuntimeError(result.stderr)
    meta = json.loads(subprocess.check_output(["gcloud","storage","objects","describe",GCS,"--format=json"]))
    exact = GCS+"#"+str(meta["generation"])
    size = 0
    h = hashlib.sha256()
    with subprocess.Popen(["gcloud","storage","cat",exact],stdout=subprocess.PIPE) as proc:
        while block := proc.stdout.read(1 << 20):
            h.update(block)
            size += len(block)
        if proc.wait() or h.hexdigest()!=sha(local) or size!=int(meta["size"]) or size!=local.stat().st_size:
            raise ValueError("GCS archive readback failed")
    receipt = {"object":exact,"generation":str(meta["generation"]),"bytes":size,"sha256":h.hexdigest(),
               "crc32c":meta["crc32c_hash"],"complete_generation_readback":True,
               "sources":{name:{"url":url,"bytes":n,"sha256":digest} for name,(url,n,digest) in SOURCES.items()},
               "restore":["gcloud","storage","cp",exact,local.name],
               "unpack":["python3","-m","zipfile","-e",local.name,"inputs"]}
    (args.archive/"PUBLIC-FIGURE-REFERENCES.json").write_text(json.dumps(receipt, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
