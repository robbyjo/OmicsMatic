"""Freeze public Table S3, study code, and three FinnGen R12 regional display sources."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.request import urlopen

CASES = {"BMI_IRN": "17:7668434:T:G", "L12_ATOPIC": "7:6462736:T:C", "I9_ABAORTANEUR": "20:45927136:GC:G"}
BASE = "https://r12.finngen.fi/api/"
CODE_PIN = "262444ecbeeddef1cf4a43ebbfe9727e720a9be9"
PAPER_PIN = "d3686c40d8b2b778111ab64accb599eace8e3cf3"
GCS = "gs://fhs-data/joehanes/omicsmatic/references/credible-set-clpp/p181-public-v1/"


def sources():
    yield "mmc4.xlsx", "https://pmc-oa-opendata.s3.amazonaws.com/PMC13361010.2/mmc4.xlsx"
    yield "compute_finngen_coloc.py", f"https://raw.githubusercontent.com/daniel-munro/laddr-cluster/{CODE_PIN}/finngen_coloc/scripts/compute_finngen_coloc.py"
    yield "tableS3.R", f"https://raw.githubusercontent.com/daniel-munro/laddr-paper/{PAPER_PIN}/tableS3.R"
    yield "laddr-cluster-LICENSE", f"https://raw.githubusercontent.com/daniel-munro/laddr-cluster/{CODE_PIN}/LICENSE"
    yield "laddr-paper-LICENSE", f"https://raw.githubusercontent.com/daniel-munro/laddr-paper/{PAPER_PIN}/LICENSE"
    for trait, variant in CASES.items():
        chrom, pos, _, _ = variant.split(":")
        yield trait + "-region.json", f"{BASE}region/{trait}/{chrom}:{int(pos)-100}-{int(pos)+100}"
        yield trait + "-members.json", f"{BASE}autoreport_variants/{trait}/chr" + variant.replace(":", "_")


def archive(work):
    work.mkdir(exist_ok=True, parents=True)
    records = []
    for name, source in sources():
        path = work / name
        with urlopen(source, timeout=120) as response:
            data = response.read()
        if path.exists() and path.read_bytes() != data:
            raise ValueError("Source changed: " + source)
        if not path.exists():
            path.write_bytes(data)
        uri = GCS + name
        describe = ["gcloud", "storage", "objects", "describe", uri, "--format=json"]
        existing = subprocess.run(describe, capture_output=True)
        if existing.returncode == 0:
            meta = json.loads(existing.stdout)
        else:
            # Creation is conditional. A concurrent archive can win and is verified below.
            upload = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri], capture_output=True)
            current = subprocess.run(describe, capture_output=True)
            if current.returncode:
                raise RuntimeError((upload.stderr + current.stderr).decode(errors="replace"))
            meta = json.loads(current.stdout)
        generation = str(meta["generation"])
        pinned = uri + "#" + generation
        restored = subprocess.check_output(["gcloud", "storage", "cat", pinned])
        if restored != data or int(meta["size"]) != len(data):
            raise ValueError("Pinned GCS bytes differ: " + uri)
        records.append(dict(name=name, source=source, uri=uri, generation=generation, bytes=len(data),
                            sha256=hashlib.sha256(data).hexdigest(), gcs_crc32c=meta.get("crc32c_hash", meta.get("crc32c")),
                            full_readback=True, restore=f"gcloud storage cp '{pinned}' '{name}'"))
    return dict(recorded_utc=datetime.now(timezone.utc).isoformat(), sources=records,
                scope="Published supplementary table, original analysis scripts and publicly browsable FinnGen R12 regional SuSiE displays.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--work", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    result = archive(args.work)
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
