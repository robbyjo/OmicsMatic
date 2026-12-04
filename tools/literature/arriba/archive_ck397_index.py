"""Store the reusable STAR 2.5.3a GRCh38/Ensembl 93 reference index and verify every pinned GCS generation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import subprocess

from mirror_references import BUCKET, DESTINATION, mirror
from run_human_validation import sha

PREFIX = DESTINATION + "indices/GRCh38-Ensembl93/STAR-2.5.3a-sjdbOverhang200/"
MEMBERS = {
    "Genome", "SA", "SAindex", "chrLength.txt", "chrName.txt", "chrNameLength.txt", "chrStart.txt",
    "exonGeTrInfo.tab", "exonInfo.tab", "geneInfo.tab", "genomeParameters.txt", "sjdbInfo.txt",
    "sjdbList.fromGTF.out.tab", "sjdbList.out.tab", "transcriptInfo.tab",
}


def archive(work, star, source):
    index = work / "refs/star-2.5.3a"
    found = list(index.iterdir())
    if {f.name for f in found} != MEMBERS or any(f.is_symlink() or not f.is_file() for f in found):
        raise ValueError("Unexpected STAR reference index layout")
    if sha(star) != "46941c564a0d7419a72b838f7fbf2949695504a35a5d6ff9aa3bf54f4d8c16fb":
        raise ValueError("Expected the qualified STAR 2.5.3a binary")
    params = (index / "genomeParameters.txt").read_text().splitlines()
    if "sjdbOverhang\t200" not in params or "versionGenome\t20201" not in params:
        raise ValueError("Index parameters differ from the original CK397 reference build")
    inputs = json.loads(source.read_bytes())["objects"]
    if len(inputs) != 2 or any(not x["full_generation_readback_verified"] or
        x["sha256"] != sha(work / x["relative"]) for x in inputs):
        raise ValueError("Original GRCh38 assembly and annotation differ from the GCS receipt")

    def upload(path):
        name = path.name
        uri = f"gs://{BUCKET}/{PREFIX}{name}"
        if path.stat().st_size >= 64 * 1024**2:
            # Use resumable upload for the large binary index members. A concurrent
            # writer cannot replace a generation. The mirror then checks its bytes.
            env = dict(os.environ, CLOUDSDK_STORAGE_PARALLEL_COMPOSITE_UPLOAD_ENABLED="False")
            result = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0",
                                     str(path), uri], capture_output=True, text=True, env=env)
            if result.returncode and "412" not in result.stderr:
                raise RuntimeError(f"Create-only reference upload failed for {name}: {result.stderr}")
        row = mirror(index, (name, {}), destination=PREFIX)
        print(name, row["generation"], row["bytes"], flush=True)
        return row

    with ThreadPoolExecutor(2) as pool:
        records = list(pool.map(upload, sorted(found, key=lambda p: -p.stat().st_size)))
    return dict(scope="Reusable human GRCh38 Ensembl release 93 STAR 2.5.3a index, sjdbOverhang 200",
                recorded_utc=datetime.now(timezone.utc).isoformat(), build_command=params[0].removeprefix("### "),
                star_sha256=sha(star), source_genome_and_annotation=inputs, source_receipt_sha256=sha(source),
                input_uncompressed_sha256={n: sha(work/"refs"/n) for n in ("GRCh38.fa", "Ensembl93.gtf")},
                members=len(records), total_bytes=sum(r["bytes"] for r in records),
                objects=sorted(records, key=lambda r:r["relative"]))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "star", "source", "out"):
        cli.add_argument("--" + name, type=Path, required=True)
    args = cli.parse_args()
    if args.out.exists():
        cli.error("Choose a fresh receipt filename")
    result = archive(args.work, args.star, args.source)
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
