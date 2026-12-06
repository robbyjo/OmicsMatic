"""Archive only the two original public reference resources used in the regional study checks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/snpad/hg19-chr22-study-v1/"
EXPECTED = {
    "chr22.fa.gz": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr22.fa.gz",
    "ucsc-hg19-chr22-map35.json": "https://api.genome.ucsc.edu/getData/track?genome=hg19;track=wgEncodeDukeMapabilityUniqueness35bp;chrom=chr22;start=35000000;end=35200000",
}


def archive(folder, private):
    def one(item):
        name, url = item
        p = folder / name
        row = dict(name=name, source=url, bytes=p.stat().st_size, sha256=sha256(p.read_bytes()).hexdigest())
        return mirror_original(p, name, row, PREFIX)
    with ThreadPoolExecutor(2) as workers:
        objects = list(workers.map(one, EXPECTED.items()))
    inputs = json.loads((private / "source-list.json").read_bytes())
    comparative = json.loads((private / "original-inputs/Vindija22/complete-sources.json").read_bytes())
    return dict(schema_version=1, status="PASS", objects=objects, gcs_bytes=sum(x["bytes"] for x in objects),
        publisher_sources=inputs, comparative_provider_sources=comparative,
        retention="The two original UCSC reference responses are in GCS. The original study tables, participant alignments, comparison VCF, sample-specific mask and all derived call files remain in private storage.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference-dir", type=Path, required=True)
    p.add_argument("--study-dir", type=Path)
    choice = p.add_mutually_exclusive_group(required=True)
    choice.add_argument("--archive", type=Path)
    choice.add_argument("--restore", type=Path)
    a = p.parse_args()
    if a.restore:
        a.reference_dir.mkdir(exist_ok=True, parents=True)
        for row in json.loads(a.restore.read_bytes())["objects"]:
            f = a.reference_dir / row["name"]
            if not f.exists():
                subprocess.run(["gcloud", "storage", "cp", row["uri"] + "#" + row["generation"], f], check=True)
            assert f.stat().st_size == row["bytes"] and sha256(f.read_bytes()).hexdigest() == row["sha256"]
    else:
        assert a.study_dir
        with a.archive.open("x") as dst:
            dst.write(json.dumps(archive(a.reference_dir, a.study_dir), indent=2) + "\n")
