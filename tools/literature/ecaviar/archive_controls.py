"""Mirror the unmodified paired IGAP and CARDIOGENICS study inputs, verifying their release-archive bytes."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tarfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "arriba"))
from mirror_references import mirror
from install import ARCHIVE, COMMIT, sha
from original_control import NAMES


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--work", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path)
    args = cli.parse_args()
    archive = args.work / "caviar.tar.gz"
    if sha(archive) != ARCHIVE:
        raise ValueError("Original eCAVIAR source archive differs")
    subdir = "caviar-" + COMMIT + "/CAVIAR-C++/sample_data/"
    rows = []
    with tarfile.open(archive) as src:
        for role, name in NAMES.items():
            original = src.extractfile(subdir + name).read()
            if sha(args.work / subdir / name) != hashlib.sha256(original).hexdigest():
                raise ValueError("Original study input differs: " + name)
            uri = f"https://raw.githubusercontent.com/fhormoz/caviar/{COMMIT}/CAVIAR-C%2B%2B/sample_data/{name}"
            rows.append(mirror(args.work / subdir, (name, dict(role=role, source_url=uri)),
                               destination="joehanes/omicsmatic/references/ecaviar/igap-cardiogenics-v1/"))
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(dict(source_commit=COMMIT, source_archive_sha256=ARCHIVE, objects=rows), stream, indent=2)
        stream.write("\n")
