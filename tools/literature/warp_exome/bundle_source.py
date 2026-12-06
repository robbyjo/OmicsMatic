"""Build deterministic, offline copies of each published WARP exome WDL import closure."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import io
import json
from pathlib import Path
import posixpath
import re
from urllib.request import urlopen
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

RELEASES = {
    "3.0.0": "02febb52a10c859918760a38b15fac6f7ef3eeea",
    "3.0.4": "6d22b41e75a0486f5d15a183d40e5ba1053de33e",
}
ENTRY = "pipelines/broad/dna_seq/germline/single_sample/exome/ExomeGermlineSingleSample.wdl"
ROOT = Path(__file__).resolve().parents[3]
RESOURCES = ROOT / "src/main/resources/org/jlinalg/omics/warp-exome"
IMPORT = re.compile(rb'^\s*import\s+"([^"]+)"', re.M)


def bundle(release, commit):
    def fetch(name):
        url = f"https://raw.githubusercontent.com/broadinstitute/warp/{commit}/{name}"
        with urlopen(url, timeout=60) as response:
            return name, response.read()

    files, pending = {}, {ENTRY, "LICENSE"}
    with ThreadPoolExecutor(6) as pool:
        while pending:
            wave = dict(pool.map(fetch, sorted(pending)))
            files.update(wave)
            pending = set()
            for parent, raw in wave.items():
                if parent.endswith(".wdl"):
                    for path in IMPORT.findall(raw):
                        reference = path.decode()
                        name = posixpath.normpath(posixpath.join(posixpath.dirname(parent), reference))
                        if "://" in reference or name.startswith(("../", "/")):
                            raise ValueError(f"Unresolved external import in {parent}: {reference}")
                        if name not in files:
                            pending.add(name)
    if f'String pipeline_version = "{release}"'.encode() not in files[ENTRY]:
        raise ValueError("Workflow edition changed")
    target = io.BytesIO()
    with ZipFile(target, "w") as archive:
        for name, raw in sorted(files.items()):
            info = ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.external_attr = 0o100644 << 16
            archive.writestr(info, raw, compress_type=ZIP_DEFLATED, compresslevel=9)
    payload = target.getvalue()
    metadata = {
        "release": release, "commit": commit, "entry": ENTRY, "license": "BSD-3-Clause",
        "archive_sha256": sha256(payload).hexdigest(),
        "files": {k: sha256(v).hexdigest() for k, v in sorted(files.items())},
    }
    return payload, metadata


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true", help="Refresh the bundled WDL and provenance files.")
    args = p.parse_args()
    records = {}
    for release, commit in RELEASES.items():
        data, records[release] = bundle(release, commit)
        out = RESOURCES / (release + ".zip")
        if args.write:
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_bytes(data)
        elif out.read_bytes() != data:
            raise ValueError(f"Bundled source differs for {release}")
        print(release, len(data), len(records[release]["files"]), records[release]["archive_sha256"])
    record = ROOT / "docs/literature/warp-exome/SOURCES.json"
    body = (json.dumps(records, indent=2) + "\n").encode()
    if args.write:
        record.parent.mkdir(parents=True, exist_ok=True)
        record.write_bytes(body)
    elif record.read_bytes() != body:
        raise ValueError("Source provenance differs")
