"""Recover the original public Firehose output archives and pin a complete GCS readback."""
import argparse
import hashlib
import json
import re
import shutil
import sys
import tarfile
from pathlib import Path
from urllib.request import urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

BASE = "https://gdac.broadinstitute.org/runs/analyses__2016_01_28/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/gistic/firehose-2016_01_28/"
RESULTS = BASE + "data/BRCA-TP/20160128/gdac.broadinstitute.org_BRCA-TP.CopyNumber{}_Gistic2.{}.2016012800.0.0.tar.gz"
REPORT = BASE + "reports/cancer/BRCA-TP/CopyNumber{}_Gistic2/nozzle.html"
SOURCES = {
    "results.tar.gz": (RESULTS.format("", "Level_4"), 53856803, "2ee43313d90a5c9c1efbd8f4d33103ddb85effd4014957227bed226b305ce597"),
    "results.md5": (RESULTS.format("", "Level_4") + ".md5", 114, "19b2b3174bae462b530886cbbd8ab69a0bb6e787dfc23d1e42fc9337c7e093b9"),
    "nozzle.html": (REPORT.format(""), 341879, "e87830eb4452a94a690f649ab32431c388df5e3c74a1ce58c13775f52117bb02"),
    "aux-inputs.tar.gz": (RESULTS.format("", "aux"), 124361045, "3caf923279ffbc5c892215e2e0c9601780528f8e0f24bf715b212203331cf4d0"),
    "aux-inputs.md5": (RESULTS.format("", "aux") + ".md5", 110, "bce11d5ed38fe13f1371fcbc7c18645030682dca448031e71561d76ce66e9a60"),
    "low-results.tar.gz": (RESULTS.format("LowPass", "Level_4"), 7716293, "94aa73590f429eba246ef02cc6bed0f2fc19831e4ac664b3c8c129c0a49029ba"),
    "low-results.md5": (RESULTS.format("LowPass", "Level_4") + ".md5", 121, "55b7a9dfa1ecc5e10aac9b26c2a2b8898522cdb339afb0ac294940af564ea149"),
    "low-nozzle.html": (REPORT.format("LowPass"), 207352, "372b8819be9e8f3fa38667e1771cfe4bd1ad13e543248d65a5523476ae28dd99"),
    "manual.html": ("https://broadinstitute.github.io/gistic2/", 21093, "761d060b57f2e07471589cb7f1b790a2cd7ed9a0c6ec4cc12b0bec457064d1e0"),
}


LOWPASS_AUX = {
    "low-aux.tar.gz": (RESULTS.format("LowPass", "aux"), 749874, "fc73fb436914f646d859f5e159e5589cc78201b0bffe556d0f57c12cf9d7b07a"),
    "low-aux.md5": (RESULTS.format("LowPass", "aux") + ".md5", 117, "1b21c48110505e3936f5894f4eed0b70464ae9318b486c6de67ae9072a8a64bc"),
}


def digest(stream, method="sha256"):
    h = hashlib.new(method)
    for chunk in iter(lambda: stream.read(2 << 20), b""):
        h.update(chunk)
    return h.hexdigest()


def obtain(path, url, size, sha):
    if not path.exists():
        with urlopen(url, timeout=180) as src, path.open("xb") as out:
            shutil.copyfileobj(src, out, 2 << 20)
    with path.open("rb") as stream:
        if path.stat().st_size != size or digest(stream) != sha:
            raise ValueError(f"Source changed or download incomplete: {path.name}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--refs", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--mirror", action="store_true", help="Archive and fully read back the same public input bytes.")
    cli.add_argument("--lowpass-auxiliary",action="store_true",help="Verify the separate small original marker archive needed to compare the low-pass published figures.")
    args = cli.parse_args()
    assets = LOWPASS_AUX if args.lowpass_auxiliary else SOURCES
    args.refs.mkdir(exist_ok=True, parents=True)
    for name, (url, size, sha) in assets.items():
        obtain(args.refs / name, url, size, sha)
    members = {}
    for name in (("low-aux",) if args.lowpass_auxiliary else ("results", "aux-inputs", "low-results")):
        expected_md5, original_name = (args.refs / (name + ".md5")).read_text().split()
        source, _, _ = assets[name + ".tar.gz"]
        archive = args.refs / (name + ".tar.gz")
        with archive.open("rb") as stream:
            if not source.endswith("/" + original_name) or not re.fullmatch("[a-f0-9]{32}", expected_md5) or digest(stream, "md5") != expected_md5:
                raise ValueError("Publisher MD5 failed for " + name)
        items = []
        with tarfile.open(archive, "r:gz") as tar:
            for m in tar:
                if m.isfile():
                    with tar.extractfile(m) as src:
                        items.append(dict(name=m.name, bytes=m.size, sha256=digest(src)))
        if not items or len({row["name"] for row in items}) != len(items):
            raise ValueError("Empty or duplicate archive members")
        members[name] = dict(publisher_md5=expected_md5, files=items)
    objects = []
    for name, (url, size, sha) in assets.items():
        row = dict(source=url, bytes=size, sha256=sha)
        if args.mirror:
            row = mirror_original(args.refs / name, name, row, PREFIX)
        objects.append(row)
    with args.out.open("x") as f:
        json.dump(dict(status="PASS", release="2016_01_28", objects=objects, archives=members), f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
