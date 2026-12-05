"""Verify/restore public P037 study inputs; optionally stage tools and mirror public references."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tarfile
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/fasttree/P037-commensal-markers-v1/"
PINS = json.loads(Path(__file__).with_name("p037_sources.json").read_text())


def verify(path, pin):
    if path.is_symlink() or not path.is_file() or path.stat().st_size != pin["bytes"]:
        raise ValueError("Source file missing or size differs: " + str(path))
    with path.open("rb") as fp:
        if hashlib.file_digest(fp, "sha256").hexdigest() != pin["sha256"]:
            raise ValueError("Source checksum differs: " + str(path))


def download(pin, path):
    if path.exists():
        verify(path, pin)
        return
    with TemporaryDirectory(dir=path.parent) as temp:
        part = Path(temp) / path.name
        req = Request(pin["source"], headers={"User-Agent": "OmicsMatic-source-recovery"})
        with urlopen(req, timeout=180) as src, part.open("xb") as dst:
            shutil.copyfileobj(src, dst)
        verify(part, pin)
        part.replace(path)


def marker_members(folder, members):
    missing = {name for name in members if not (folder/name).exists()}
    if not missing:
        return
    pin = next(iter(members.values()))
    with TemporaryDirectory(dir=folder) as temp:
        archive = Path(temp) / "checkm_data_2015_01_16.tar.gz"
        with urlopen(pin["source"], timeout=180) as src, archive.open("xb") as dst:
            shutil.copyfileobj(src, dst)
        with archive.open("rb") as fp:
            if archive.stat().st_size != pin["archive_bytes"] or hashlib.file_digest(fp, "md5").hexdigest() != pin["archive_md5"]:
                raise ValueError("The CheckM reference archive differs from its Zenodo release.")
        with tarfile.open(archive) as source:
            selected = {p["archive_member"]: name for name, p in members.items() if name in missing}
            for item in source:
                key = Path(item.name).as_posix()
                if key in selected:
                    name = selected[key]
                    payload = Path(temp) / name
                    with payload.open("xb") as dst:
                        shutil.copyfileobj(source.extractfile(item), dst)
                    verify(payload, members[name])
                    payload.replace(folder / name)


def stage_runtime(directory, sources):
    directory.mkdir(parents=True, exist_ok=False)
    bin_dir = directory / "bin"
    bin_dir.mkdir()
    for name in PINS["software"]:
        with tarfile.open(sources / name) as archive:
            for item in archive:
                src = Path(item.name)
                if not item.isfile() or src.is_absolute() or ".." in src.parts:
                    continue
                if name == "checkm.tar.gz" and len(src.parts) >= 3 and src.parts[1] == "checkm":
                    dst = directory / "source-checkm" / Path(*src.parts[1:])
                elif src.as_posix() in {"bin/prodigal", "bin/hmmalign", "bin/hmmsearch", "bin/hmmfetch", "bin/hmmpress", "bin/hmmstat"}:
                    dst = bin_dir / src.name
                else:
                    continue
                dst.parent.mkdir(parents=True, exist_ok=True)
                with dst.open("xb") as fp:
                    shutil.copyfileobj(archive.extractfile(item), fp)
                if dst.parent == bin_dir:
                    dst.chmod(0o700)


def run(args):
    base = args.directory
    base.mkdir(parents=True, exist_ok=True)
    original = {**PINS["genomes"], **PINS["reference_inputs"], **PINS["software"]}
    members = {n: p for n, p in original.items() if "archive_member" in p}
    marker_members(base, members)
    def one(item):
        n, p = item
        if n not in members:
            download(p, base / n)
        verify(base / n, p)
        record = mirror_original(base / n, n, p, PREFIX) if args.gcs_receipt else p
        return n, record
    with ThreadPoolExecutor(max_workers=4) as workers:
        records = dict(workers.map(one, original.items()))
    if args.workbook:
        download(PINS["workbook_public_source"], base / "Supplementary-Tables-1-5.xlsx")
    if args.stage_runtime:
        stage_runtime(args.stage_runtime, base)
    if args.gcs_receipt:
        with args.gcs_receipt.open("x") as fp:
            json.dump({"source_files": records, "workbook_publisher_restore": PINS["workbook_public_source"]}, fp, indent=2)
            fp.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--gcs-receipt", type=Path)
    parser.add_argument("--stage-runtime", type=Path)
    parser.add_argument("--workbook", action="store_true", help="restore the public publisher workbook locally")
    run(parser.parse_args())
