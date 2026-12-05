"""Restore and verify the authors' seven public RMSV000000292.1 analysis files."""
import argparse
import ftplib
import hashlib
import json
from pathlib import Path
import ssl
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

HOST = "massive-ftp.ucsd.edu"
ROOT = "/x01/RMSV000000292/2020-02-19_mnchoi_975d3ca8/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/msstats/RMSV000000292.1/"
RELEASE = {
    "metadata/experimentalDesign_quant_annotation.csv": (1626, "56e928540284a8fe18d63d8eea306aef5929a8ffadd0571d20433d74cc971dc8"),
    "methods/Meierhofer2016_MaxQuant_Rscript_MC.R": (3424, "78f139437f4c283e83c0e9856c02310c75ee2cb2ef236a81dfd41c183d83972e"),
    "methods/msstats.log": (168039, "95b7f525b611f2a6a5aafb670de67686ed895b3d6e375bee20f74a7486c4f12e"),
    "quant/evidence.txt": (251226960, "cb74ae5f05731bae195db7aba2e3b8aba44dcd3fb19971c8979bff49d9dbfad4"),
    "quant/proteinGroups.txt": (12281131, "20ab019ca4a2a7196b3364bd1db7dc940484c10a726c715bfdca891a358e8106"),
    "quant_stats/Meierhofer2016_MaxQuant_sampleQuant_byMSstats.csv": (552805, "e471e37df7babb6e26f57bba4f60f9784bb9e6c7912c0c4656a56f7ce60f5dee"),
    "quant_stats/Meierhofer2016_MaxQuant_testResult_byMSstats.csv": (464180, "474aab0f7faaf5e3eb371a3eb3550b469af9ebda4bcefad5c73c3c580cf7719b"),
}


def verify(path, size, digest):
    with path.open("rb") as stream:
        sha = hashlib.sha256()
        for block in iter(lambda: stream.read(2**20), b""):
            sha.update(block)
    if path.stat().st_size != size or sha.hexdigest() != digest:
        raise ValueError("Mismatched public source: " + path.name)


def run(directory, receipt):
    rows = []
    for relative, (size, digest) in RELEASE.items():
        path = directory / relative
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            with TemporaryDirectory(dir=path.parent) as tmp:
                part = Path(tmp) / path.name
                with ftplib.FTP_TLS(HOST, timeout=180, context=ssl.create_default_context()) as client:
                    client.login()
                    client.prot_p()
                    with part.open("xb") as target:
                        client.retrbinary("RETR " + ROOT + relative, target.write, blocksize=2**20)
                verify(part, size, digest)
                part.replace(path)
        verify(path, size, digest)
        if receipt:
            source = dict(bytes=size, sha256=digest, relative_path=relative,
                          source="ftp://" + HOST + ROOT + relative, transport="explicit FTP over TLS")
            row = mirror_original(path, relative, source, PREFIX)
            row["restore_directory"] = str(Path(relative).parent)
            rows.append(row)
    if receipt:
        receipt.write_text(json.dumps({"massive_reanalysis": "RMSV000000292.1", "public_files": rows},
                                      indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--receipt", type=Path)
    options = parser.parse_args()
    run(options.directory, options.receipt)
