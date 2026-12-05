"""Mirror and verify the authors' public segment release and original study workbooks."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
GCS = "gs://fhs-data/joehanes/omicsmatic/references/ancibd/"
SOURCES = {
    "ibd220.ibd.v54.1.pub.tsv.zip": ("P078", "https://zenodo.org/api/records/8417049/files/ibd220.ibd.v54.1.pub.tsv.zip/content",
        47477555, "a4f64b41690a7806aaab72767ab8de42f9728316f5546c5c3580b87d5e977c81"),
    "41588_2023_1582_MOESM4_ESM.xlsx": ("P078", PMC + "PMC10786714.1/41588_2023_1582_MOESM4_ESM.xlsx",
        2817764, "98c3a13d64b694b6e117d61643c6546310eb9337885575cfad9ce190a03a0c15"),
    "41588_2023_1582_MOESM6_ESM.xlsx": ("P078", PMC + "PMC10786714.1/41588_2023_1582_MOESM6_ESM.xlsx",
        1455804, "289e60b2b78b909482f06ec1b2c0ec72faea0071b12782c56ca848c7af024f63"),
    "41586_2025_9799_MOESM3_ESM.xlsx": ("P071", PMC + "PMC12711557.1/41586_2025_9799_MOESM3_ESM.xlsx",
        1063309, "f5914343662b0ff7b17605b3c3deb64f26072c45f0cfe8cb7b0abeb423c0fc37"),
}


METHOD_PDF = {
    "41588_2023_1582_MOESM1_ESM.pdf": ("P078", PMC + "PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf",
        6844152, "c2099178eba1002870df19d4e15e21ae0ddd4fb5710ae9de431fa6a3366dac34"),
}


def archive(directory, sources):
    rows = []
    for name, (paper, url, size, sha) in sources.items():
        path = directory / name
        with path.open("rb") as stream:
            if path.stat().st_size != size or hashlib.file_digest(stream, "sha256").hexdigest() != sha:
                raise ValueError("Original source differs: " + name)
        if name.endswith(".zip"):
            with path.open("rb") as stream:
                if hashlib.file_digest(stream, "md5").hexdigest() != "d5aa276101c7029a15c88d21809c7846":
                    raise ValueError("Zenodo's published archive checksum differs")
        rows.append(mirror_original(path, name, dict(paper=paper, source=url, bytes=size, sha256=sha),
                                    GCS + paper + "-public-inputs-v1/"))
    return dict(articles={"P071":"10.1038/s41586-025-09799-x", "P078":"10.1038/s41588-023-01582-w"},
                segment_release="10.5281/zenodo.8417049", objects=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("receipt", type=Path)
    p.add_argument("--methods-pdf", action="store_true", help="Archive the original P078 Supplementary Notes instead of the data files.")
    args = p.parse_args()
    args.receipt.write_text(json.dumps(archive(args.directory, METHOD_PDF if args.methods_pdf else SOURCES), indent=2) + "\n", encoding="utf-8")
