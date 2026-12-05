"""Recover public VarDict 1.8.3 release, Colo829 fixtures and actual UCSC hg19 chr1."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from urllib.parse import quote
from urllib.request import urlopen

from setup_runtime import COMMIT, URL, SIZE, SHA
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

RAW = "https://raw.githubusercontent.com/AstraZeneca-NGS/VarDictJava/" + COMMIT + "/"
BAM = "src/test/resources/com/astrazeneca/vardict/integrationtests/"
TEST = "testdata/integrationtestcases/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/vardict/Colo829-1.8.3-v1/"
FILES = {
    "VarDict-1.8.3.zip": (URL, SIZE, SHA),
    "LICENSE": (RAW + "LICENSE", 1088, "e68ecbdc2f12ca1c76a6423e1751506b10b3c509c05238928112e844999debe5"),
    "chr1.fa.gz": ("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr1.fa.gz", 73773666,
                   "8d99e436ac1b8ee27999917cc4384a0bfec5a75467b59bbbea8ad314adb553d7"),
    "hg19.fa.csv": (RAW + "testdata/fastas/hg19.fa.csv", 391369,
                    "735a03c54ab40eee5e742dae6112e6a067a5375d175bc08545589adbc68ca3c7"),
    "IntegrationTest.java": (RAW + "src/test/java/com/astrazeneca/vardict/integrationtests/IntegrationTest.java", 8789,
                             "2015a1f2e208f12339a3a3f3988aec6aaea306e3088396e6f5df10cd38961dbb"),
}
for name, size, digest in [
    ("Colo829-18_S3-sort.bam", 117078, "a03c7728b378d4066284ae23e4a69fbde9ff753c577ddaf92d85c9ac4e8e0c1c"),
    ("Colo829-18_S3-sort.bam.bai", 2096, "78795091c3cbb48c3f40d973a81316c1f1fad7a3a2d30033b16608199e7684b3"),
    ("Colo829-19_S4-sort.bam", 126505, "2456089e8d45cb9d7422539b390c2aaf95c8ebad66c22bcd5456db5b04afd04a"),
    ("Colo829-19_S4-sort.bam.bai", 2144, "8b589fcae9901ec8f87a7095fc9be159ca6c449b0b3a58b6b2cd19b849380931")]:
    FILES[name] = (RAW + BAM + name, size, digest)
for name, path, size, digest in [
    ("Simple", "Simple;hg19.fa;Colo829-18_S3-sort.bam;chr1;9922-10122;-p;.txt", 50310,
     "84b2045052f9c795a9dde2fc19596932dde2a2905b3036110cd7e4591b461794"),
    ("Somatic", "Somatic;hg19.fa;Colo829-18_S3-sort.bam-Colo829-19_S4-sort.bam;chr1;755917-756517;.txt", 4826,
     "e68c5ed17340c0e7b4375f5339ae70cab72069d43a80e14e9c0cfdfc834c975c"),
    ("Amplicon", "Amplicon;hg19.fa;Colo829-18_S3-sort.bam;chr1;933866-934466;933866-934466;-a 100.95 -D;.txt", 2514,
     "757f8137b9da8b04f207e2aa4ef9badf6220a715c6e90fe6bf671dfc7baeae1a")]:
    FILES[name + ".expected.txt"] = (RAW + quote(TEST + path, safe="/"), size, digest)


def verify(path, size, expected):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    if path.stat().st_size != size or h.hexdigest() != expected:
        raise ValueError("Unexpected public source size or checksum: " + path.name)


def recover(directory, receipt=None):
    directory.mkdir(exist_ok=True, parents=True)
    def one(item):
        name, (url, size, sha) = item
        path = directory / name
        if not path.exists():
            with TemporaryDirectory(dir=directory) as tmp:
                part = Path(tmp) / name
                with urlopen(url, timeout=120) as src, part.open("xb") as out:
                    shutil.copyfileobj(src, out, length=2**20)
                verify(part, size, sha)
                part.replace(path)
        verify(path, size, sha)
        return (name, mirror_original(path, name, dict(source=url, bytes=size, sha256=sha), PREFIX)) if receipt else (name, {})
    with ThreadPoolExecutor(max_workers=4) as pool:
        records = dict(pool.map(one, FILES.items()))
    if receipt:
        receipt.write_text(json.dumps(dict(release="1.8.3", source_commit=COMMIT,
            reference="UCSC hg19 chromosome 1, entire 249250621 bases",
            original_public_files=records), indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--receipt", type=Path)
    a = parser.parse_args()
    recover(a.directory, a.receipt)
