"""Archive the unchanged public LOVD source and licensed variant-only research dataset."""
import argparse
import hashlib
import json
import subprocess
import tarfile
from pathlib import Path

COMMIT = "759f5cdcd962325149f2ce7274f4a59897693e2a"
ARCHIVE = "LOVD3-3.0-30.tar.gz"
DATA = "benchmark_lovd_zenodo.txt"
INPUTS = {
    ARCHIVE: ("f24b6ebec4c0e6e64ef17b5ea72848ccf0798789b87a62ee7c12a512bc95db02", "https://codeload.github.com/LOVDnl/LOVD3/tar.gz/" + COMMIT, "GPL-3.0; exporter source permits version 3 or later"),
    DATA: ("d7aabefc3275004163d424d74107cffe2f345e803b10189462c0e54cfc37c781", "https://zenodo.org/api/records/7661195/files/benchmark_lovd_zenodo.txt/content", "CC BY 4.0; Emilie Pasche, Dataset of 803 variants from LOVD, doi:10.5281/zenodo.7661195"),
}
MEMBERS = ("LICENSE", "src/download.php", "src/import.php", "src/install/index.php", "src/install/inc-sql-tables.php", "tests/selenium_tests/admin_tests/verify_full_download.php", "tests/test_data_files/AdminTestSuiteResult.txt", "tests/test_data_files/ImportInsert.txt", "tests/test_data_files/ImportUpdate.txt", "tests/test_data_files/LOVD2_conversion/result_output.txt")

def hash_stream(stream):
    h = hashlib.sha256()
    size = 0
    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
        h.update(chunk)
        size += len(chunk)
    return size, h.hexdigest()

def archive(root, name):
    sha, url, license = INPUTS[name]
    path = root / name
    with path.open("rb") as stream:
        size, measured = hash_stream(stream)
    if sha != measured:
        raise ValueError("Original source checksum mismatch for " + name)
    uri = "gs://fhs-data/joehanes/omicsmatic/references/lovd/3.0-30/" + name
    describe = ["gcloud", "storage", "objects", "describe", uri, "--format=json"]
    status = subprocess.run(describe, capture_output=True)
    if status.returncode:
        subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri], check=True)
        status = subprocess.run(describe, capture_output=True, check=True)
    meta = json.loads(status.stdout)
    generation = str(meta["generation"])
    if not generation.isdigit() or int(meta["size"]) != size:
        raise ValueError("Unexpected archived size or generation")
    with subprocess.Popen(["gcloud", "storage", "cat", uri + "#" + generation], stdout=subprocess.PIPE) as child:
        readback = hash_stream(child.stdout)
        if child.wait() or readback != (size, sha):
            raise ValueError("Full generation readback differs")
    return {"name": name, "source": url, "terms": license, "bytes": size, "sha256": sha, "uri": uri,
            "generation": generation, "full_generation_readback_verified": True,
            "restore": ["gcloud", "storage", "cp", uri + "#" + generation, name]}

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    objects = [archive(a.refs, name) for name in INPUTS]
    members = {}
    with tarfile.open(a.refs / ARCHIVE) as tar:
        for name in MEMBERS:
            with tar.extractfile("LOVD3-" + COMMIT + "/" + name) as src:
                size, sha = hash_stream(src)
                members[name] = {"bytes": size, "sha256": sha}
    report = {"status": "PASS", "release": "3.0-30", "commit": COMMIT,
              "annotated_tag_object": "87863bf6da8c50f73a9a30ebc0f42e664bbd4a9e",
              "paper_data_doi": "10.5281/zenodo.7661195", "objects": objects, "original_archive_members": members}
    a.out.write_text(json.dumps(report, indent=2)+"\n")

if __name__ == "__main__":
    main()
