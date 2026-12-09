"""Archive unmodified public P134 inputs and verify each immutable GCS generation."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13553295.1/"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE159nnn/GSE159918/suppl/"
BASE = "gs://fhs-data/joehanes/omicsmatic/references/viper-activity/P134-v1/"
NETWORK = "regulonpaad.rda"
FILES = {
    "PMC13553295.1.pdf": (PMC, 9974693, "5f8e023fc8441f5bb8cb2f52c4f88c668a2152da9f01370729b6562e59090102"),
    "41588_2026_2714_MOESM1_ESM.pdf": (PMC, 1638997, "8073d2bc0d0d240bc47366df4926b678323b5a4c5070a814b5cea38a2b21d266"),
    "41588_2026_2714_MOESM3_ESM.xlsx": (PMC, 2043348, "ec05e24e2b5f9c384cb7b806f78607bd662bd93940d98b10fb8c1aef0a95d4ec"),
    "GSE159918_raw_count_matrix_1.csv.gz": (GEO, 259369, "c9aba91d0019e45728c35229fa232afb1e5b1bb2efc12f601a8f6e09d268bc24"),
    "GSE159918_raw_count_matrix_2.csv.gz": (GEO, 176400, "086b2bb89b20cb296b508aa233d428044ab907b4e24eb64759ac828606e2eca2"),
    NETWORK: ("https://zenodo.org/api/records/22918956/files/", 9172179, "40d7e2858cc796c41dc9cf4c5c155eca438122154033183bd0bd559752c2bad3"),
}


def archive(directory):
    result = []
    for name, (base, size, digest) in FILES.items():
        source = base + name + ("/content" if name == NETWORK else "")
        local = directory / name
        if not local.is_file():
            data = urllib.request.urlopen(source, timeout=60).read(size + 1)
            if len(data) != size or hashlib.sha256(data).hexdigest() != digest:
                raise ValueError("Changed source: " + name)
            with local.open("xb") as stream:
                stream.write(data)
        data = local.read_bytes()
        if len(data) != size or hashlib.sha256(data).hexdigest() != digest:
            raise ValueError("Unexpected local input: " + name)
        uri = BASE + name
        cmd = ["gcloud", "storage", "objects", "describe", uri, "--format=json"]
        stat = subprocess.run(cmd, capture_output=True)
        if stat.returncode:
            subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(local), uri], check=True)
            stat = subprocess.run(cmd, capture_output=True, check=True)
        info = json.loads(stat.stdout)
        version = uri + "#" + str(info["generation"])
        restored = subprocess.check_output(["gcloud", "storage", "cat", version])
        if restored != data:
            raise ValueError("Full-generation readback differs: " + version)
        record = dict(local_name=name, source=source, bytes=size, sha256=digest, uri=uri,
                      generation=str(info["generation"]), gcs_crc32c=info["crc32c_hash"],
                      restore=["gcloud", "storage", "cp", version, name], full_generation_readback=True)
        if name == NETWORK:
            blob = hashlib.sha1(b"blob " + str(size).encode() + b"\0" + data).hexdigest()
            if blob != "70cc2f50744b6f4c834e91aa6124f49ba84fbbc7":
                raise ValueError("PAAD differs from the cited version's Git data object")
            record.update(attribution="Federico M. Giorgi, Mariano J. Alvarez and Andrea Califano, aracne.networks",
                          dataset_license="CC-BY-NC-ND-4.0", dataset_doi="10.5281/zenodo.22918956",
                          archived_form="Unmodified original data file", cited_data_version="1.14.0",
                          bioconductor_commit="b73d69aadc3339d738c96a1b73b7a0783ce17725",
                          git_data_path="data/regulonpaad.rda", git_blob_sha1=blob)
        result.append(record)
    return dict(paper="P134", objects=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.refs.mkdir(exist_ok=True)
    result = archive(args.refs)
    with args.output.open("x") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
