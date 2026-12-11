"""Create or read back the generation-pinned public FragPipe study references on the authorized host."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/fragpipe/P133/"
PRIDE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2025/08/PXD066297/"
ZENODO = "https://zenodo.org/api/records/15678438/files/masspec_post_process_sgPTGES3.tar/content"
PRIDE_API = "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD066297/files?pageSize=100"
REFERENCES = {
    "P027.xml": ("5c7736fa8079efb345b09556dc4290f29b89ffc1ea02f7c7026616798b8c6fa1", 249823),
    "P133.xml": ("f70438623e8599bd86e6c1b747ee584bd36e8afbc84d715badca1641edf29f25", 241305),
    "pride-files.json": ("4dca95ecda9d84230dd5a2bdaac65cb9b3aecc0a8d841084b8e97c1ac6809ff5", 9971),
    "PXD066297_community_annotated.sdrf.tsv": ("728058755d8499c5a35d40a68b59434063cd43ee89c5a6647b57ad40f44ec61a", 5795),
    "submission.px_1": ("0229bbb501b49960ad5b599122e9b89b8bc39344663f343d4de4df308e460bf7", 4883),
    "2023-04-10-decoys-uniprot_hum_proteome.fasta": ("237d5c0d23923b5ee8e57b1a2528d82f203be63f1b628b7d802bb1c8a1c50034", 4568),
    "masspec_post_process_sgPTGES3.tar": ("31801c7d49128db7a42a03051f551a7977380c9e986d5a7b632aceb73e46cd61", 808960),
}


def object_uri(name, sha):
    prefix = PREFIX.replace("/P133/", "/P027/") if name == "P027.xml" else PREFIX
    return prefix + sha[:16] + "/" + name


def source_url(name):
    explicit = {"masspec_post_process_sgPTGES3.tar": ZENODO, "pride-files.json": PRIDE_API,
                "P027.xml": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12779559/fullTextXML",
                "P133.xml": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12695660/fullTextXML"}
    return explicit.get(name, PRIDE + name)


def gcloud(*args):
    return subprocess.check_output(["gcloud", "storage", *args])


def verify(record):
    name = record["name"]
    sha, size = REFERENCES[name]
    if record["uri"] != object_uri(name, sha) or not record["generation"].isdigit():
        raise ValueError("Invalid stored generation: " + name)
    pin = record["uri"] + "#" + record["generation"]
    raw = gcloud("cat", pin)
    if len(raw) != size or hashlib.sha256(raw).hexdigest() != sha:
        raise ValueError("Pinned object does not match the upstream bytes: " + name)
    meta = json.loads(gcloud("objects", "describe", pin, "--format=json"))
    if str(meta["generation"]) != record["generation"] or int(meta["size"]) != size:
        raise ValueError("GCS metadata differs: " + name)
    return dict(record, crc32c=meta["crc32c_hash"], md5=meta["md5_hash"], full_generation_readback=True,
                restore=["gcloud", "storage", "cp", pin, name])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--raw", type=Path, help="Register these original files. Omit for readback only.")
    args = parser.parse_args()
    if not args.raw:
        records = json.loads(args.receipt.read_bytes())["objects"]
        if {r["name"] for r in records} != set(REFERENCES) or len(records) != len(REFERENCES):
            raise ValueError("Incomplete registration")
        for r in records:
            verify(r)
        return
    if args.receipt.exists():
        raise FileExistsError(args.receipt)
    records = []
    for name, (sha, size) in REFERENCES.items():
        raw = (args.raw / name).read_bytes()
        if len(raw) != size or hashlib.sha256(raw).hexdigest() != sha:
            raise ValueError("Unrecognized source: " + name)
        uri = object_uri(name, sha)
        # Create only. On a concurrent/existing object, read and verify its exact current generation.
        result = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(args.raw / name), uri],
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        desc = subprocess.run(["gcloud", "storage", "objects", "describe", uri, "--format=value(generation)"],
                              capture_output=True, text=True)
        if desc.returncode or not desc.stdout.strip().isdigit():
            raise RuntimeError("Unable to register " + uri + ": " + result.stderr.decode(errors="replace") + desc.stderr)
        record = dict(name=name, uri=uri, generation=desc.stdout.strip(), bytes=size, sha256=sha,
                      source=source_url(name))
        records.append(verify(record))
    with args.receipt.open("x", encoding="utf-8") as out:
        json.dump({"verified_utc": datetime.now(timezone.utc).isoformat(), "objects": records}, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
