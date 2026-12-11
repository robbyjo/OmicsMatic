"""Register or verify the exact public files used for the four-paper DRAGEN source comparison."""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import subprocess


PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/dragen/published-studies/"


def cat_verify(pins, records):
    with subprocess.Popen(["gcloud", "storage", "cat", *pins], stdout=subprocess.PIPE) as proc:
        for row in records:
            data = proc.stdout.read(row["bytes"])
            if len(data) != row["bytes"] or hashlib.sha256(data).hexdigest() != row["sha256"]:
                raise ValueError("Complete readback differs: " + row["name"])
        if proc.stdout.read(1):
            raise ValueError("Unexpected bytes following the registered reference set")
        if proc.wait():
            raise RuntimeError("GCS reference readback exited unsuccessfully")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--raw", type=Path, help="Create missing reference objects using these original files")
    args = parser.parse_args()
    manifest = args.inputs.read_bytes()
    rows = json.loads(manifest)
    if {r["name"] for r in rows} != {"P029.xml", "P073.xml", "P208.xml", "P222.xml", "P208.xlsx",
                                     "P222.xlsx", "P029-series.soft", "P029-counts.txt.gz", "P073-code.tar.gz"}:
        raise ValueError("Unexpected study reference inputs")
    prefix = PREFIX + hashlib.sha256(manifest).hexdigest()[:16] + "/"
    if not args.raw:
        receipt = json.loads(args.receipt.read_bytes())
        pins = [r["uri"] + "#" + r["generation"] for r in receipt["objects"]]
        for pin, original in zip(pins, rows, strict=True):
            base, generation = pin.rsplit("#", 1)
            if base != prefix + original["name"] or not generation.isdigit():
                raise ValueError("Unexpected cloud reference")
        cat_verify(pins, rows)
        return
    if args.receipt.exists():
        raise FileExistsError(args.receipt)
    paths = [args.raw / r["name"] for r in rows]
    for path, row in zip(paths, rows):
        data = path.read_bytes()
        if (len(data), hashlib.sha256(data).hexdigest()) != (row["bytes"], row["sha256"]):
            raise ValueError("Unrecognized source bytes: " + row["name"])
    upload = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", *map(str, paths), prefix],
                            capture_output=True)
    # Existing immutable sources can make cp report a failed precondition. Verify all destination bytes.
    listed = subprocess.run(["gcloud", "storage", "ls", "--json", prefix + "*"], capture_output=True)
    if listed.returncode:
        raise RuntimeError("Reference registration failed: " + upload.stderr.decode(errors="replace") + listed.stderr.decode(errors="replace"))
    metadata = {entry["metadata"]["name"]: entry["metadata"] for entry in json.loads(listed.stdout)
                if entry["type"] == "cloud_object"}
    objects, pins = [], []
    for r in rows:
        uri = prefix + r["name"]
        meta = metadata[uri.removeprefix("gs://fhs-data/")]
        if int(meta["size"]) != r["bytes"] or meta["bucket"] != "fhs-data" or not meta["generation"].isdigit():
            raise ValueError("Generation or byte count mismatch: " + r["name"])
        pin = uri + "#" + meta["generation"]
        pins.append(pin)
        objects.append(dict(r, uri=uri, generation=meta["generation"], crc32c_base64=meta["crc32c"],
                            md5_base64=meta["md5Hash"], full_generation_readback=True,
                            restore=["gcloud", "storage", "cp", pin, r["name"]]))
    cat_verify(pins, rows)
    receipt = dict(status="PASS", verified_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                   objects=objects, verified_bytes=sum(r["bytes"] for r in rows))
    with args.receipt.open("x", encoding="utf-8", newline="\n") as output:
        json.dump(receipt, output, indent=2)
        output.write("\n")


if __name__ == "__main__":
    main()
