"""Restore the PXD083610 FragPipe report release, or compare both Reprint files to the packaged Java command."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import struct
from urllib.request import Request, urlopen
import zipfile
import zlib
import io

ARCHIVE = "https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/10/PXD083610/ID24328_FragPipe_Result.zip"
REMOTE_SIZE = 623407550
CENTRAL = 623361306
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/fragpipe/PXD083610/"
FILES = {
    "combined_protein.tsv": "13dc1df779d52fd77f75f724ef2e23d528c94d1c129fc60d59c6ca92499f8d22",
    "experiment_annotation.tsv": "97453a1f41252b4f5ac28cbdec3cef02454712691847b20de15dfd2ea08297cb",
    "reprint.int.tsv": "adc62e7457a9a52a5d815b101b23552ae4097b5df8bede3eb7467a0191deafef",
    "reprint.spc.tsv": "3edf94088307947f80ac40e5220adcc83ce85d3c2d7b0341a251b54414f8e5f6",
    "fragpipe.workflow": "ed02c932cd483fabfbafbe7203f9c0c8ede809674cf5497ad5fffccf0bf2e7a0",
    "log_2025-01-07_15-58-23.txt": "9ee6584a77f1b47141c173ec5e24140bbfccc7683b8d7a2d6028609aa278c7cd",
}


def range_bytes(start, end):
    request = Request(ARCHIVE, headers={"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"})
    with urlopen(request, timeout=90) as response:
        if response.status != 206 or response.headers["Content-Range"] != f"bytes {start}-{end}/{REMOTE_SIZE}":
            raise ValueError("Archive size or HTTP range handling changed")
        data = response.read()
    if len(data) != end - start + 1:
        raise IOError("Truncated ZIP range")
    return data


def digest(data):
    return hashlib.sha256(data).hexdigest()


def restore(directory):
    directory.mkdir(exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(range_bytes(CENTRAL, REMOTE_SIZE - 1))) as index:
        for name, sha in FILES.items():
            dest = directory / name
            if dest.exists():
                if digest(dest.read_bytes()) != sha:
                    raise FileExistsError(dest)
                continue
            info = index.getinfo("fp_protein_lfq/" + name)
            start = CENTRAL + info.header_offset
            head = range_bytes(start, start + 29)
            if head[:4] != b"PK\x03\x04" or info.compress_type != zipfile.ZIP_DEFLATED:
                raise ValueError("Unexpected archive layout")
            name_length, extra_length = struct.unpack_from("<HH", head, 26)
            body = range_bytes(start + 30, start + 29 + name_length + extra_length + info.compress_size)
            if body[:name_length].decode() != info.filename:
                raise ValueError("ZIP member name mismatch")
            content = zlib.decompress(body[name_length + extra_length:], -15)
            if len(content) != info.file_size or zlib.crc32(content) != info.CRC or digest(content) != sha:
                raise ValueError("ZIP member checksum failed: " + name)
            with dest.open("xb") as out:
                out.write(content)


def verify_sources(directory):
    for name, sha in FILES.items():
        if digest((directory / name).read_bytes()) != sha:
            raise ValueError("Changed source bytes: " + name)


def qualify(directory, jar, java, output):
    verify_sources(directory)
    log = (directory / "log_2025-01-07_15-58-23.txt").read_text(encoding="utf8")
    versions = ["FragPipe version 22.0", "IonQuant version 1.10.27", "Philosopher version 5.1.1"]
    if not all(v in log for v in versions):
        raise ValueError("Unexpected workflow version")
    subprocess.run([java, "-jar", str(jar), "fragpipe", "reprint", "--input", str(directory / "combined_protein.tsv"),
                    "--annotation", str(directory / "experiment_annotation.tsv"), "--out", str(output)], check=True)
    result = {"accession": "PXD083610", "versions": versions, "jar_sha256": digest(jar.read_bytes()), "reports": {}}
    for name, expected_rows, prefix in [("reprint.spc.tsv", 6118, 3), ("reprint.int.tsv", 5816, 2)]:
        expected = (directory / name).read_bytes()
        observed = (output / name).read_bytes()
        lines = expected.splitlines()
        if len(lines) != expected_rows + 2 or any(len(row.split(b"\t")) != 14 + prefix for row in lines) or observed != expected:
            raise ValueError("Packaged report differs from published report: " + name)
        result["reports"][name] = {"source_sha256": FILES[name], "java_sha256": digest(observed), "matched_bytes": len(observed),
                                   "protein_groups": expected_rows, "experiments": 14, "matched_numeric_cells": expected_rows * 14}
    result.update(status="PASS", all_zero_intensity_groups_omitted=302, search_rerun=False)
    return result


def archive(directory, receipt):
    verify_sources(directory)
    objects = []
    for name, sha in FILES.items():
        local = directory / name
        uri = PREFIX + sha[:16] + "/" + name
        result = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(local), uri], capture_output=True)
        desc = json.loads(subprocess.check_output(["gcloud", "storage", "objects", "describe", uri, "--format=json"]))
        generation = str(desc["generation"])
        pin = uri + "#" + generation
        if not generation.isdigit() or int(desc["size"]) != local.stat().st_size:
            raise ValueError("Generation or length mismatch for " + name)
        readback = subprocess.check_output(["gcloud", "storage", "cat", pin])
        if digest(readback) != sha:
            raise ValueError("Full readback SHA-256 mismatch for " + name)
        objects.append(dict(name=name, source=ARCHIVE, archive_member="fp_protein_lfq/" + name, bytes=len(readback),
                            sha256=sha, uri=uri, generation=generation, crc32c=desc["crc32c_hash"], md5=desc["md5_hash"],
                            creation_exit=result.returncode, full_generation_readback=True, restore=["gcloud", "storage", "cp", pin, name]))
    with receipt.open("x", encoding="utf-8") as stream:
        json.dump({"objects": objects}, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    fetch = sub.add_parser("restore")
    fetch.add_argument("directory", type=Path)
    reg = sub.add_parser("archive")
    reg.add_argument("directory", type=Path)
    reg.add_argument("new_receipt", type=Path)
    check = sub.add_parser("qualify")
    check.add_argument("directory", type=Path)
    check.add_argument("jar", type=Path)
    check.add_argument("new_output", type=Path)
    check.add_argument("--java", default="java")
    args = parser.parse_args()
    if args.operation == "restore":
        restore(args.directory)
    elif args.operation == "archive":
        archive(args.directory, args.new_receipt)
    else:
        result = qualify(args.directory, args.jar, args.java, args.new_output)
        (args.new_output / "reprint-qualification.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
