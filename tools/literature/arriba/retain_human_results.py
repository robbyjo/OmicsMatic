"""Retain byte-verified full SRR064286 Arriba reports on the authorized analysis host."""
import argparse
import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import tempfile

from run_human_validation import PROFILES, sha


def retain(work, destination, jar_digest, vcf_digest):
    work = work.resolve(strict=True)
    os.umask(0o077)
    if not all(re.fullmatch(r"[0-9a-f]{64}", digest) for digest in (jar_digest, vcf_digest)):
        raise ValueError("Expected independently verified SHA-256 for the package and VCF")
    destination.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    if destination.exists() or destination.parent.resolve() != destination.parent:
        raise ValueError("Choose a fresh absolute destination in a real directory")
    stage = Path(tempfile.mkdtemp(prefix=".mcf7-", dir=destination.parent))
    files, inputs = [], {}
    for version in ("1.2.0", "2.3.0"):
        direct = work / "direct" / (version + "-mcf7")
        package = work / "packaged" / (version + "-mcf7")
        dr = json.loads((direct / "qualification-complete.json").read_text())
        pr = json.loads((package / "qualification-complete.json").read_text())
        if dr["arriba_sha256"] != PROFILES[version][2] or pr["jar_sha256"] != jar_digest:
            raise ValueError("Released binary or qualified package mismatch")
        inputs[version] = {"direct": dr, "packaged": pr}
        (stage / version).mkdir(mode=0o700)
        names = ["fusions.tsv", "fusions.discarded.tsv"]
        if version == "2.3.0":
            names.append("fusions.vcf")
        for name in names:
            original = direct / name
            digest = sha(original)
            if name.endswith(".tsv"):
                if not (digest == dr["reports"][name] == pr["reports"][name] == sha(package / "results" / name)):
                    raise ValueError("Direct original and packaged report digests differ for " + name)
            elif digest != vcf_digest:
                raise ValueError("VCF differs from the independently compared original converter")
            relative = Path(version) / (name + ".gz")
            gz = stage / relative
            with original.open("rb") as f, gz.open("xb") as out:
                with gzip.GzipFile(filename="", fileobj=out, mode="wb", compresslevel=6, mtime=0) as z:
                    shutil.copyfileobj(f, z, 1 << 20)
            h = hashlib.sha256()
            size = 0
            with gzip.open(gz, "rb") as z:
                for block in iter(lambda: z.read(1 << 20), b""):
                    h.update(block)
                    size += len(block)
            if size != original.stat().st_size or h.hexdigest() != digest:
                raise ValueError("Retained gzip did not reproduce every source byte")
            files.append({"file": str(relative), "stored_bytes": gz.stat().st_size, "stored_sha256": sha(gz),
                          "uncompressed_bytes": size, "uncompressed_sha256": digest,
                          "restore": "gzip -dc " + shlex.quote(str(destination / relative)) + " > " + shlex.quote(name)})
    report = {"scope": "Complete original reports from the MCF-7 human breast cancer cell line SRR064286 and the original 2.3.0 VCF. All source TSV bytes matched the packaged caller and the VCF was independently compared with the native converter. The reports are retained privately on the authorized Linux host.",
              "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(), "root": str(destination),
              "files": files, "release_receipts": inputs, "permissions": "0700 directories and 0600 payloads"}
    (stage / "MANIFEST.json").write_text(json.dumps(report, indent=2) + "\n")
    os.rename(stage, destination)
    for item in files:
        path = destination / item["file"]
        if path.stat().st_mode & 0o077 or sha(path) != item["stored_sha256"]:
            raise ValueError("Final retained file permissions or SHA-256 differ")
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--destination", type=Path, required=True)
    p.add_argument("--jar-sha256", required=True)
    p.add_argument("--vcf-sha256", required=True)
    a = p.parse_args()
    result = retain(a.work, a.destination, a.jar_sha256, a.vcf_sha256)
    print(json.dumps({"root": str(a.destination), "manifest_sha256": sha(a.destination / "MANIFEST.json"),
                      "files": result["files"]}))
