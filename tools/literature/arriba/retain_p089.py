"""Keep the two full, byte-verified P089 lymphoma caller/VCF results on the analysis host."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import tempfile


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def retain(work, destination):
    work = work.resolve(strict=True)
    os.umask(0o077)
    destination.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    if destination.exists() or destination.parent.resolve() != destination.parent:
        raise ValueError("Use a fresh absolute destination under a real directory")
    qualification = json.loads((work / "P089-STUDY.json").read_bytes())
    stage = Path(tempfile.mkdtemp(prefix=".p089-", dir=destination.parent))
    files = []
    for cell in ("SUDHL6", "RCK8"):
        base = work / cell
        record = qualification["results"][cell]
        tsv = record["caller_comparison"]["tables"]
        vcf = record["downstream_vcf_comparison"]["results"]["source_table"]
        (stage / cell).mkdir()
        for name, original, comparison, pinned in (
            ("fusions.tsv", base / "upstream/fusions.tsv", base / "packaged/results/fusions.tsv", tsv["fusions.tsv"]["sha256"]),
            ("fusions.discarded.tsv", base / "upstream/fusions.discarded.tsv", base / "packaged/results/fusions.discarded.tsv", tsv["fusions.discarded.tsv"]["sha256"]),
            ("fusions.vcf", base / "vcf/original.vcf", base / "vcf/java/results/fusions.vcf", vcf["equal_vcf_sha256"]),
        ):
            if not digest(original) == digest(comparison) == pinned:
                raise ValueError("Source comparison differs for " + cell + "/" + name)
            rel = Path(cell) / (name + ".gz")
            target = stage / rel
            with original.open("rb") as stream, target.open("xb") as out:
                with gzip.GzipFile(fileobj=out, mode="wb", filename="", mtime=0, compresslevel=6) as g:
                    shutil.copyfileobj(stream, g, 1024*1024)
            with gzip.open(target, "rb") as g:
                if hashlib.file_digest(g, "sha256").hexdigest() != pinned:
                    raise ValueError("Retained data changed on readback")
            files.append({"file": str(rel), "uncompressed_bytes": original.stat().st_size, "uncompressed_sha256": pinned,
                          "stored_bytes": target.stat().st_size, "stored_sha256": digest(target),
                          "restore_command": "gzip -dc " + shlex.quote(str(destination / rel)) + " > " + shlex.quote(name)})
    rec = {"scope": "Original passing and discarded Arriba 2.3.0 calls and VCF reports for the two public P089 lymphoma cell lines, each byte-matched against the corresponding packaged command. All six reports are private to the existing authorized analysis host.",
           "qualification_sha256": digest(work / "P089-STUDY.json"), "root": str(destination),
           "access": "0700 directories and 0600 files; no derived results transferred to GCS.", "files": files}
    (stage / "MANIFEST.json").write_text(json.dumps(rec, indent=2) + "\n")
    os.rename(stage, destination)
    for f in files:
        path = destination / f["file"]
        if path.stat().st_mode & 0o077 or digest(path) != f["stored_sha256"]:
            raise ValueError("Final saved results wrong permissions or digest")
    return rec


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--destination", type=Path, required=True)
    p.add_argument("--receipt", type=Path, required=True)
    a = p.parse_args()
    if a.receipt.exists():
        p.error("Choose a new receipt filename")
    report = retain(a.work, a.destination)
    with a.receipt.open("x") as out:
        json.dump(report, out, indent=2)
        out.write("\n")
