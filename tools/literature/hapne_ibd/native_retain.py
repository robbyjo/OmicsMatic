"""Retain the measured chr22 preparation products and verify each member on the execution host."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile

from native_compare import ARM


def digest(stream):
    return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--receipt", type=Path, required=True)
    args = p.parse_args()
    os.umask(0o077)
    result = json.loads((args.work / "NATIVE-COMPARISON.json").read_text())
    if result["status"] != "PASS" or [r["cohort"] for r in result["panels"]] != ["CEU", "FIN"]:
        raise ValueError("Compare both measured cohorts successfully before retention.")
    paths = [args.work / "NATIVE-COMPARISON.json"]
    for cohort in ("CEU", "FIN"):
        base = args.work / cohort
        paths.extend([base / "upstream" / (ARM + ".vcf.gz"), base / "native/vcf" / (ARM + ".vcf.gz"),
                      base / "native/arm-variants.tsv", base / "by-coordinate/arm-counts.tsv"])
        for representation in ("original-segments", "java-split-segments"):
            for kind in ("ibd", "hbd"):
                paths.append(base / representation / (ARM + "." + kind + ".gz"))
        for first in sorted((base / "by-coordinate/HIST").glob("*.ibd.hist")):
            second = base / "by-file/HIST" / first.name
            if first.read_bytes() != second.read_bytes():
                raise ValueError("Histogram mismatch in " + first.name)
            paths.append(first)
        if len(list((base / "by-coordinate/HIST").glob("*.ibd.hist"))) != 39:
            raise ValueError("Incomplete arm set")
    members = {}
    for path in paths:
        with path.open("rb") as stream:
            members[path.relative_to(args.work).as_posix()] = dict(bytes=path.stat().st_size, sha256=digest(stream))
    archive = args.archive
    archive.parent.mkdir(parents=True, exist_ok=True)
    if not archive.exists():
        temp = archive.with_name(archive.name + ".partial-" + str(os.getpid()))
        try:
            with tarfile.open(temp, "x:gz", compresslevel=1) as output:
                for key in sorted(members):
                    output.add(args.work / key, arcname=key, recursive=False)
            os.link(temp, archive)
        finally:
            temp.unlink(missing_ok=True)
    with tarfile.open(archive) as saved:
        if sorted(saved.getnames()) != sorted(members):
            raise ValueError("Archive inventory differs from the verified scientific products")
        for name, info in members.items():
            with saved.extractfile(name) as stored:
                if saved.getmember(name).size != info["bytes"] or digest(stored) != info["sha256"]:
                    raise ValueError("Archive byte verification failed for " + name)
    with archive.open("rb") as file:
        checksum = digest(file)
    inventory = archive.with_suffix(archive.suffix + ".sha256.json")
    if not inventory.exists():
        with inventory.open("x") as file:
            json.dump(members, file, indent=2)
    elif json.loads(inventory.read_text()) != members:
        raise ValueError("Private inventory conflict")
    receipt = dict(status="PASS", jar_sha256=result["jar_sha256"], archive_bytes=archive.stat().st_size,
                   archive_sha256=checksum, fully_read_back_members=len(members),
                   uncompressed_bytes=sum(info["bytes"] for info in members.values()),
                   scope="Public CEU and FIN chr22 original and native splits, both detector call sets, and the 39 checked arm histograms per cohort. The two histogram interfaces produced byte-identical files.",
                   restore="On the authorized host, extract " + str(archive).replace(str(Path.home()), "~", 1) +
                           " into a new directory. Verify the archive SHA-256 and each member against the adjacent .sha256.json file.")
    args.receipt.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
