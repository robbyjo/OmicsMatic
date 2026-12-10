"""Prepare HISAT2, StringTie and human chromosome 22 annotation for the public GSE272900 read comparison."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile

INDEX = "https://genome-idx.s3.amazonaws.com/hisat/grch38_genome.tar.gz"
INDEX_BYTES = 4210306865
INDEX_ETAG = "9401f319a25c319ef9e1fb78e7c938a0-502"
ANNOTATION = "gs://fhs-data/joehanes/omicsmatic/references/gviz/P153-P227-figures-v1/gencode.v31.annotation.gtf.gz#1796506961860080"
ANNOTATION_HASH = "35d4f6bfb36e771825e38efeee5357617433aae60ecb978d3a4e692aaac1143f"
PACKAGES = {
    "hisat2": ("2.2.1-4", "1dd4117958d86350de97080d8d7e0022ea7fc38f487d0ca6432030849902c3b2"),
    "stringtie": ("2.2.1+ds-3build2", "2460147b6ca0e8f9ff808aed45d6651234410f0920ef5f0eb9eee4bf50744bfc")
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def prepare(folder):
    folder.mkdir(exist_ok=True)
    private = folder / "private-ubuntu"
    private.mkdir(exist_ok=True)
    for name, (version, expected) in PACKAGES.items():
        deb = private / f"{name}_{version}_amd64.deb"
        if not deb.exists():
            subprocess.run(["apt-get", "download", f"{name}={version}"], cwd=private, check=True)
        if sha(deb) != expected:
            raise ValueError("Ubuntu package checksum mismatch: " + name)
        subprocess.run(["dpkg-deb", "-x", deb, private], check=True)
    archive = folder / "grch38_genome.tar.gz"
    if not archive.exists() or archive.stat().st_size < INDEX_BYTES:
        subprocess.run(["curl", "-fLsS", "--retry", "4", "--continue-at", "-", "--output", str(archive), INDEX], check=True)
    multipart = hashlib.md5()
    parts = 0
    with archive.open("rb") as f:
        while chunk := f.read(8 * 1024 * 1024):
            multipart.update(hashlib.md5(chunk).digest())
            parts += 1
    if archive.stat().st_size != INDEX_BYTES or f"{multipart.hexdigest()}-{parts}" != INDEX_ETAG:
        raise ValueError("Genome archive failed the publisher's byte count or multipart ETag")
    genome = folder / "hisat-index"
    genome.mkdir(exist_ok=True)
    members = {}
    with tarfile.open(archive, "r|gz") as tf:
        for member in tf:
            if member.isfile() and member.name.endswith(".ht2"):
                name = Path(member.name).name
                if name in members or name not in {f"genome.{i}.ht2" for i in range(1, 9)}:
                    raise ValueError("Unexpected HISAT2 index member: " + name)
                with tf.extractfile(member) as src, (genome / name).open("wb") as out:
                    shutil.copyfileobj(src, out, 4 * 1024 * 1024)
                members[name] = sha(genome / name)
    if len(members) != 8:
        raise ValueError("Incomplete HISAT2 index")
    names = subprocess.check_output([private / "usr/bin/hisat2-inspect-s", "-n", genome / "genome"], text=True).splitlines()
    chrom, = (n.split()[0] for n in names if n.split()[0] in {"22", "chr22"})
    annotation = folder / "gencode.v31.annotation.gtf.gz"
    if not annotation.exists():
        subprocess.run(["gcloud", "storage", "cp", ANNOTATION, str(annotation)], check=True)
    if sha(annotation) != ANNOTATION_HASH:
        raise ValueError("GENCODE annotation checksum mismatch")
    selected = folder / "gencode.v31.chr22.gtf"
    counts = {}
    with gzip.open(annotation, "rt") as inp, selected.open("w") as out:
        for row in inp:
            if row.startswith("chr22\t"):
                kind = row.split("\t", 3)[2]
                counts[kind] = counts.get(kind, 0) + 1
                out.write(chrom + row[5:])
    if min(counts.get(k, 0) for k in ("gene", "transcript", "exon")) <= 0:
        raise ValueError("GENCODE chromosome 22 has no gene, transcript or exon rows")
    report = dict(index_url=INDEX, index_bytes=INDEX_BYTES, index_etag=INDEX_ETAG, index_sha256=sha(archive),
                  index_members=members, reference_sequence_count=len(names), selected_contig=chrom, gencode_source=ANNOTATION,
                  gencode_sha256=ANNOTATION_HASH, chromosome_annotation_sha256=sha(selected),
                  chromosome_annotation_features=counts, packages=PACKAGES)
    (folder / "references.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, required=True)
    args = parser.parse_args()
    try:
        prepare(args.directory.resolve())
    except (PermissionError, FileNotFoundError) as exc:
        print(f"SKIP3. Cannot prepare the private P223 reference: {exc}. "
              "Use a writable directory on Ubuntu 24.04 amd64 with apt-get, dpkg-deb, curl and gcloud, "
              "then restore the documented GCS objects. The read analysis was skipped.", file=sys.stderr)
        raise SystemExit(3)
    except subprocess.CalledProcessError as exc:
        if exc.cmd[0] in ("apt-get", "dpkg-deb", "curl", "gcloud"):
            print(f"SKIP3. Required setup command {exc.cmd[0]} exited {exc.returncode}. "
                  "Check package availability, network access and reference-read permission, then rerun setup.",
                  file=sys.stderr)
            raise SystemExit(3)
        print(f"FAIL2. Reference validation command failed: {exc}. Inspect the input index.", file=sys.stderr)
        raise SystemExit(2)
    except (ValueError, tarfile.TarError) as exc:
        print(f"FAIL2. Invalid reference: {exc}. Restore the matching Ubuntu package, genome index or GTF listed in P223-INDEX.json and retry.", file=sys.stderr)
        raise SystemExit(2)
