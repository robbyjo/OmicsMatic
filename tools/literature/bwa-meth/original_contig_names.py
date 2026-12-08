"""Reproduce BWA-meth 0.2.2 contig-name discrepancies on published GM12878 reads."""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(root, bin_dir, dest):
    fasta, reads = (root / "human/locus" / x for x in ("chr1.fa", "gm12878-GEM.fastq.gz"))
    name, sequence = fasta.read_bytes().split(b"\n", 1)
    assert name == b">chr1"
    dest.mkdir(mode=0o700)
    env = {**os.environ, "PATH": str(bin_dir) + ":" + os.environ["PATH"], "PYTHONNOUSERSITE": "1"}
    cases = {}
    for label, identifier in [("baseline", "chr1"), ("r_prefix", "rchr1"), ("f_prefix", "fchr1"),
                              ("region_colon", "chr1:1-300000"), ("alias", "rchr1")]:
        case = dest / label
        case.mkdir()
        with (case / "ref.fa").open("wb") as out:
            if label == "alias":
                # An equally long all-N decoy with no known nucleotide matches.
                out.write(b">chr1\n")
                for line in sequence.splitlines():
                    out.write(b"N" * len(line) + b"\n")
            out.write(b">" + identifier.encode() + b"\n" + sequence)
        (case / "reads.fastq.gz").symlink_to(reads)
        sam = case / "alignment.sam"
        with (case / "original.log").open("wb") as log, sam.open("wb") as out:
            subprocess.run([bin_dir / "bwameth.py", "index", "ref.fa"], cwd=case, env=env,
                           stdout=log, stderr=log, check=True)
            subprocess.run([bin_dir / "bwameth.py", "--threads", "1", "--read-group", "GM12878",
                            "--reference", "ref.fa", "reads.fastq.gz"], cwd=case, env=env,
                           stdout=out, stderr=log, check=True)
        dictionary, mapped, primary = [], Counter(), 0
        with sam.open() as buf:
            for line in buf:
                columns = line.rstrip().split("\t")
                if line.startswith("@SQ\t"):
                    dictionary.extend(f[3:] for f in columns if f.startswith("SN:"))
                elif not line.startswith("@") and not int(columns[1]) & 0x900:
                    primary += 1
                    if not int(columns[1]) & 4:
                        mapped[columns[2]] += 1
        count = sum(mapped.values())
        expected_header = ["chr1", "rchr1"] if label == "alias" else ["chr1" if label == "region_colon" else identifier]
        assert dictionary == expected_header and primary == 512 and count > 0, (label, dictionary, primary, mapped)
        assert set(mapped) == {identifier if label == "region_colon" else "chr1"}, (label, mapped)
        cases[label] = dict(input_reference_id=identifier, all_n_decoy=label == "alias",
                            sam_header_names=dictionary, primary=primary, mapped_primary=count,
                            reported_mapped_names=dict(mapped), original_sam_sha256=sha(sam))
    report = dict(status="PASS", release="0.2.2", commit="eb91baf0ebccf7a5b1ef17b6aae3c560a5776829",
                  reference="First 300,000 bases of GRCh38 chr1", reference_sha256=sha(fasta),
                  source="512 real GM12878 reads from ENCODE ENCFF205TUV; see ORIGINAL-LOCUS-REFERENCE.json",
                  reads_sha256=sha(reads), cases=cases)
    (dest / "ORIGINAL-CONTIG-NAMES.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("qualification_root", type=Path)
    parser.add_argument("runtime_bin", type=Path)
    parser.add_argument("new_destination", type=Path)
    args = parser.parse_args()
    check(args.qualification_root.resolve(), args.runtime_bin.resolve(), args.new_destination.resolve())
