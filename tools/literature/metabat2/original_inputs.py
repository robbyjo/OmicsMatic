"""Build source-labelled freshwater contigs and BAMs from complete, accession-verified public files."""

import argparse
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import subprocess


TAXA = ("PCC7942", "PCC6803", "PCC6301", "UTEX2973")
READS = ("SRR21512102", "SRR9843033")


def digest(path, algorithm="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def fasta_records(path):
    with gzip.open(path, "rt") as stream:
        name, bases = None, []
        for line in stream:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(bases)
                name, bases = line[1:].split()[0], []
            else:
                bases.append(line.strip())
        if name is not None:
            yield name, "".join(bases)


def make_assemblies(inputs, refs, out):
    lengths = {}
    with (out / "four.fa").open("x") as four, (out / "two.fa").open("x") as two, (out / "truth.tsv").open("x") as truth:
        truth.write("contig\tsource\treplicon\tstart0\tend0\n")
        for label in TAXA:
            row = refs["metadata"]["taxa"][label]
            name = row["genomic_gzip_name"]
            assert digest(inputs / name) == refs["files"][name]["sha256"]
            for replicon, sequence in fasta_records(inputs / name):
                for start in range(0, len(sequence), 20000):
                    fragment = sequence[start:start + 20000]
                    ident = f"{label}.{replicon}.{start + 1}"
                    assert ident not in lengths
                    lengths[ident] = (label, len(fragment))
                    record = f">{ident}\n{fragment}\n"
                    four.write(record)
                    if label in TAXA[:2]:
                        two.write(record)
                    truth.write(f"{ident}\t{label}\t{replicon}\t{start}\t{start + len(fragment)}\n")
    with (out / "controlled-depth.tsv").open("x") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        headings = [value for g in TAXA for value in ("sim-" + g, "sim-" + g + "-var")]
        writer.writerow(["contigName", "contigLen", "totalAvgDepth", *headings])
        for ident, (label, length) in lengths.items():
            means = [30 if g == label else 2 for g in TAXA]
            writer.writerow([ident, length, sum(means), *[v for mean in means for v in (mean, mean)]])
    return lengths


def subset_fastq(src, dest, limit):
    count = 0
    with gzip.open(src, "rb") as original, dest.open("xb") as target:
        while count < limit:
            group = list(itertools.islice(original, 4))
            if not group:
                break
            assert len(group) == 4 and group[0].startswith(b"@") and group[2].startswith(b"+")
            target.writelines(group)
            count += 1
    return count


def prepare_reads(inputs, out, bwa, samtools, limit):
    assembly = out / "two.fa"
    subprocess.run([bwa, "index", assembly], check=True)
    libraries = {}
    with (out / "bams.list").open("x") as listing:
        for accession in READS:
            row, = json.loads((inputs / (accession + ".json")).read_bytes())
            assert row["run_accession"] == accession and row["library_layout"] == "PAIRED"
            assert "wild type" in row["experiment_title"].lower() or row["experiment_title"].endswith("WT")
            reads, counts = [], []
            for column, (url, md5, size) in enumerate(zip(row["fastq_ftp"].split(";"), row["fastq_md5"].split(";"),
                                                        row["fastq_bytes"].split(";")), start=1):
                src = inputs / url.rsplit("/", 1)[1]
                assert src.stat().st_size == int(size) and digest(src, "md5") == md5
                dest = out / f"{accession}.{column}.fq"
                counts.append(subset_fastq(src, dest, limit))
                reads.append(dest)
            assert counts[0] == counts[1] and counts[0] > 0
            bam = out / (accession + ".bam")
            with (out / (accession + ".bwa.log")).open("x") as log:
                with subprocess.Popen([bwa, "mem", "-t", "4", assembly, *reads], stdout=subprocess.PIPE, stderr=log) as mapper:
                    subprocess.run([samtools, "sort", "-@", "2", "-o", bam, "-"], stdin=mapper.stdout, check=True)
                    mapper.stdout.close()
                    assert mapper.wait() == 0
            subprocess.run([samtools, "index", bam], check=True)
            def count(mask):
                return int(subprocess.check_output([samtools, "view", "-c", "-F", str(mask), bam]))
            libraries[accession] = dict(pairs_used=counts[0], maximum_pairs=limit, primary_alignment_records=count(0x900),
                                        primary_mapped_records=count(0x904), bam_sha256=digest(bam))
            listing.write(str(bam.resolve()) + "\n")
    return libraries


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", required=True, type=Path)
    p.add_argument("--freshwater-references", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--bwa", required=True)
    p.add_argument("--samtools", default="samtools")
    p.add_argument("--read-pairs", type=int, default=250000)
    a = p.parse_args()
    if a.read_pairs < 1:
        p.error("--read-pairs must be positive")
    a.out = a.out.resolve()
    a.out.mkdir(mode=0o700)
    refs = json.loads(a.freshwater_references.read_text())
    lens = make_assemblies(a.inputs, refs, a.out)
    organisms = {g: dict(contigs=sum(v[0] == g for v in lens.values()), bases=sum(v[1] for v in lens.values() if v[0] == g))
                 for g in TAXA}
    assert all(organisms[g]["bases"] == refs["metadata"]["taxa"][g]["total_bp"] for g in TAXA)
    runs = prepare_reads(a.inputs, a.out, a.bwa, a.samtools, a.read_pairs)
    (a.out / "inputs.json").write_text(json.dumps(dict(fragment_size=20000, genomes=organisms, reads=runs), indent=2) + "\n")


if __name__ == "__main__":
    main()
