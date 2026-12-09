"""Realign public Shimao mitochondrial reads to NC_012920.1 and run upstream counts."""
import argparse
import json
from pathlib import Path
import subprocess
import tarfile

from study_reads import capture_file, fasta, prepare_control


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["archive", "dest", "anchored", "rcrs", "bwa", "original", "aggregate"]:
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--limit", type=int, default=2000)
    args = p.parse_args()
    args.dest.mkdir(exist_ok=True)
    with tarfile.open(args.archive) as tf:
        members = [m.name for m in tf if m.isfile() and m.name.endswith(".bam") and
                   ("prior/whole/HRR" in m.name or "high-coverage/HRR" in m.name)]
    if len(members) != 4:
        raise ValueError("Expected the four previously archive-verified Shimao BAMs")
    msa = fasta(args.anchored)
    sequence = fasta(args.rcrs)[0][1]
    if len(msa) != 312 or msa[-1][1].replace("-", "") != sequence:
        raise ValueError("Invalid anchor sequence")
    coordinate = args.dest / "rcrs.fasta"
    coordinate.write_text(">MT\n" + sequence + "\n")
    subprocess.run([str(args.bwa), "index", str(coordinate)], check=True)
    observations = []
    private_headers = []
    for member in sorted(members):
        folder = args.dest / Path(member).stem
        folder.mkdir(exist_ok=True)
        mt_reads = folder / "MT.bam"
        with subprocess.Popen(["tar", "-xOf", str(args.archive), member], stdout=subprocess.PIPE) as stream:
            subprocess.run(["samtools", "view", "--no-PG", "-F", "0xF04", "-e", 'rname=="MT"',
                            "-b", "-o", str(mt_reads), "-"], stdin=stream.stdout, check=True)
            if stream.wait() != 0:
                raise ValueError("Private archive extraction failed")
        subprocess.run(["samtools", "quickcheck", str(mt_reads)], check=True)
        num = int(subprocess.check_output(["samtools", "view", "-c", str(mt_reads)]))
        head = subprocess.check_output(["samtools", "view", "--no-PG", "-H", str(mt_reads)]).decode()
        mt, = [line for line in head.splitlines() if line.startswith("@SQ\tSN:MT\t")]
        length = int(mt.split("\t")[2].removeprefix("LN:"))
        private_headers.append({"member": member, "mt": {"MT": length},
                                "total": sum(line.startswith("@SQ\t") for line in head.splitlines()),
                                "run": folder.name})
        (folder / "mt-count").write_text(str(num))
        observations.append((num, mt.split("\t")[2]))
        if num < args.limit:
            continue
        # All original mapping coordinates are discarded before reconstruction.
        with (folder / "coordinate-remap.log").open("wb") as log:
            reads, sai, sam = (folder / f for f in ["observed.fq", "rcrs.sai", "rcrs.sam"])
            capture_file(["samtools", "fastq", "-n", mt_reads], reads, log)
            capture_file([args.bwa, "aln", "-l", "16500", "-n", "0.01", "-o", "2", coordinate, reads], sai, log)
            capture_file([args.bwa, "samse", coordinate, sai, reads], sam, log)
            bam = folder / "rcrs.bam"
            subprocess.run(["samtools", "sort", "--no-PG", "-o", str(bam), str(sam)], stderr=log, check=True)
            subprocess.run(["samtools", "index", str(bam)], check=True)
        prepare_control(folder, args, msa[:-1], msa[-1][1], bam, None, trim=5)
    args.aggregate.with_name("p071-headers.json").write_text(json.dumps(private_headers))
    sizes = sorted({l for _, l in observations})
    args.aggregate.write_text(json.dumps({
        "archive_bams": len(observations), "observed_mt_reads_before_remapping": sum(n for n, _ in observations),
        "MT_reference_lengths": {s[3:]: sum(l == s for _, l in observations) for s in sizes},
        "controls_at_minimum_input": sum(n >= args.limit for n, _ in observations),
        "minimum_input_reads": args.limit,
        "scope": "Technical controls. Run-to-participant mapping and the exact 17569-base reference were unverified."
    }, indent=2) + "\n")


if __name__ == "__main__":
    main()
