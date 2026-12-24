# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the pinned original SIRI in a private checkout with python=2.7 and samtools on PATH."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys


def check(path):
    if any(c not in "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789./_-" for c in str(path)):
        raise ValueError("SIRI needs shell-safe paths without whitespace")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(root, dest):
    check(root)
    check(dest)
    dest.mkdir()
    data = dest / "inputs"
    data.mkdir()
    for name in ["test.gtf", "test_R1.bam", "test_R2.bam"]:
        shutil.copyfile(root / "test" / name, data / name)
    for file in sorted(data.glob("*.bam")):
        subprocess.run(["samtools", "index", file], check=True)

    # Synthetic single-end alignments test double-counting of a middle block, short introns,
    # exact anchor limits, partially matching junctions, skipped CIGARs and low support.
    with (data / "edge.gtf").open("x") as out:
        for gene, strand, exons in [("A", "+", [(1, 100), (201, 220), (321, 500)]),
                                    ("B", "+", [(20, 100), (211, 240)]),
                                    ("C", "-", [(100, 200), (207, 400)]),
                                    ("D", "+", [(185, 199), (243, 270)]),
                                    ("Z", "-", [(700, 850), (900, 950)])]:
            for i, (start, end) in enumerate(exons, 1):
                out.write(f'chr1\tfixture\texon\t{start}\t{end}\t.\t{strand}\t.\tgene_id "{gene}"; '
                          f'transcript_id "t{gene}"; gene_name "{gene}"; exon_number "{i}";\n')
    sam = data / "single.sam"
    with sam.open("x") as out:
        out.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n")
        for i, (start, cigar, flag, nh) in enumerate([
                (61, "40M100N20M100N40M", 0, 1), (75, "26M100N74M", 16, 1),
                (82, "100M", 0, 1), (93, "100M", 16, 1), (94, "100M", 0, 1),
                (101, "100M", 0, 1), (105, "100M", 16, 1), (110, "100M", 0, 2),
                (120, "30M35N70M", 0, 1), (125, "100M", 16, 1), (150, "51M6N49M", 16, 1),
                (160, "5S95M", 0, 1), (165, "5M1I94M", 0, 1), (170, "4M1D96M", 16, 1),
                (181, "19M43N81M", 0, 1), (187, "100M", 0, 1), (195, "100M", 16, 1),
                (210, "100M", 0, 1), (215, "6M100N94M", 0, 1), (230, "100M", 16, 1)]):
            out.write(f"r{i}\t{flag}\tchr1\t{start}\t60\t{cigar}\t*\t0\t0\t{'A'*100}\t*\tNH:i:{nh}\n")
    single = data / "single.bam"
    subprocess.run(["samtools", "view", "-b", "-o", single, sam], check=True)
    subprocess.run(["samtools", "index", single], check=True)
    cases = {}
    for layout, gtf, bams in [("P", "test.gtf", ["test_R1.bam", "test_R2.bam"]), ("S", "edge.gtf", ["single.bam"])]:
        for library in ("first", "second", "unstrand"):
            name = layout + "-" + library
            folder = dest / name
            command = ["python", str(root / "bin/SIRI"), "--gtf", str(data / gtf),
                       "--bam_files", ",".join(str(data / bam) for bam in bams),
                       "--length", "100", "--anchor", "8", "--read", layout, "--lib", library, "-o", str(folder)]
            p = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=True)
            if "Traceback" in p.stdout or "not found" in p.stdout:
                raise RuntimeError(p.stdout[-1500:])
            files = ["results/intron.PI.txt", "count/count_intron.txt", "count/Total.txt"]
            table = folder / files[0]
            if len(table.read_text().splitlines()) <= 1:
                raise ValueError(f"Missing SIRI output in {folder}")
            cases[name] = dict(gtf=gtf, bams=bams, library=library, layout=layout,
                               sha256={f: digest(folder / f) for f in files})
    (dest / "cases.json").write_text(json.dumps(cases, indent=2) + "\n")


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
