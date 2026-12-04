# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the published rMATS-Turbo binary and check the original per-BAM accounting."""
import csv
import os
from pathlib import Path
import subprocess
import sys


def unavailable(message):
    Path("runtime-unavailable.txt").write_text(message + "\n")
    raise SystemExit(3)


def read_outcomes(path, expected):
    outcomes = {}
    current = None
    for line in path.read_text().splitlines():
        if not line:
            continue
        if line in expected:
            if line in outcomes:
                raise ValueError("Repeated BAM in upstream read outcomes: " + line)
            current = line
            outcomes[current] = {}
        else:
            label, delimiter, value = line.partition(": ")
            if current is None or not delimiter or not value.isdigit() or label in outcomes[current]:
                raise ValueError("Invalid read-outcome report entry: " + line)
            outcomes[current][label] = int(value)
    if set(outcomes) != set(expected):
        raise ValueError("Upstream did not account for every input BAM")
    labels = list(next(iter(outcomes.values())))
    for bam, counts in outcomes.items():
        if set(counts) != set(labels) or counts["TOTAL_FOR_BAM"] != sum(v for k,v in counts.items() if k != "TOTAL_FOR_BAM"):
            raise ValueError("Read accounting does not balance for " + bam)
        if not counts["USED"]:
            raise ValueError("No reads used from " + bam + ". Check read length, layout, NH tags, reference names and annotation.")
    with Path("read-outcomes.tsv").open("w",newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["bam",*labels])
        for bam in expected:
            writer.writerow([bam,*(outcomes[bam][label] for label in labels)])


def main():
    prefix, annotation, layout, length, strand, cstat, threads, *flags = sys.argv[1:]
    binary = Path(prefix) / "bin" / "rmats.py"
    if not binary.is_file():
        unavailable("Missing original rMATS executable: " + str(binary))
    env = dict(os.environ, PATH=str(Path(prefix)/"bin")+os.pathsep+os.environ.get("PATH",""),
               PYTHONNOUSERSITE="1", PYTHONUNBUFFERED="1", OPENBLAS_NUM_THREADS="1")
    command = [sys.executable, str(binary.resolve())]
    probe = subprocess.run(command+["--version"], env=env, capture_output=True, text=True)
    if probe.returncode or probe.stdout.strip() != "v4.1.2":
        unavailable("The configured installation could not run rMATS v4.1.2. " + (probe.stderr or probe.stdout)[-600:])
    # Upstream 4.1.2 crashed during parallel preparation on the public Geuvadis BAMs.
    subprocess.run(command+["--b1","b1.txt","--b2","b2.txt","--gtf",annotation,"--od","results",
                            "--tmp","working","-t",layout,"--readLength",length,"--libType",strand,
                            "--cstat",cstat,"--nthread","1","--tstat",threads,*flags],env=env,check=True)
    reports = list(Path("working").glob("*_read_outcomes_by_bam.txt"))
    if len(reports) != 1:
        raise ValueError("Expected one original read-outcome report")
    expected = []
    for group in ("b1.txt","b2.txt"):
        expected.extend(Path(group).read_text().strip().split(","))
    read_outcomes(reports[0], expected)


if __name__ == "__main__":
    main()
