# SPDX-License-Identifier: GPL-3.0-or-later
"""Local comparison of human cancer panel alignments. All data stay under the supplied paths."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import archive
import fetch
import panel

HERE = Path(__file__).resolve().parent


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def check(args, temp):
    fetch.verify(args.inputs)
    results = {}

    def run(name, *options, code=0):
        dest = temp / name
        cmd = [args.java, "-Xmx1g", "-XX:ActiveProcessorCount=2", "-jar", args.jar.resolve(),
               "clone-tracking", "isis", *options, "--out", dest, "--no-config", "--no-log"]
        proc = subprocess.run(cmd, capture_output=True, timeout=300)
        require(proc.returncode == code, f"{name} returned {proc.returncode} {proc.stderr[-600:]!r}")
        status = json.loads((dest / "analysis-status.json").read_text(encoding="utf8"))
        warnings = (dest / "WARNINGS.md").read_text(encoding="utf8")
        require(status["exit_code"] == code and "Original Isis execution skipped" in warnings, name)
        if code:
            require({p.name for p in dest.iterdir()} == {"analysis-status.json", "manifest.yaml", "WARNINGS.md"}
                    and ("SKIP3" if code == 3 else "FAIL2") in warnings, name)
        else:
            require(status["status"] == "completed-with-warnings", name)
            with (dest / "summary.tsv").open(encoding="utf8") as f:
                summary = dict(list(csv.reader(f, delimiter="\t"))[1:])
            require((dest / "reads.bai").is_file() and (dest / "reads.bam").is_file(), name)
            if int(summary["multiple_candidates"]):
                require("multiple probe rows" in warnings, name)
            status.update(summary=summary, reads_sha256=sha(dest / "reads.tsv"),
                          coverage_sha256=sha(dest / "coverage.tsv"))
        results[name] = status
        return dest

    # Malformed FASTQ, optional input and no-result outcomes on a synthetic human panel row.
    m = temp / "case.txt"
    m.write_text("[Probes]\nTarget ID\tULSO Sequence\tDLSO Sequence\nt\tCCCCCT\tTGTG\n"
                 "[Targets]\nTargetA\tTargetB\tTarget Number\tChromosome\tStart Position\tEnd Position"
                 "\tProbe Strand\tSequence\tBuild ID\nt\tt\t1\tchr1\t100\t117\t+\tATCCGTCG\thg38\n",
                 encoding="utf8")
    q = temp / "case.fq"
    options = ["--input", q, "--manifest", m, "--profile", "truseq", "--layout", "read1", "--read", "1"]
    run("missing", *options, "--build", "hg38", code=3)
    q.write_text("@test\nNNNNNNNN\n+\nIIIIIIII\n", encoding="utf8")
    run("assembly", *options, "--build", "hg19", code=2)
    empty = run("unmapped", *options, "--build", "hg38")
    require("NO_RESULT" in (empty / "WARNINGS.md").read_text(encoding="utf8"), "missing NO_RESULT")
    q.write_text("@test\nCACACACA\n+\nIII\n", encoding="utf8")
    run("truncated", *options, "--build", "hg38", code=2)

    archived = {}
    for profile in ("truseq", "msr22"):
        def archive_run(name, *parameters):
            return run(profile + "-" + name, *parameters)
        report = archive.verify(args.inputs, temp, archive_run, profile)
        require(report["mapped"] == 6220 and report["unmapped_skipped"] == 138028, "changed fixture set")
        archived[profile] = report
        print(profile, report["totals"], flush=True)
    controls = panel.verify(args.inputs, temp, run)
    return dict(status="PASS", jar_sha256=sha(args.jar),
                verifier_sha256={name: sha(HERE / name) for name in
                                 ["fetch.py", "panel.py", "archive.py", "verify.py"]},
                inputs={name: value[2] for name, value in fetch.FILES.items()},
                archived=archived, panel=controls, runs=results,
                scope="Conditional archival replay and synthetic pairs only. Original Isis and R006 were skipped.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if args.out.exists() or not args.jar.is_file():
        p.error("Supply an existing JAR and a new report path")
    with tempfile.TemporaryDirectory() as scratch:
        report = check(args, Path(scratch))
    data = json.dumps(report, indent=2, allow_nan=False) + "\n"
    with args.out.open("x", encoding="utf8") as dest:
        dest.write(data)
    print("PASS. Read the recorded discrepancies before interpreting either profile.")


if __name__ == "__main__":
    main()
