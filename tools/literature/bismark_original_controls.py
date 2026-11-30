#!/usr/bin/env python3
"""Whole original Bowtie2 lambda/read controls for legacy Bismark software only.

No donor data, biological claims, read subsets or upstream patches. Run after
separate setup. Ordinary paired WGBS and independent single-end PBAT are distinct
controls; neither represents the deposited YAP two-pass pipeline.
"""
import argparse
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import time
import traceback


def fastq_count(path):
    count = 0
    with path.open("rt", encoding="ascii", newline="") as stream:
        while True:
            name = stream.readline()
            if not name:
                return count
            sequence, plus, qualities = stream.readline(), stream.readline(), stream.readline()
            if not name.startswith("@") or not plus.startswith("+") or not sequence or not qualities:
                raise ValueError("Incomplete original FASTQ record")
            if len(sequence.rstrip("\r\n")) != len(qualities.rstrip("\r\n")):
                raise ValueError("Original FASTQ sequence/quality length differs")
            count += 1


def unique(directory, pattern):
    matches = list(directory.glob(pattern))
    if len(matches) != 1:
        raise ValueError("Require exactly one whole original output " + pattern + ": " + str(matches))
    return matches[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binding", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    repository = Path(__file__).resolve().parents[2]
    resource = repository / "src/main/resources/org/jlinalg/omics/bismark"
    spec = importlib.util.spec_from_file_location("bismark_original_setup", resource / "prepare_runtime.py")
    setup = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(setup)
    root = None
    try:
        candidate = setup.safe_path(args.out)
        candidate.mkdir()
        root = candidate
        binding_path = setup.safe_path(args.binding)
        binding = json.loads(binding_path.read_text())
        completed = json.loads(binding_path.with_name("COMPLETED.json").read_text())
        if completed["binding"] != setup.pin(binding_path):
            raise ValueError("Setup binding changed")
        profiles = json.loads((resource / "PROFILES.json").read_text())["packages"]
        if setup.pin(resource / "PROFILES.json")["sha256"] != binding["profiles_sha256"]:
            raise ValueError("Setup profile identity changed")
        packages = {key: setup.safe_path(value) for key, value in binding["packages"].items()}
        if "bowtie2-2.4.1" not in packages:
            raise setup.Unavailable("Setup must include the complete original Bowtie2 public-control package")
        for key, path in packages.items():
            setup.verify_payload(path, profiles[key])
        public = packages["bowtie2-2.4.1"] / "example"
        originals = {"reference": public / "reference/lambda_virus.fa",
                     "read1": public / "reads/reads_1.fq", "read2": public / "reads/reads_2.fq"}
        source_pins = {key: setup.pin(path) for key, path in originals.items()}
        read_counts = {key: fastq_count(originals[key]) for key in ("read1", "read2")}
        if read_counts["read1"] != read_counts["read2"] or read_counts["read1"] == 0:
            raise ValueError("Whole original control read pair population differs")
        setup.write_json(root / "PUBLIC-CONTROLS.json", {"original_inputs": source_pins,
                         "read_counts": read_counts, "subset_performed": False,
                         "biological_analysis": False, "YAP_two_pass_qualified": False})
        for key, path in originals.items():
            shutil.copyfile(path, root / (key + path.suffix))
        bismark = packages["bismark-" + binding["bismark"]]
        aligner = packages[binding["aligner"]]
        engine = "--bowtie2" if binding["aligner"].startswith("bowtie2-") else "--bowtie1"
        samtools = setup.safe_path(binding["samtools"])
        if setup.pin(samtools) != binding["samtools_pin"]:
            raise ValueError("Original source-built SAMtools1.9 executable changed")
        environment = {"PATH": str(aligner) + ":" + binding["python_directory"] + ":/usr/bin:/bin",
                       "HOME": str(root), "TMPDIR": str(root), "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8",
                       "TZ": "UTC", "OMP_NUM_THREADS": "1", "PYTHONNOUSERSITE": "1",
                       "PYTHONDONTWRITEBYTECODE": "1", "PERL_HASH_SEED": "0", "PERL_PERTURB_KEYS": "0"}
        if binding["tbb_library_directory"] is not None:
            environment["LD_LIBRARY_PATH"] = str(setup.safe_path(binding["tbb_library_directory"]))
        processes = root / "processes"
        processes.mkdir()
        serial = 0

        def run(label, argv, cwd=root):
            nonlocal serial
            serial += 1
            record = processes / ("%03d-" % serial + label)
            record.mkdir()
            setup.write_json(record / "COMMAND.json", {"argv": [str(x) for x in argv],
                             "cwd": str(cwd), "environment": environment, "wall_seconds": 600})
            started = time.monotonic()
            with (record / "stdout").open("xb") as stdout, (record / "stderr").open("xb") as stderr:
                child = subprocess.Popen([str(x) for x in argv], cwd=cwd, env=environment,
                                         stdout=stdout, stderr=stderr, start_new_session=True)
                try:
                    code = child.wait(timeout=600)
                except subprocess.TimeoutExpired:
                    os.killpg(child.pid, signal.SIGTERM)
                    try:
                        child.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(child.pid, signal.SIGKILL)
                        child.wait()
                    raise RuntimeError("Owned original process exceeded wall capacity: " + label)
            setup.write_json(record / "RESULT.json", {"exit_code": code, "elapsed_seconds": time.monotonic() - started})
            if code:
                raise RuntimeError("Original process failed: " + label + "; inspect " + str(record))
            return (record / "stdout").read_text(encoding="utf-8")

        genome = root / "genome"
        genome.mkdir()
        shutil.copyfile(originals["reference"], genome / "reference.fa")
        run("fasta-index", [samtools, "faidx", genome / "reference.fa"])
        run("genome-preparation", [binding["perl"], bismark / "bismark_genome_preparation",
                                    engine, "--path_to_bowtie", aligner, genome])
        outputs = []
        for label, pbat, paired in [("paired-directional", False, True),
                                    ("single-pbat", True, False), ("single-directional", False, False)]:
            work = root / label
            work.mkdir()
            argv = [binding["perl"], bismark / "bismark", engine, "--bam", "--path_to_bowtie", aligner,
                    "--samtools_path", samtools, "--output_dir", work, "--temp_dir", work]
            if pbat:
                argv.append("--pbat")
            argv.append(genome)
            argv.extend(["-1", root / "read1.fq", "-2", root / "read2.fq"] if paired else [root / "read1.fq"])
            run(label + "-mapping", argv, work)
            bam = unique(work, "*.bam")
            mapping_reports = list(work.glob("*report.txt"))
            if len(mapping_reports) != 1:
                raise ValueError("Original mapping report population differs")
            report = mapping_reports[0].read_text()
            matches = re.findall(r"^(?:Sequence pairs|Sequences) analysed in total:\s*(\d+)\s*$", report, re.MULTILINE)
            if len(matches) != 1 or int(matches[0]) != read_counts["read1"]:
                raise ValueError("Original mapping report does not establish full original read population")
            mapped = int(run(label + "-mapped-count", [samtools, "view", "-c", "-F", "4", bam]).strip())
            if mapped < 1:
                raise ValueError("Public positive software mapping control returned zero alignments; inspect original data/output")
            run(label + "-deduplicate", [binding["perl"], bismark / "deduplicate_bismark",
                                          "--paired" if paired else "--single", "--bam", "--samtools_path", samtools, bam], work)
            dedup = unique(work, "*.deduplicated.bam")
            extract = work / "extracted"
            extract.mkdir()
            run(label + "-extract", [binding["perl"], bismark / "bismark_methylation_extractor",
                    "--paired-end" if paired else "--single-end", "--samtools_path", samtools,
                    "--bedGraph", "--cytosine_report", "--CX_context", "--comprehensive", "--gzip",
                    "--genome_folder", genome, "--output", extract, dedup], work)
            coverage = unique(extract, "*.bismark.cov.gz")
            cytosines = unique(extract, "*.CX_report.txt.gz")
            outputs.append({"control": label, "mapped_alignment_records": mapped,
                            "coverage": str(coverage.relative_to(root)), "cytosines": str(cytosines.relative_to(root)),
                            "coverage_pin": setup.pin(coverage), "cytosines_pin": setup.pin(cytosines)})
        for key, path in originals.items():
            if setup.pin(path) != source_pins[key]:
                raise ValueError("Original control input changed during execution")
        for key, path in packages.items():
            setup.verify_payload(path, profiles[key])
        setup.write_json(root / "COMPLETED.json", {"status": "ORIGINAL_BISMARK_WHOLE_PUBLIC_CONTROLS_COMPLETE",
                         "bismark": binding["bismark"], "aligner": binding["aligner"], "outputs": outputs,
                         "reference": "genome/reference.fa", "reference_index": "genome/reference.fa.fai",
                         "whole_input_pairs": read_counts["read1"], "subset_performed": False,
                         "source_findings": binding["source_findings"],
                         "native_adapter_qualified": False, "YAP_two_pass_qualified": False})
        print("Whole original source controls passed; native adapter and YAP two-pass qualification remain separate")
        return 0
    except Exception as error:
        code = 3 if isinstance(error, (setup.Unavailable, FileNotFoundError, PermissionError)) else 2
        if root is not None:
            setup.write_json(root / "FAILURE.json", {"status": "SKIP3" if code == 3 else "FAIL2", "cause": str(error)})
            (root / "failure.stacktrace").write_text(traceback.format_exc())
        print(("SKIP3 - ANALYSIS SKIPPED: " if code == 3 else "FAIL2 - NO COMPLETE RESULT: ") + str(error), file=sys.stderr)
        return code


if __name__ == "__main__":
    sys.exit(main())
