#!/usr/bin/env python3
"""Compare the actual project JAR with whole, independently run original controls.

Complete original lambda/read files are reused deliberately as software controls,
not independent biological samples. No upstream source or public input is patched.
Canonical BAM witnesses sort auxiliary fields and record order for comparison only;
every original field value, duplicate and raw BAM is retained.
"""
import argparse
from collections import Counter
import copy
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import time
import traceback


def pin(path):
    with path.open("rb") as stream:
        return {"bytes": path.stat().st_size,
                "sha256": hashlib.file_digest(stream, "sha256").hexdigest()}


def write(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def unique(directory, pattern):
    paths = list(directory.glob(pattern))
    if len(paths) != 1:
        raise ValueError("Expected one whole original output " + pattern + ": " + str(paths))
    return paths[0]


def text_population(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        return Counter(line.rstrip("\r\n") for line in stream)


def witness(population):
    digest = hashlib.sha256()
    for row, count in sorted(population.items()):
        digest.update(json.dumps([row, count], ensure_ascii=False,
                                 separators=(",", ":")).encode("utf-8") + b"\n")
    return {"records": population.total(), "distinct_records": len(population),
            "whole_population_sha256": digest.hexdigest()}


def scaled(population, copies):
    return Counter({row: count * copies for row, count in population.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("binding", "original", "jar", "out"):
        parser.add_argument("--" + option, required=True)
    parser.add_argument("--main-dispatch", action="store_true", help="Exercise the real public project command instead of the standalone class")
    args = parser.parse_args()
    root = None
    try:
        root = Path(args.out).absolute()
        root.mkdir()
        binding_path = Path(args.binding).resolve(strict=True)
        binding = json.loads(binding_path.read_text())
        source = Path(args.original).resolve(strict=True)
        original = json.loads((source / "COMPLETED.json").read_text())
        if original["status"] != "ORIGINAL_BISMARK_WHOLE_PUBLIC_CONTROLS_COMPLETE" or original["subset_performed"]:
            raise ValueError("Independent complete original controls are required")
        if any(original[key] != binding[key] for key in ("bismark", "aligner")):
            raise ValueError("Original controls and selected exact runtime differ")
        jar = Path(args.jar).resolve(strict=True)
        jar_pin = pin(jar)
        packages = {key: Path(value) for key, value in binding["packages"].items()}
        public = packages["bowtie2-2.4.1"] / "example"
        fasta = public / "reference/lambda_virus.fa"
        read1, read2 = public / "reads/reads_1.fq", public / "reads/reads_2.fq"
        public_pins = {str(path): pin(path) for path in (fasta, read1, read2)}
        reference_bases = "".join(line.strip() for line in fasta.read_text().splitlines()
                                  if not line.startswith(">")).upper()
        nreads = original["whole_input_pairs"]
        if nreads != 10000:
            raise ValueError("Unexpected whole original public read population")
        processes = root / "comparison-processes"
        processes.mkdir()
        serial = 0
        env = {"PATH": str(packages[binding["aligner"]]) + ":" + binding["python_directory"] + ":/usr/bin:/bin",
               "HOME": str(root), "TMPDIR": str(root), "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8",
               "TZ": "UTC", "OMP_NUM_THREADS": "1", "PYTHONNOUSERSITE": "1",
               "PYTHONDONTWRITEBYTECODE": "1", "PERL_HASH_SEED": "0", "PERL_PERTURB_KEYS": "0"}
        if binding["tbb_library_directory"]:
            env["LD_LIBRARY_PATH"] = binding["tbb_library_directory"]

        def run(label, argv, expected=0, cwd=root, environment=None):
            nonlocal serial
            serial += 1
            record = processes / ("%03d-" % serial + label)
            record.mkdir()
            selected_env = env if environment is None else environment
            write(record / "COMMAND.json", {"argv": [str(x) for x in argv], "cwd": str(cwd),
                                          "environment": selected_env, "expected_exit": expected})
            started = time.monotonic()
            with (record / "stdout").open("xb") as stdout, (record / "stderr").open("xb") as stderr:
                child = subprocess.Popen([str(x) for x in argv], cwd=cwd, env=selected_env,
                                         stdout=stdout, stderr=stderr, start_new_session=True)
                try:
                    code = child.wait(timeout=1200)
                except subprocess.TimeoutExpired:
                    os.killpg(child.pid, signal.SIGTERM)
                    try:
                        child.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(child.pid, signal.SIGKILL)
                        child.wait()
                    raise RuntimeError("Owned comparison process exceeded wall capacity: " + label)
            write(record / "RESULT.json", {"exit_code": code, "elapsed_seconds": time.monotonic() - started})
            if code != expected:
                raise RuntimeError("Unexpected original/packaged exit: " + label + "; inspect " + str(record))
            return record / "stdout"

        samtools = Path(binding["samtools"])

        def bam_population(path):
            rows = Counter()
            for row in run("whole-bam-witness", [samtools, "view", path]).read_text().splitlines():
                fields = row.split("\t")
                if len(fields) < 11:
                    raise ValueError("Incomplete original SAM witness")
                rows["\t".join(fields[:11] + sorted(fields[11:]))] += 1
            return rows

        roles = ("paired-directional", "single-directional", "single-pbat")
        original_bams, original_dedups = {}, {}
        for role in roles:
            directory = source / role
            dedup = unique(directory, "*.deduplicated.bam")
            mapping = [p for p in directory.glob("*.bam") if p != dedup]
            if len(mapping) != 1:
                raise ValueError("Original mapper BAM population differs")
            original_bams[role] = bam_population(mapping[0])
            original_dedups[role] = bam_population(dedup)

        request = json.loads((Path(__file__).resolve().parents[2] /
                              "src/main/resources/org/jlinalg/omics/bismark/mapping-request-example.json").read_text())
        request.update(runtime_binding=str(binding_path), bismark_release_tag=binding["bismark"],
                       aligner_profile=binding["aligner"], reference_fasta=str(fasta))
        def lane(paired):
            return {"read1": str(read1), "read2": str(read2) if paired else None}
        def sample(name, layout, count=1):
            return {"id": name, "cell_type": "SOFTWARE_CONTROL_ONLY", "layout": layout,
                    "lanes": [lane(layout == "PAIRED_DIRECTIONAL") for _ in range(count)]}
        ids = ["paired A ", "paired-B", "single directional", "single PBAT α"]
        request["samples"] = [sample(ids[0], "PAIRED_DIRECTIONAL", 2), sample(ids[1], "PAIRED_DIRECTIONAL"),
                              sample(ids[2], "SINGLE_DIRECTIONAL"), sample(ids[3], "SINGLE_PBAT")]
        request["groups"] = [{"id": role, "cell_type": "SOFTWARE_CONTROL_ONLY", "sample_ids": members,
                              "header_policy": "FIRST_HEADER_WITH_IDENTICAL_SQ_RG"}
                             for role, members in zip(roles, (ids[:2], [ids[2]], [ids[3]]))]
        request["limits"].update(cohort_wall_ms=1200000, maximum_samples=4, maximum_lanes=5,
                                 maximum_groups=3, reads_per_lane=nreads, report_rows=1000000,
                                 file_bytes=100000000, total_input_bytes=100000000,
                                 contig_bases=1000000, record_characters=1000000)
        request["limits"]["process"].update(wall_ms=600000, workspace_bytes=2000000000,
                                             file_count=20000, sampled_rss_bytes=2147483648)
        java = shutil.which("java")
        if not java:
            raise FileNotFoundError("Install permitted Java21 before packaged qualification")
        java_environment = {"PATH": os.environ["PATH"], "HOME": str(root), "TMPDIR": str(root),
                            "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "TZ": "UTC"}
        results = []

        def packaged(label, value, expected=0):
            request_file = root / (label + "-request.json")
            write(request_file, value)
            output = root / label
            entry = ["-jar", jar, "bismark-tools"] if args.main_dispatch else ["-cp", jar, "org.jlinalg.cli.BismarkToolsCli"]
            run(label, [java] + entry + ["--request", request_file,
                        "--out", output], expected=expected, environment=java_environment)
            if expected:
                failure = json.loads((output / "FAILURE.json").read_text())
                if failure["status"] != ("SKIP3" if expected == 3 else "FAIL2") or (output / "COMPLETED.json").exists():
                    raise ValueError("Failed cohort incorrectly admitted a completed prefix")
            else:
                complete = json.loads((output / "COMPLETED.json").read_text())
                if complete["samples"] != 4 or complete["groups"] != 3 or not complete["original_upstream_executed"]:
                    raise ValueError("Packaged adapter did not execute the entire declared cohort")
            return output

        for contexts in ("ALL_CX", "CG_ONLY"):
            value = copy.deepcopy(request)
            value["contexts"] = contexts
            output = packaged("positive-" + contexts, value)
            samples = json.loads((output / "SAMPLES.json").read_text())
            groups = json.loads((output / "GROUPS.json").read_text())
            if [row["sample_id"] for row in samples] != ids:
                raise ValueError("Literal biological identifiers were rewritten")
            comparisons = []
            for i, (sample_row, role) in enumerate(zip(samples, (roles[0], *roles))):
                actual = bam_population(output / sample_row["bam"])
                if actual != original_dedups[role]:
                    raise ValueError("Whole original per-sample deduplication differs: " + str(i))
                before = unique(output / ("workspace/sample-%06d" % (i + 1)), "sample-original.bam")
                expected = scaled(original_bams[role], 2) if i == 0 else original_bams[role]
                if bam_population(before) != expected:
                    raise ValueError("Whole lane concatenation differs: " + str(i))
                comparisons.append({"sample_id": ids[i], "after_deduplication": witness(actual),
                                    "whole_lanes": 2 if i == 0 else 1})
            for i, group in enumerate(groups):
                role = roles[i]
                expected = scaled(original_dedups[role], 2) if i == 0 else original_dedups[role]
                actual = bam_population(output / group["bam"])
                if actual != expected:
                    raise ValueError("Whole replicate population differs or was deduplicated across samples: " + role)
                independent = root / ("independent-" + contexts + "-" + role)
                independent.mkdir()
                bam = independent / "independent.bam"
                original_dedup = unique(source / role, "*.deduplicated.bam")
                if i == 0:
                    run("independent-replicate-concat", [samtools, "cat", "-o", bam, original_dedup, original_dedup])
                else:
                    shutil.copyfile(original_dedup, bam)
                extracted = independent / "extracted"
                extracted.mkdir()
                argv = [binding["perl"], packages["bismark-" + binding["bismark"]] / "bismark_methylation_extractor",
                        "--paired-end" if i == 0 else "--single-end", "--samtools_path", samtools,
                        "--bedGraph", "--cytosine_report", "--comprehensive", "--gzip",
                        "--genome_folder", source / "genome", "--output", extracted]
                if contexts == "ALL_CX":
                    argv.append("--CX_context")
                argv.append(bam)
                run("independent-extraction", argv, cwd=independent)
                report_witnesses = {}
                non_cg_reference_rows = 0
                for key, pattern in (("coverage_file", "*.bismark.cov.gz"),
                                     ("genome_wide_file", "*.CX_report.txt.gz" if contexts == "ALL_CX" else "*.CpG_report.txt.gz")):
                    expected_rows = text_population(unique(extracted, pattern))
                    actual_rows = text_population(output / group[key])
                    if actual_rows != expected_rows:
                        raise ValueError("Every original report row must agree: " + contexts + "/" + role + "/" + key)
                    if contexts == "CG_ONLY" and key == "coverage_file":
                        for row, copies in actual_rows.items():
                            position = int(row.split("\t")[1]) - 1
                            base = reference_bases[position]
                            if base == "C" and position + 2 < len(reference_bases):
                                non_cg_reference_rows += copies * (reference_bases[position + 1] != "G")
                            elif base == "G" and position >= 2:
                                non_cg_reference_rows += copies * (reference_bases[position - 1] != "C")
                    report_witnesses[key] = witness(actual_rows)
                if group["non_cg_reference_coverage_rows_unassessed_by_cpg_genome_report"] != non_cg_reference_rows:
                    raise ValueError("Original non-CG reference calls were hidden or miscounted")
                if non_cg_reference_rows and "original CpG-file coverage contains" not in (output / "WARNINGS.md").read_text():
                    raise ValueError("Unassessed original calls require a visible warning and next action")
                comparisons.append({"group_id": role, "whole_bam": witness(actual),
                                    "original_reports": report_witnesses,
                                    "non_cg_reference_coverage_rows_unassessed": non_cg_reference_rows})
            results.append({"contexts": contexts, "comparisons": comparisons})
            write(root / (contexts + "-COMPARISONS.json"), comparisons)

        missing = copy.deepcopy(request)
        missing["runtime_binding"] = str(root / "missing-runtime/runtime-binding.json")
        skipped = packaged("negative-missing-runtime", missing, 3)
        if (skipped / "workspace").exists():
            raise ValueError("Missing runtime started dependent analysis")
        invalid_fastq = root / "complete-original-plus-invalid-final-record.fq"
        with invalid_fastq.open("xb") as stream, read1.open("rb") as original_reads:
            shutil.copyfileobj(original_reads, stream)
            stream.write(b"@deliberately-incomplete-final-negative-record\nA\n+\n")
        invalid = copy.deepcopy(request)
        invalid["limits"]["reads_per_lane"] = nreads + 1
        invalid["samples"][-1]["lanes"][0]["read1"] = str(invalid_fastq)
        failed = packaged("negative-last-sample", invalid, 2)
        if list((failed / "processes").iterdir()):
            raise ValueError("Invalid final sample admitted a mapped prefix")
        capacity = copy.deepcopy(request)
        capacity["limits"]["report_rows"] = 1
        failed = packaged("negative-late-report-capacity", capacity, 2)
        if not list((failed / "processes").glob("*-extract-g1")):
            raise ValueError("Late negative did not exercise actual source execution")
        tampered = root / "deliberately-invalid-runtime"
        tampered.mkdir()
        bad_binding = copy.deepcopy(binding)
        bad_binding["samtools_pin"]["sha256"] = "0" * 64
        write(tampered / "runtime-binding.json", bad_binding)
        setup_complete = json.loads(binding_path.with_name("COMPLETED.json").read_text())
        setup_complete["binding"] = pin(tampered / "runtime-binding.json")
        write(tampered / "COMPLETED.json", setup_complete)
        integrity = copy.deepcopy(request)
        integrity["runtime_binding"] = str(tampered / "runtime-binding.json")
        failed = packaged("negative-runtime-integrity", integrity, 2)
        if (failed / "workspace").exists():
            raise ValueError("Invalid runtime integrity started dependent analysis")
        if jar_pin != pin(jar) or any(pin(Path(path)) != value for path, value in public_pins.items()):
            raise ValueError("Original public inputs or actual producing JAR changed")
        write(root / "COMPLETED.json", {"status": "PACKAGED_BISMARK_ORIGINAL_MAPPING_COMPARISONS_PASS",
              "bismark": binding["bismark"], "aligner": binding["aligner"], "producing_jar": jar_pin,
              "whole_original_read_pairs": nreads, "contexts": [row["contexts"] for row in results],
              "complete_bam_populations_compared": True, "every_original_report_row_compared": True,
              "per_sample_deduplication_before_replicate_merging": True,
              "deliberate_whole_input_reuse_is_software_control_only": True,
              "negative_controls": {"missing_runtime": 3, "invalid_final_sample": 2,
                                    "late_report_capacity": 2, "runtime_integrity": 2},
              "YAP_qualified": False, "biological_data_or_whole_paper_reproduced": False})
        print("PASS: actual packaged adapter agrees with whole original BAM/report populations; four negative cohorts refused")
        return 0
    except Exception as error:
        code = 3 if isinstance(error, (FileNotFoundError, PermissionError)) else 2
        if root is not None and root.exists():
            write(root / "FAILURE.json", {"status": "SKIP3" if code == 3 else "FAIL2", "cause": str(error)})
            (root / "failure.stacktrace").write_text(traceback.format_exc())
        print(("SKIP3 - ANALYSIS SKIPPED: " if code == 3 else "FAIL2 - NO COMPLETE RESULT: ") + str(error), file=sys.stderr)
        return code


if __name__ == "__main__":
    sys.exit(main())
