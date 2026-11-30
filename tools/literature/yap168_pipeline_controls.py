#!/usr/bin/env python3
"""Whole synthetic cohorts: deposited commands versus actual packaged Java.

All upstream packages/modules remain complete and unmodified. Fixtures are
generated de novo, including YAP names from inception; no biological reads,
identifiers or failed results are repaired/subsetted to obtain a pass.
"""
import argparse
import copy
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import random
import shlex
import shutil
import signal
import subprocess
import sys
import traceback

import pysam

REPO = Path(__file__).resolve().parents[2]
ASSETS = REPO / "src/main/resources/org/jlinalg/omics"


def pin(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1048576), b""):
            value.update(data)
    return {"bytes": path.stat().st_size, "sha256": value.hexdigest()}


def write(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def unique(directory, pattern):
    paths = list(directory.glob(pattern))
    assert len(paths) == 1, (directory, pattern, paths)
    return paths[0]


class Commands:
    def __init__(self, root, env):
        self.root, self.env, self.number = root, env, 0
        root.mkdir()

    def run(self, argv, cwd, expected=0, timeout=1200):
        self.number += 1
        stem = self.root / ("command-%04d" % self.number)
        command = [str(item) for item in argv]
        with stem.with_suffix(".stdout").open("xb") as stdout, stem.with_suffix(".stderr").open("xb") as stderr:
            process = subprocess.Popen(command, cwd=cwd, env=self.env, stdout=stdout, stderr=stderr, start_new_session=True)
            try:
                code = process.wait(timeout=timeout)
            except BaseException:
                try:
                    os.killpg(process.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
                try:
                    process.wait(timeout=20)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait(timeout=20)
                raise
        write(stem.with_suffix(".json"), {"argv": command, "cwd": str(cwd), "exit_code": code, "expected_exit_code": expected})
        if code != expected:
            raise RuntimeError("Unexpected original/Java command exit %d (expected%d); inspect%s" % (code, expected, stem))
        return stem


def fixtures(root):
    root.mkdir()
    rng = random.Random(20261130)
    genome = {name: "".join(rng.choice("ACGT") for _ in range(12000)) for name in ("chrA", "chrB")}
    reference = root / "reference.fa"
    with reference.open("w") as stream:
        for name, sequence in genome.items():
            stream.write(">" + name + "\n")
            for i in range(0, len(sequence), 60):
                stream.write(sequence[i:i + 60] + "\n")
    sizes = root / "chromosome.sizes"
    sizes.write_text("".join(name + "\t" + str(len(seq)) + "\n" for name, seq in genome.items()))
    reverse = str.maketrans("ACGT", "TGCA")

    def converted(sequence):
        return "".join("T" if base == "C" and i % 5 else base for i, base in enumerate(sequence))

    cells = []
    for cell_index, count in enumerate((2, 64)):
        paths = [root / ("cell%d-R%d.fq.gz" % (cell_index + 1, mate)) for mate in (1, 2)]
        contents = [[], []]
        for i in range(count):
            j = i - 1 if i % 8 == 7 else i  # explicit duplicate-coordinate controls
            start = 200 + j % 40 * 150
            other_chrom = "chrB" if j % 3 == 2 else "chrA"
            other_start = start + (3100 if j % 3 == 0 else 500)
            fragments = [genome["chrA"][start:start + 120], genome[other_chrom][other_start:other_start + 120]]
            if cell_index == 1 and j % 4 == 0:
                # Whole120-base reads fail first-pass end-to-end mapping but
                # original split fragments recover the two genuine source loci.
                junction = (start + 4500) % 11880
                fragments[0] = genome["chrA"][start:start + 60] + genome["chrB"][junction:junction + 60]
                fragments[1] = genome[other_chrom][other_start:other_start + 60] + genome["chrA"][junction:junction + 60]
            fragments = [converted(sequence) for sequence in fragments]
            fragments[0] = fragments[0].translate(reverse)[::-1]  # R1 PBAT orientation
            for mate, fragment in enumerate(fragments):
                sequence = "G" * 10 + fragment + "C" * 10
                assert len(sequence) == 140
                name = "read%06d_%d:N:0:FIXTURE" % (cell_index * 1000 + i, mate + 1)
                contents[mate].append("@" + name + "\n" + sequence + "\n+\n" + "I" * len(sequence) + "\n")
        for path, lines in zip(paths, contents):
            with gzip.open(path, "wt") as stream:
                stream.write("".join(lines))
        cells.append({"id": "fixture cell%d" % (cell_index + 1), "read1": str(paths[0]), "read2": str(paths[1])})
    write(root / "FIXTURE.json", {"kind": "DE_NOVO_SOFTWARE_CONTROL_NOT_BIOLOGICAL_DATA", "seed": 20261130, "cells": [2, 64], "whole_reference_contigs": {k: len(v) for k, v in genome.items()}, "source_ids_not_repaired": True, "files": {p.name: pin(p) for p in root.iterdir() if p.is_file()}})
    return reference, sizes, cells


def canonical_bam(path, ordered=False):
    with pysam.AlignmentFile(str(path)) as bam:
        header = bam.header.to_dict()
        records = []
        for row in bam:
            tags = sorted((k, v, t) for k, v, t in row.get_tags(with_value_type=True) if k != "PG")
            records.append(json.dumps([row.query_name, row.flag, row.reference_id, row.reference_start,
                row.mapping_quality, row.cigarstring, row.next_reference_id, row.next_reference_start,
                row.template_length, row.query_sequence, row.qual, tags], sort_keys=True))
    if not ordered:
        records.sort()
    return {"SQ": header.get("SQ"), "RG": header.get("RG"), "HD": header.get("HD"), "records": records}


def decoded(path):
    with gzip.open(path, "rb") as stream:
        return stream.read()  # entire control population, including CRC/EOF


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--yap-binding", required=True, type=Path)
    parser.add_argument("--bismark-binding", required=True, type=Path)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--mode", choices=["SNMC_ONE_PASS", "SNM3C_TWO_PASS"], required=True)
    parser.add_argument("--basis", choices=["DEPOSITED_TEMPLATE", "METHODS_BOWTIE2"], required=True)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--main-dispatch", action="store_true", help="Exercise the real public project command instead of the standalone class")
    args = parser.parse_args()
    root = args.out.absolute()
    root.mkdir(mode=0o700)
    yap = json.loads(args.yap_binding.read_text())
    mapper = json.loads(args.bismark_binding.read_text())
    source = Path(yap["source"])
    source_profile = json.loads((ASSETS / "yap168/PROFILES.json").read_text())
    module_path = source / "cemba_data/mapping/m3c/__init__.py"
    assert pin(module_path)["sha256"] == source_profile["original_module_sha256"]
    spec = importlib.util.spec_from_file_location("whole_original_yap_m3c", module_path)
    original = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    assert Path(original.generate_contacts.__code__.co_filename).resolve() == module_path.resolve()
    for name in ("mc.Snakefile", "m3c.Snakefile"):
        shutil.copyfile(source / "cemba_data/mapping/Snakefile_template" / name, root / ("original-" + name))
    shutil.copyfile(ASSETS / "yap168/LICENSE-CEMBA-DATA.txt", root / "LICENSE-CEMBA-DATA.txt")
    programs = {k: Path(v) for k, v in yap.items() if k in ("samtools", "java", "picard", "cutadapt_python", "methylome_python", "bedtools")}
    bismark = Path(mapper["packages"]["bismark-" + mapper["bismark"]])
    aligner = Path(mapper["packages"][mapper["aligner"]])
    flag = "--bowtie2" if mapper["aligner"].startswith("bowtie2-") else "--bowtie1"
    two = args.mode == "SNM3C_TWO_PASS"
    expected_engine = "--bowtie1" if two and args.basis == "DEPOSITED_TEMPLATE" else "--bowtie2"
    assert flag == expected_engine
    env = {"PATH": str(programs["cutadapt_python"].parent) + ":" + str(programs["samtools"].parent) + ":" + str(programs["bedtools"].parent) + ":" + str(aligner) + ":" + mapper["python_directory"] + ":/usr/bin:/bin", "HOME": str(root), "TMPDIR": str(root), "LANG": "C.UTF-8", "LC_ALL": "C.UTF-8", "TZ": "UTC", "PYTHONDONTWRITEBYTECODE": "1", "PYTHONNOUSERSITE": "1", "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "PERL_HASH_SEED": "0", "PERL_PERTURB_KEYS": "0"}
    if mapper.get("tbb_library_directory"):
        env["LD_LIBRARY_PATH"] = mapper["tbb_library_directory"]
    commands = Commands(root / "commands", env)
    reference, sizes, cells = fixtures(root / "fixture")
    baseline = root / "original"
    baseline.mkdir()
    genome = baseline / "genome"
    genome.mkdir()
    fasta = genome / "reference.fa"
    shutil.copyfile(reference, fasta)
    commands.run([programs["samtools"], "faidx", fasta], genome)
    commands.run([mapper["perl"], bismark / "bismark_genome_preparation", flag, "--path_to_bowtie", aligner, genome], genome)
    baseline_cells = []
    for index, cell in enumerate(cells):
        cell_id = "cell-%06d" % (index + 1)
        directory = baseline / cell_id
        directory.mkdir()
        fastq, bam, allc = [directory / name for name in ("fastq", "bam", "allc")]
        for path in (fastq, bam, allc, bam / "temp"):
            path.mkdir()
        ends = []
        for mate, adapter in [(1, "AGATCGGAAGAGCACACGTCTGAAC"), (2, "AGATCGGAAGAGCGTCGTGTAGGGA")]:
            stem = cell_id + "-R" + str(mate)
            trimmed = fastq / (stem + ".trimmed.fq.gz")
            stats = fastq / (stem + ".trimmed.stats.tsv")
            first = [programs["cutadapt_python"], "-B", "-m", "cutadapt", "--report=minimal", "-a", adapter, cell["read" + str(mate)]]
            second = [programs["cutadapt_python"], "-B", "-m", "cutadapt", "--report=minimal", "-O", "6", "-q", "20", "-u", "10", "-u", "-10", "-m", "30", "-o", trimmed, "-"]
            shell = " ".join(shlex.quote(str(x)) for x in first) + " 2> " + shlex.quote(str(stats)) + " | " + " ".join(shlex.quote(str(x)) for x in second) + " >> " + shlex.quote(str(stats))
            commands.run(["/bin/bash", "-o", "pipefail", "-c", shell], directory)

            def mapping(fq, name, save_unmapped):
                out = bam / name
                out.mkdir()
                argv = [mapper["perl"], bismark / "bismark", flag, "--bam", "--path_to_bowtie", aligner, "--samtools_path", mapper["samtools"], "-o", out, "--temp_dir", out]
                if mate == 1:
                    argv.append("--pbat")
                if save_unmapped:
                    argv.append("-un")
                commands.run(argv + [genome, fq], out)
                return unique(out, "*.bam"), unique(out, "*unmapped_reads.fq.gz") if save_unmapped else None

            mapped, unmapped = mapping(trimmed, stem + "-pass1", two)
            end = {"trimmed": trimmed, "first": mapped}
            if two:
                split = bam / (stem + ".unmapped.split.fq.gz")
                original.split_fastq_reads(str(unmapped), str(split), trim_b=5, size_l=40, size_r=40, size_m=30)
                remapped, _ = mapping(split, stem + "-pass2", False)
                combined = bam / (stem + ".two_mapping.bam")
                commands.run([programs["samtools"], "merge", "-f", combined, mapped, remapped], bam)
                end.update(split=split, second=remapped)
                mapped = combined
            filtered, sorted_bam, dedup = [bam / (stem + suffix) for suffix in (".filter.bam", ".sorted.bam", ".deduped.bam")]
            commands.run([programs["samtools"], "view", "-b", "-h", "-q", "10", "-o", filtered, mapped], bam)
            commands.run([programs["samtools"], "sort", "-o", sorted_bam, filtered], bam)
            commands.run([programs["java"], "-Xmx512m", "-XX:ActiveProcessorCount=1", "-jar", programs["picard"], "MarkDuplicates", "I=" + str(sorted_bam), "O=" + str(dedup), "M=" + str(bam / (stem + ".deduped.matrix.txt")), "REMOVE_DUPLICATES=true", "TMP_DIR=" + str(bam / "temp")], bam)
            end.update(sorted=sorted_bam, dedup=dedup)
            ends.append(end)
        merged = bam / (cell_id + (".mC.bam" if two else ".final.bam"))
        commands.run([programs["samtools"], "merge", "-f", merged] + [e["dedup"] for e in ends], directory)
        if two:
            commands.run([programs["samtools"], "index", merged], directory)
        methylome = allc / (cell_id + ".allc.tsv.gz")
        commands.run([programs["methylome_python"], "-B", "-m", "ALLCools", "bam-to-allc", "--bam_path", merged, "--reference_fasta", fasta, "--output_path", methylome, "--cpu", "1", "--num_upstr_bases", "0", "--num_downstr_bases", "2", "--compress_level", "5", "--save_count_df"], directory)
        cell_result = {"ends": ends, "merged": merged, "allc": methylome}
        if two:
            contact_input = bam / (cell_id + ".3C.bam")
            named = bam / (cell_id + ".3C.sorted.bam")
            commands.run([programs["samtools"], "merge", "-f", contact_input] + [e["sorted"] for e in ends], directory)
            commands.run([programs["samtools"], "sort", "-n", "-o", named, contact_input], directory)
            hic = directory / "hic"
            hic.mkdir()
            contact = hic / (cell_id + ".3C.contact.tsv.gz")
            original.generate_contacts(str(named), str(contact), str(sizes), min_gap=2500, keep_split_table=True)
            cell_result.update(contact=contact, named=named)
        else:
            extracted = directory / "allc-CGN"
            extracted.mkdir()
            prefix = extracted / cell_id
            commands.run([programs["methylome_python"], "-B", "-m", "ALLCools", "extract-allc", "--strandness", "merge", "--allc_path", methylome, "--output_prefix", prefix, "--mc_contexts", "CGN", "--chrom_size_path", sizes], directory)
            cell_result["extracted"] = Path(str(prefix) + ".CGN-Merge.allc.tsv.gz")
        baseline_cells.append(cell_result)
    request = json.loads((ASSETS / "yap168-runtime/mapping-request-example.json").read_text())
    request.update(mode=args.mode, engine_basis=args.basis, bismark_release_tag=mapper["bismark"], aligner_profile=mapper["aligner"], bismark_runtime_binding=str(args.bismark_binding.absolute()), yap_runtime_binding=str(args.yap_binding.absolute()), reference_fasta=str(reference), chromosome_sizes=str(sizes), cells=cells)
    request["limits"].update(cohort_wall_ms=900000, maximum_cells=2, reads_per_end=1000, split_fragments_per_end=3000, alignment_records=10000, allc_rows=100000, contact_rows=10000, file_bytes=2000000000, total_input_bytes=4000000000, decoded_fastq_bytes=10000000, record_characters=10000, picard_heap_mb=512)
    request["limits"]["process"].update(wall_ms=180000, cpu_seconds=180, workspace_bytes=8000000000, file_count=20000, sampled_rss_bytes=4294967296, monitor_ms=25)
    if not two:
        request.update(splitting=None, contacts=None)

    def native(name, value, expected):
        path = root / (name + ".json")
        write(path, value)
        out = root / name
        entry = ["-jar", args.jar.absolute(), "yap168-tools"] if args.main_dispatch else ["-cp", args.jar.absolute(), "org.jlinalg.cli.Yap168ToolsCli"]
        commands.run([programs["java"], "-Xmx1024m", "-XX:ActiveProcessorCount=2"] + entry + ["--request", path, "--out", out], root, expected=expected)
        assert (out / "COMPLETED.json").exists() == (expected == 0)
        if expected:
            assert json.loads((out / "FAILURE.json").read_text())["status"] == ("SKIP3" if expected == 3 else "FAIL2")
            assert "NEW output path" in (out / "WARNINGS.md").read_text()
        return out

    native_root = native("native-complete", request, 0)
    actual = json.loads((native_root / "CELLS.json").read_text())
    assert len(actual) == len(cells) == len(baseline_cells)
    comparisons = []
    for index, (base, result) in enumerate(zip(baseline_cells, actual)):
        for mate in (1, 2):
            a, e = result["read" + str(mate)], base["ends"][mate - 1]
            assert decoded(e["trimmed"]) == decoded(native_root / a["trimmed_fastq"])
            for original_key, native_key in [("first", "first_pass_bam"), ("sorted", "pre_picard_coordinate_bam"), ("dedup", "deduplicated_bam")]:
                assert canonical_bam(e[original_key]) == canonical_bam(native_root / a[native_key]), (index, mate, original_key)
            if two:
                assert decoded(e["split"]) == decoded(native_root / a["split_fastq"])
                assert canonical_bam(e["second"]) == canonical_bam(native_root / a["second_pass_bam"])
        assert canonical_bam(base["merged"]) == canonical_bam(native_root / result["methylome_bam"])
        assert decoded(base["allc"]) == decoded(native_root / result["allc"])
        assert Path(str(base["allc"]) + ".count.csv").read_bytes() == (native_root / result["allc_context_count_csv"]["path"]).read_bytes()
        if two:
            assert canonical_bam(base["named"], ordered=True) == canonical_bam(native_root / result["pre_picard_name_sorted_bam"], ordered=True)
            assert decoded(base["contact"]) == decoded(native_root / result["contacts"])
        else:
            assert decoded(base["extracted"]) == decoded(native_root / result["merged_cpg_allc"])
        comparisons.append({"cell_id": result["cell_id"], "allc_rows": result["allc_population"]["rows"], "allc_sha256": hashlib.sha256(decoded(base["allc"])).hexdigest()})
    first_rows, second_rows = [len(decoded(c["allc"]).splitlines()) for c in baseline_cells]
    assert 0 < first_rows < second_rows
    assert all(result["read" + str(mate)]["first_pass"]["mapped"] > 0 for result in actual for mate in (1, 2))
    assert all(actual[-1]["read" + str(mate)]["before_picard"]["records"] > actual[-1]["read" + str(mate)]["after_picard"]["records"] for mate in (1, 2))
    if two:
        assert all(actual[-1]["read" + str(mate)]["second_pass"]["mapped"] > 0 for mate in (1, 2))
        assert sum(result["original_contact_counts"]["CisLongContact"] for result in actual) > 0
        assert sum(result["original_contact_counts"]["TransContact"] for result in actual) > 0
    else:
        assert all(result["merged_cpg_population"]["rows"] > 0 for result in actual)
    negative = copy.deepcopy(request)
    negative["limits"]["allc_rows"] = first_rows
    capacity = native("native-late-capacity", negative, 2)
    assert (capacity / "workspace/cell-000001/allc").is_dir() and (capacity / "workspace/cell-000002/allc").is_dir()
    bad = root / "late-invalid-R2.fq.gz"
    with gzip.open(bad, "wb") as stream:
        stream.write(decoded(Path(cells[-1]["read2"]))[:-4] + b"\n")
    commands.run([programs["cutadapt_python"], "-B", "-m", "cutadapt", "--report=minimal", "-a", request["trimming"]["read2"]["adapter"], bad], root, expected=1)
    negative = copy.deepcopy(request)
    negative["cells"][-1]["read2"] = str(bad)
    invalid = native("native-late-invalid-fastq", negative, 2)
    assert (invalid / "workspace/cell-000001/allc").is_dir()
    negative = copy.deepcopy(request)
    negative["yap_runtime_binding"] = str(root / "missing-runtime.json")
    native("native-missing-runtime", negative, 3)
    assert pin(module_path)["sha256"] == source_profile["original_module_sha256"]
    write(root / "SUMMARY.json", {"status": "WHOLE_ORIGINAL_AND_PACKAGED_YAP_COHORTS_MATCH", "mode": args.mode, "engine_basis": args.basis, "bismark": mapper["bismark"], "aligner": mapper["aligner"], "whole_cells": len(cells), "comparisons": comparisons, "negative_cohorts": ["late_allc_capacity_FAIL2", "original_confirmed_late_invalid_fastq_FAIL2", "missing_runtime_SKIP3"], "jar": pin(args.jar), "whole_original_contact_module": pin(module_path), "bam_comparison": "Every record/core field/non-PG typed tag and SQ/RG/HD header. PG lineage/command paths retained raw but excluded from scientific equality; coordinate-tie multisets compared, pre-contact name order compared exactly.", "gzip_comparison": "Every decoded byte/CRC/EOF; raw containers retained independently.", "biological_replication": False, "catalog_credit": 0})
    print("Whole original pipeline and actual packaged Java match; late failures refused without completed prefixes.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as failure:
        if "--out" in sys.argv:
            output = Path(sys.argv[sys.argv.index("--out") + 1]).absolute()
            if output.is_dir():
                write(output / "FAILURE.json", {"status": "FAIL2_ORIGINAL_PACKAGED_COMPARISON_INCOMPLETE", "cause": str(failure), "required_action": "Inspect every original/native command ledger and full raw outputs. No qualification or shorter input/output prefix is admitted. Correct the adapter or declare genuine source failure; never patch upstream, repair identifiers or suppress mismatches."})
                (output / "failure.stacktrace").write_text(traceback.format_exc())
        raise
