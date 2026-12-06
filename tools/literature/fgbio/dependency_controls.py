"""Check fgbio reference-sidecar and optional R behavior on the P036 designed software control."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

ORIGINAL_SHA = "bb875e9a9218b841f39bdd007492b56be25b4d112ef7c22311c554b7b60fcd2c"
SOURCE = "7a2ed42c3924aa80e0e27efd1bc1f94ec022aeac"
OPERATIONS = {
    "ZipperBams": ("zipper", "raw-zip.sam"),
    "FilterConsensusReads": ("filter-consensus", "consensus-zip/output.bam"),
    "ClipBam": ("clip", "queryname.bam"),
}
FILTER = ["--min-reads", "4", "2", "2", "--min-mean-base-quality", "50", "--min-base-quality", "60",
          "--max-read-error-rate", "0.025", "--max-base-error-rate", "0.05",
          "--require-single-strand-agreement", "true", "--max-no-call-fraction", "0.2"]
CLIP = ["--clipping-mode", "Hard", "--clip-overlapping-reads=true", "--read-one-five-prime", "7",
        "--read-two-five-prime", "7", "--sort-order", "Coordinate"]


def identity(path):
    with path.open("rb") as stream:
        return {"bytes": path.stat().st_size, "sha256": hashlib.file_digest(stream, "sha256").hexdigest()}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def execute(command, log, env):
    with log.open("x") as stream:
        return subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, env=env).returncode


def sam_records(samtools, path):
    raw = subprocess.check_output([samtools, "view", "--no-PG", path])
    rows = [line.split(b"\t") for line in raw.splitlines()]
    return b"".join(b"\t".join(row[:11] + sorted(row[11:])) + b"\n" for row in rows)


def binary_options(tool, fixture):
    if tool == "ZipperBams":
        return ["--unmapped", fixture / "reads/output.bam", "--tags-to-reverse", "Consensus",
                "--tags-to-revcomp", "Consensus"]
    return FILTER if tool == "FilterConsensusReads" else CLIP


def case_paths(root, case):
    if case == "noR":
        return root / "noR", root / "packaged-noR"
    mode, tool = case.split("-", 1)
    return root / mode / (tool + ".bam"), root / ("packaged-" + case)


def run_case(case, args):
    root, fixture = args.out, args.fixture
    original, packaged = case_paths(root, case)
    env = os.environ.copy()
    if case == "noR":
        env["PATH"] = str(original)
        source_args = ["CollectDuplexSeqMetrics", "--input", fixture / "group/output.bam", "--output",
                       original / "metrics", "--duplex-umi-counts"]
        packaged_args = ["duplex-metrics", "--input", fixture / "group/output.bam"]
    else:
        mode, tool = case.split("-", 1)
        command, input_name = OPERATIONS[tool]
        ref = root / mode / "test.fa"
        source_args = [tool, "--input", fixture / input_name, *binary_options(tool, fixture),
                       "--ref", ref, "--output", original]
        packaged_args = [command, "--input", fixture / input_name, "--reference", ref]
        if tool == "ZipperBams":
            packaged_args += ["--unmapped", fixture / "reads/output.bam", "--zip-stage", "raw"]
    java = [args.java, "-Xmx512m", "-XX:ActiveProcessorCount=2", "-jar"]
    source_exit = execute([*java, args.original_jar, *source_args], root / (case + ".log"), env)
    pkg_exit = execute([*java, args.producer_jar, "fgbio", *packaged_args, "--profile", "P036", "--jar",
                        args.original_jar, "--heap-mb", "512", "--out", packaged], root / (packaged.name + ".log"), env)
    return {"original": source_exit, "packaged": pkg_exit}


def compare(case, exits, args):
    original, packaged = case_paths(args.out, case)
    mode, tool = ("Rscript unavailable", "CollectDuplexSeqMetrics") if case == "noR" else case.split("-", 1)
    source_exit, pkg_exit = exits["original"], exits["packaged"]
    a, b = {}, {}
    row = dict(case=case, fgbio_operation=tool, reference_sidecars_or_R=mode,
               original_exit=source_exit, packaged_exit=pkg_exit, original_output_files=a, packaged_output_files=b)
    warn_file = packaged / "WARNINGS.md"
    warning = warn_file.read_text() if warn_file.exists() else ""
    if case == "noR":
        require((source_exit, pkg_exit) == (0, 0) and all(x in warning for x in ("Rscript", "ggplot2", "scales")), case)
        expected = {"metrics." + suffix + ".txt" for suffix in (
            "family_sizes", "duplex_family_sizes", "umi_counts", "duplex_umi_counts", "duplex_yield_metrics")}
        for folder, output in ((original, a), (packaged, b)):
            for path in folder.glob("metrics.*"):
                output[path.name] = identity(path)
        require(a == b and set(a) == expected, case + ": numeric metrics or optional PDF differed")
        row["optional_plot_status"] = "Unavailable R leaves five byte-identical numeric tables, no PDF, and a visible installation action."
    elif tool == "ZipperBams" and mode != "dict":
        require((source_exit, pkg_exit) == (1, 3) and "samtools dict" in warning and
                not (packaged / "output.bam").exists() and not original.exists(), case)
        require("Could not find dictionary next to reference file" in (args.out / (case + ".log")).read_text(), case)
        row["dependency_diagnostic"] = "Original dictionary lookup failure; packaged SKIP3 names the samtools dict recovery command."
    else:
        require((source_exit, pkg_exit) == (0, 0), case)
        result = packaged / "output.bam"
        sam = sam_records(args.samtools, original)
        require(sam == sam_records(args.samtools, result), case + ": ordered typed SAM records differ")
        a[original.name], b[result.name] = identity(original), identity(result)
        rows = len(sam.splitlines())
        row.update(ordered_SAM_records=rows, all_11_fields_and_typed_tags_exact=True,
                   normalized_records_sha256=hashlib.sha256(sam).hexdigest())
        if tool == "ZipperBams":
            require("matching read names" in warning, case + ": original header order warning missing")
            row["input_order_warning_visible"] = True
        if tool == "ClipBam":
            for path, output in ((original, a), (result, b)):
                index = path.with_suffix(".bai")
                output[index.name] = identity(index)
            idxstats = subprocess.check_output([args.samtools, "idxstats", original])
            require(idxstats == subprocess.check_output([args.samtools, "idxstats", result]), case)
            for path in (original, result):
                count = subprocess.check_output([args.samtools, "view", "-c", path, "chr17:1-20000000"])
                require(int(count) == rows, case + ": indexed lookup differed")
            row.update(matching_indexed_region_count=rows, matching_idxstats_sha256=hashlib.sha256(idxstats).hexdigest())
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("original-jar", "producer-jar", "fixture", "references", "out"):
        parser.add_argument("--" + key, required=True, type=lambda name: Path(name).resolve())
    parser.add_argument("--producer-sha256", required=True)
    parser.add_argument("--java", default=shutil.which("java"))
    parser.add_argument("--samtools", default=shutil.which("samtools"))
    parser.add_argument("--verify-existing", action="store_true", help="Verify files and recorded exit codes in a completed directory")
    args = parser.parse_args()
    require(identity(args.original_jar)["sha256"] == ORIGINAL_SHA, "Incorrect original release")
    require(identity(args.producer_jar)["sha256"] == args.producer_sha256, "Incorrect project producer")
    require(args.java and args.samtools, "Install Java and SAMtools and supply their executable paths")
    cases = [mode + "-" + tool for mode in ("none", "fai", "dict") for tool in OPERATIONS] + ["noR"]
    root = args.out
    if args.verify_existing:
        exits = json.loads((root / "exits.json").read_text())
    else:
        root.mkdir(mode=0o700)
        for mode in ("none", "fai", "dict"):
            d = root / mode
            d.mkdir()
            (d / "test.fa").symlink_to(args.references / "chr17.fa")
            if mode == "fai":
                (d / "test.fa.fai").symlink_to(args.references / "chr17.fa.fai")
            if mode == "dict":
                (d / "test.dict").symlink_to(args.references / "chr17.dict")
        (root / "noR").mkdir()
        with ThreadPoolExecutor(max_workers=3) as pool:
            exits = dict(zip(cases, pool.map(lambda case: run_case(case, args), cases)))
        (root / "exits.json").write_text(json.dumps(exits, indent=2) + "\n")
    rows = [compare(case, exits[case], args) for case in cases]
    inputs = ("raw-zip.sam", "reads/output.bam", "consensus-zip/output.bam", "queryname.bam", "group/output.bam")
    receipt = dict(schema_version=1, status="PASS", tool="fgbio", profile="P036", release="2.2.1",
                   source_commit=SOURCE, fgbio_jar=identity(args.original_jar), omicsmatic_jar=identity(args.producer_jar),
                   fixture="Designed chr17 duplex software control from tools/literature/fgbio/workflow_control.py; contains no patient input.",
                   comparison="Direct release JAR and packaged P036 stage used identical inputs. Ordered records compare all 11 SAM fields and every typed optional tag. Optional tags were sorted by name for comparison. Stored BAM/index hashes describe each original byte stream.",
                   input_files={n: identity(args.fixture / n) for n in inputs},
                   reference_files={n: identity(args.references / n) for n in ("chr17.fa", "chr17.dict", "chr17.fa.fai")},
                   verification_code_sha256=identity(Path(__file__))["sha256"],
                   source_files={"zipper": "src/main/scala/com/fulcrumgenomics/bam/ZipperBams.scala",
                                 "plot": "src/main/scala/com/fulcrumgenomics/umi/CollectDuplexSeqMetrics.scala"},
                   test_design={"FASTA": "Every directory has the same FASTA. none, fai and dict specify the adjacent sidecar set.",
                                "R": "Both numeric QC runs used a PATH containing no executable; Java was invoked by absolute path."},
                   cases=rows)
    encoded = (json.dumps(receipt, indent=2) + "\n").encode()
    output = root / "DEPENDENCY-CONTROLS.json"
    if output.exists():
        require(output.read_bytes() == encoded, "Saved receipt differs from reverified outputs")
    else:
        output.write_bytes(encoded)
    print(f"{len(rows)} dependency controls passed; {identity(output)['sha256']}")


if __name__ == "__main__":
    main()
