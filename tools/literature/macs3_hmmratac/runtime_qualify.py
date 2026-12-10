"""Run the MACS3 3.0.3 authors' measured yeast ATAC regression inputs and original/packaged controls."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess


NAME = "run"
THREAD_ENV = {"OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
              "NUMEXPR_NUM_THREADS": "1", "PYTHONHASHSEED": "0"}
SAVED = ["--save-states", "--save-likelihoods", "--save-training-data", "--save-digested"]


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def make_control(out):
    """Artificial ATAC fragments with short open cores, nucleosomal flanks and diffuse background."""
    rng = random.Random(327019)
    fragments = []
    training = []
    size = 2_000_000

    def add(center, length):
        length = max(18, round(length))
        start = max(0, min(size - length, round(center - length / 2)))
        fragments.append((start, start + length))

    for _ in range(19200):
        add(rng.randrange(size), rng.gauss(rng.choice([50, 200, 400, 600]), 18))
    for locus in range(40):
        center = 22_000 + locus * 48_000
        training.append(f"chrControl\t{center - 1400}\t{center + 1400}\n")
        for _ in range(3400):
            add(center + rng.uniform(-160, 160) + rng.gauss(0, 24), rng.gauss(55, 13))
        for side in [-1, 1]:
            for n, offset, length in [(235, 305, 200), (95, 460, 400), (45, 655, 600)]:
                for _ in range(n):
                    add(center + side * offset + rng.gauss(0, 65), rng.gauss(length, 20))
    out.mkdir()
    with (out / "fragments.bedpe").open("w") as f:
        for start, end in sorted(fragments):
            f.write(f"chrControl\t{start}\t{end}\n")
    (out / "training.bed").write_text("".join(training))


def intervals(path):
    result = []
    with path.open() as f:
        for line in f:
            if line.startswith(("track ", "#")) or not line.strip():
                continue
            fields = line.rstrip().split("\t")
            assert len(fields) == 10
            chrom, start, end = fields[:3]
            start, end = int(start), int(end)
            assert 0 <= start < end and -1 <= int(fields[9]) < end - start
            result.append((chrom, start, end))
    return result


def union_intervals(records):
    merged = []
    for chrom, start, end in sorted(records):
        if merged and merged[-1][0] == chrom and start <= merged[-1][2]:
            merged[-1] = (chrom, merged[-1][1], max(end, merged[-1][2]))
        else:
            merged.append((chrom, start, end))
    return merged


def golden(result, expected):
    actual = intervals(result)
    published = intervals(expected)
    union = sum(end - start for _, start, end in union_intervals(actual + published))
    separate = sum(end - start for entries in (actual, published)
                   for _, start, end in union_intervals(entries))
    jaccard = (separate - union) / union
    if not jaccard > 0.99:
        raise AssertionError(f"Published reference failed the authors' >0.99 interval Jaccard: {jaccard}")
    return {"rows": len(published), "observed_rows": len(actual), "basepair_jaccard": jaccard,
            "identical_interval_sets": set(actual) == set(published),
            "all_bytes_equal": digest(expected) == digest(result)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--macs3", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="new directory")
    parser.add_argument("--jar", type=Path, help="packaged comparison: supply both --jar and --baseline")
    parser.add_argument("--baseline", type=Path, help="completed direct-mode directory")
    args = parser.parse_args()
    if bool(args.jar) != bool(args.baseline):
        parser.error("--jar requires --baseline and vice versa")
    args.out = args.out.resolve()
    args.reference = args.reference.resolve()
    args.macs3 = args.macs3.resolve()
    args.out.mkdir()
    direct = not args.jar
    if not direct:
        args.baseline = args.baseline.resolve()
        args.jar = args.jar.resolve()
    reported = subprocess.check_output([args.macs3, "--version"], text=True).strip()
    assert reported == "macs3 3.0.3", reported
    for entry in json.loads(Path(__file__).with_name("runtime_yeast_inputs.json").read_text()):
        assert digest(args.reference / entry["file"]) == entry["sha256"], entry["file"]
    bam = args.reference / "yeast_500k_SRR1822137.bam"
    bed = args.reference / "yeast_500k_SRR1822137.bedpe.gz"
    with gzip.open(bed, "rb") as f:
        yeast_fragments = sum(1 for line in f if line.strip())
    results = {}
    control = args.out / "control"
    make_control(control)
    control_bed = control / "fragments.bedpe"
    control_training = control / "training.bed"

    def run(key, infile, fmt, flags, expected=None, failure=False, zero=False):
        target = args.out / key
        run_flags = ["--input", str(infile), "--format", fmt, "--name", NAME, *map(str, flags)]
        if direct:
            target.mkdir()
            argv = [args.macs3, "hmmratac", *run_flags, "--outdir", target]
        else:
            argv = ["java", "-jar", args.jar, "macs3", "hmmratac", *run_flags,
                    "--macs3", args.macs3, "--out", target]
        log = args.out / (key + ".log")
        with log.open("wb") as f:
            status = subprocess.run(argv, stdout=f, stderr=f, env={**os.environ, **THREAD_ENV}).returncode
        expected_status = (1 if direct else 2) if failure else int(direct and "--cutoff-analysis-only" in flags)
        if status != expected_status:
            raise AssertionError(f"{key} exit {status}, expected {expected_status}; inspect {log}")
        row = {"exit": status}
        outputs = {p.name: digest(p) for p in sorted(target.glob(NAME + "_*")) if p.is_file()}
        row["source_output_sha256"] = outputs
        peak = target / (NAME + "_accessible_regions.narrowPeak")
        if failure:
            text = log.read_text(errors="replace")
            if direct:
                assert "Not enough training regions" in text
            else:
                warnings = (target / "WARNINGS.md").read_text()
                original_table = args.baseline / key / (NAME + "_cutoff_analysis.tsv")
                recovered = target / "diagnostics" / original_table.name
                assert "FAIL2" in warnings and "training" in warnings.lower()
                assert recovered.is_file() and digest(recovered) == digest(original_table)
                row["recovered_diagnostic_sha256"] = digest(recovered)
            assert not peak.exists() and not (target / (NAME + "_model.json")).exists()
        elif "--cutoff-analysis-only" in flags:
            assert (target / (NAME + "_cutoff_analysis.tsv")).stat().st_size > 0 and not peak.exists()
        elif "--modelonly" in flags:
            assert (target / (NAME + "_model.json")).exists() and not peak.exists()
        else:
            row["peaks"] = len(intervals(peak))
            assert (row["peaks"] == 0) == zero, key
            if expected:
                row["published"] = golden(peak, args.reference / (expected + "_accessible_regions.narrowPeak"))
            if zero and not direct:
                assert "zero accessible peaks" in (target / "WARNINGS.md").read_text()
        if not direct and not failure:
            baseline = args.baseline / key
            expected_outputs = {p.name: digest(p) for p in baseline.glob(NAME + "_*") if p.is_file()}
            assert outputs == expected_outputs, (key, set(outputs) ^ set(expected_outputs),
                [k for k in set(outputs) & set(expected_outputs) if outputs[k] != expected_outputs[k]])
            row["all_original_files_byte_identical"] = True
        results[key] = row
        print(key, status, row.get("peaks"), row.get("published"), flush=True)

    def yeast(emission):
        options = ["--hmm-type", emission]
        suffix = "_poisson" if emission == "poisson" else ""
        key = "yeast-" + emission
        run(key, bam, "BAMPE", [*options, *SAVED], "hmmratac_yeast500k" + suffix)
        run(key + "-bedpe", bed, "BEDPE", options, "hmmratac_yeast500k_bedpe" + suffix)
        parent = args.out / key
        run(key + "-training", bam, "BAMPE", [*options, "--training", parent / (NAME + "_training_regions.bed")],
            "hmmratac_yeast500k" + suffix + "_load_training_regions")
        run(key + "-reuse", bam, "BAMPE", [*options, "--model", parent / (NAME + "_model.json")],
            "hmmratac_yeast500k" + suffix + "_load_hmm_model")

    def synthetic():
        opts = ["--no-fragem", "--training", control_training]
        run("synthetic-positive", control_bed, "BEDPE", [*opts, *SAVED])
        run("synthetic-modelonly", control_bed, "BEDPE", [*opts, "--modelonly"])
        run("synthetic-cutoff", control_bed, "BEDPE", ["--no-fragem", "--cutoff-analysis-only"])
        run("synthetic-zero", control_bed, "BEDPE",
            ["--no-fragem", "--minlen", "10000000", "--model", args.out / "synthetic-modelonly/run_model.json"], zero=True)
        run("synthetic-no-training", control_bed, "BEDPE",
            ["--no-fragem", "--lower", "1000000", "--upper", "1000001"], failure=True)

    with ThreadPoolExecutor(3) as pool:
        futures = [pool.submit(yeast, family) for family in ["gaussian", "poisson"]]
        futures.append(pool.submit(synthetic))
        for task in futures:
            task.result()
    receipt = {"status": "PASS", "source_commit": "8a833cf29e7357311ae6dc34d69175be5702b0ba",
               "engine": reported, "yeast_accession": "SRR1822137", "yeast_fragments": yeast_fragments,
               "jar_sha256": digest(args.jar) if args.jar else None,
               "synthetic_seed": 327019, "synthetic_fragments_sha256": digest(control_bed),
               "cases": dict(sorted(results.items()))}
    (args.out / "QUALIFICATION.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
