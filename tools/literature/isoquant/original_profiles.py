"""Compare the unmodified historical executable with the packaged original entry point."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess

PROFILES = {
    "annotated": ([("annotation", "chr22.gtf"), ("bam", "mcf7.bam")], {"data-type": "nanopore", "count-exons": "true", "sqanti-output": "true"}),
    "discovery": ([("bam", "mcf7.bam")], {"data-type": "nanopore"}),
    "quantification": ([("annotation", "chr22.gtf"), ("bam", "mcf7.bam")], {"data-type": "nanopore", "no-model-construction": "true", "normalization": "usable_reads", "transcript-quantification": "with_ambiguous"}),
    "remapping": ([("annotation", "chr22.gtf"), ("fastq", "observed.fastq")], {"data-type": "nanopore", "splice-correction": "none"}),
}
UPSTREAM = {"annotation":"genedb", "data-type":"data_type", "count-exons":"count_exons", "sqanti-output":"sqanti_output", "splice-correction":"splice_correction_strategy", "model-construction":"model_construction_strategy", "report-canonical":"report_canonical", "report-novel-unspliced":"report_novel_unspliced", "no-model-construction":"no_model_construction", "normalization":"normalization_method", "transcript-quantification":"transcript_quantification"}
SWITCHES = {"count-exons", "sqanti-output", "no-model-construction"}


def run(profile, args):
    files, options = PROFILES[profile]
    path = args.output / profile
    caller = str(args.executable.resolve())
    common = {"reference": str(args.inputs / "chr22.fa")}
    for key, name in files:
        common[key] = str(args.inputs / name)
    common.update(options)
    common["threads"] = "1"
    common["prefix"] = "observed"
    args.output.mkdir(exist_ok=True, parents=True)
    logfile = args.output / (profile + ".log")
    env = os.environ.copy()
    if args.jar:
        cmd = ["java","-jar",str(args.jar),"isoquant","original","--isoquant",caller,"--out",str(path)]
        for key, value in common.items():
            cmd.extend(["--"+key,value])
    else:
        home = args.output / ("home-" + profile)
        home.mkdir(exist_ok=True)
        env["HOME"] = str(home)
        cmd = [caller,"--output",str(path)]
        for key, value in common.items():
            cmd.append("--"+UPSTREAM.get(key,key))
            if key not in SWITCHES:
                cmd.append(value)
    with logfile.open("w") as stream:
        process = subprocess.run(cmd, stdout=stream, stderr=subprocess.STDOUT, env=env, timeout=3600)
    print(profile, process.returncode, flush=True)
    process.check_returncode()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--executable", type=Path, required=True)
    p.add_argument("--jar", type=Path)
    p.add_argument("--profiles", nargs="+", choices=list(PROFILES), default=list(PROFILES))
    a = p.parse_args()
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs = [pool.submit(run, name, a) for name in a.profiles]
        for job in jobs:
            job.result()


if __name__ == "__main__":
    main()
