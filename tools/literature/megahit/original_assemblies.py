"""Run the two MEGAHIT releases on the exact public mixed freshwater paired libraries."""
import argparse
import hashlib
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

RELEASES = ("1.1.4", "1.2.9")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True, help="New output parent")
    p.add_argument("--runtime-root", type=Path, required=True)
    p.add_argument("--jar", type=Path, help="Omit for direct original execution")
    p.add_argument("--expected-jar-sha256")
    p.add_argument("--release", choices=RELEASES, action="append")
    p.add_argument("--k-list", help="Explicit MEGAHIT k series; omitted for release defaults")
    p.add_argument("--min-contig-len", default=200, type=int)
    args = p.parse_args()
    if args.jar:
        with args.jar.open("rb") as stream:
            sha = hashlib.file_digest(stream, "sha256").hexdigest()
        if sha != args.expected_jar_sha256:
            p.error("The producer SHA-256 differs from the supplied lock")
    args.out.mkdir(parents=True, exist_ok=False)

    def run(release):
        runtime = (args.runtime_root / release).resolve()
        dest = (args.out / release).resolve()
        r1 = (args.data / "mixed.1.fq").resolve()
        r2 = (args.data / "mixed.2.fq").resolve()
        env = dict(os.environ, LC_ALL="C", OMP_NUM_THREADS="1")
        if args.jar:
            command = ["java", "-XX:ActiveProcessorCount=2", "-jar", args.jar.resolve(),
                       "megahit", "assemble-original", "--release", release,
                       "--runtime-dir", runtime, "--reads1", r1, "--reads2", r2,
                       "--threads", "1", "--memory", "4000000000", "--min-contig-len",
                       str(args.min_contig_len), "--keep-intermediates", "true", "--out", dest]
        else:
            env["PATH"] = str(runtime / "bin") + os.pathsep + env["PATH"]
            command = [runtime / "bin/megahit", "-1", r1, "-2", r2, "-t", "1",
                       "-m", "4000000000", "--min-contig-len", str(args.min_contig_len), "-o", dest]
        if args.k_list:
            command.extend(["--k-list", args.k_list])
        with (args.out / (release + ".console")).open("wb") as log:
            subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)

    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(run, args.release or RELEASES))


if __name__ == "__main__":
    main()
