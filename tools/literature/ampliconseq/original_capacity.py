#!/usr/bin/env python3
"""Use the direct benchmark's scheduler allocation with the authentic Nextflow 25.10.0."""
import hashlib
import os
from pathlib import Path
import sys


def main():
    source = Path(os.environ["AMPLICONSEQ_BENCHMARK_NEXTFLOW"]).absolute()
    with source.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != "294376ec555695ee0b92e21477600f97c113f2d1ed3fb1f480daf2ee439c4626":
            raise ValueError("Incorrect Nextflow distribution")
    args = sys.argv[1:]
    if "run" in args:
        if args.count("-c") != 1:
            raise ValueError("Expected the one generated userspace backend configuration")
        option = args.index("-c") + 1
        backend = Path(args[option])
        config = backend.read_text(encoding="utf-8")
        if not config.startswith("process.shell = [") or len(config.strip().splitlines()) != 1:
            raise ValueError("Unexpected backend configuration")
        combined = backend.with_name("matched-benchmark.config")
        with combined.open("x", encoding="utf-8") as f:
            f.write(config.rstrip("\n") + "\nexecutor.cpus = 12\nexecutor.memory = '64 GB'\n")
        args = [*args[:option], str(combined), *args[option + 1:]]
    os.execv(source, [str(source), *args])


if __name__ == "__main__":
    main()
