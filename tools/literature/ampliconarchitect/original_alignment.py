"""Prepare the entire public GBM39 paired-end library with the released AmpliconSuite BWA/markdup pipeline."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

SOURCE = "https://raw.githubusercontent.com/AmpliconSuite/AmpliconSuite-pipeline/9b6cf5696ddc7e6d9bb8bea3ee15dd11cd04ce94/AmpliconSuite-pipeline.py"
ENA = (("SRR4009231_1.fastq.gz", 478610062, "4494455ea257ba440ea70e7e59f797cd"),
       ("SRR4009231_2.fastq.gz", 489580760, "9d28fd58329ddd3652fcc13b713ce2de"))


def main():
    p = argparse.ArgumentParser(__doc__)
    p.add_argument("--reads", type=Path, required=True)
    p.add_argument("--fasta", type=Path, required=True)
    p.add_argument("--bwa", type=Path, required=True)
    p.add_argument("--samtools", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=8)
    a = p.parse_args()
    if a.threads < 1:
        raise ValueError("Expected positive threads")
    inputs = []
    for name, size, md5 in ENA:
        path = a.reads / name
        with path.open("rb") as handle:
            if path.stat().st_size != size or hashlib.file_digest(handle, "md5").hexdigest() != md5:
                raise ValueError("Public input differs: " + name)
        inputs.append(str(path.resolve()))
    dest = a.out.resolve()
    dest.mkdir(parents=True, exist_ok=False, mode=0o700)
    bam = dest / "GBM39_FF-8.cs.rmdup.bam"
    calls = [[a.bwa, "mem", "-K", "10000000", "-t", str(a.threads), a.fasta.resolve(), *inputs],
             [a.samtools, "fixmate", "-m", "-u", "-", "-"],
             [a.samtools, "sort", "-m", "4G", "-@", str(a.threads), "-u", "-"],
             [a.samtools, "markdup", "-r", "-s", "-", bam]]
    procs = []
    logs = []
    try:
        for i, cmd in enumerate(calls):
            log = (dest / f"stage-{i}.log").open("xb")
            logs.append(log)
            previous = procs[-1].stdout if procs else None
            proc = subprocess.Popen(cmd, cwd=dest, stdin=previous, stderr=log,
                                    stdout=subprocess.PIPE if i < len(calls)-1 else subprocess.DEVNULL)
            procs.append(proc)
            if previous:
                previous.close()
        codes = [q.wait() for q in procs]
        if any(codes):
            raise RuntimeError(f"Original library preparation exited {codes}; inspect private stage logs")
    finally:
        for proc in procs:
            if proc.poll() is None:
                proc.terminate()
                proc.wait()
        for log in logs:
            log.close()
    subprocess.run([a.samtools, "quickcheck", "-v", bam], check=True)
    subprocess.run([a.samtools, "index", "-@", str(a.threads), bam], check=True)
    total = int(subprocess.check_output([a.samtools, "view", "-c", bam], text=True))
    mapped = int(subprocess.check_output([a.samtools, "view", "-c", "-F", "4", bam], text=True))
    check = {"status":"PASS", "source":SOURCE, "sample":"GBM39_FF-8", "run":"SRR4009231",
             "published_raw_bases":1186957800, "alignment_records":total, "mapped_records":mapped,
             "inputs":[{"name":n,"bytes":s,"published_md5":h} for n,s,h in ENA],
             "bwa":subprocess.run([a.bwa],capture_output=True,text=True).stderr.split("Version: ")[1].splitlines()[0],
             "samtools":subprocess.check_output([a.samtools,"--version"],encoding="utf8",errors="replace").splitlines()[0],
             "threads":a.threads,"outputs_private":True}
    assert total>=mapped>0
    (dest/"alignment.json").write_text(json.dumps(check,indent=2)+"\n")


if __name__ == "__main__":
    main()
