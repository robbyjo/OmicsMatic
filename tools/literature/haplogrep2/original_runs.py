"""Run historical HaploGrep releases directly on unchanged public source inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess


JARS = {
    "2.4.0":"f11bddf6f2ca792663f82b84268a19bf071c07d64b41a4a4eda2cb2099f1326b",
    "2.1.25":"0197ab269bb1cb12cf033c05c8770900b73cc400a3c93573049641d7e5153ad1",
    "2.1.16":"424d17c0e6e9ab4348d06293053a7edfacd24a606790b8badd1391408c48998e",
}
CASES = {
    "phase1_build17": ("test-data/vcf/ALL.chrMT.phase1.vcf.gz", "vcf", "17", []),
    "phase1_build15": ("test-data/vcf/ALL.chrMT.phase1.vcf.gz", "vcf", "15", []),
    "phase1_jaccard": ("test-data/vcf/ALL.chrMT.phase1.vcf.gz", "vcf", "17", ["--metric","jaccard"]),
    "phase1_hamming": ("test-data/vcf/ALL.chrMT.phase1.vcf.gz", "vcf", "17", ["--metric","hamming"]),
    "HG00097_ranks": ("test-data/vcf/HG00097.vcf", "vcf", "17", ["--hits", "10"]),
    "HG00097_first": ("test-data/vcf/HG00097.vcf", "vcf", "17", []),
    "H100_hsd": ("test-data/h100.hsd.txt", "hsd", "17", ["--extend-report"]),
    "H100_fasta": ("test-data/h100/H100.fasta", "fasta", "17", ["--extend-report"]),
    "accession_fasta": ("test-data/fasta/AY195749.fasta", "fasta", "17", []),
    "build17_reference_profiles": ("test-data/hsd/Phylotree17.hsd", "hsd", "17", []),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ["refs","out"]: ap.add_argument(name, type=Path)
    ap.add_argument("--cases", nargs="+", choices=list(CASES), default=list(CASES))
    ap.add_argument("--releases", nargs="+", choices=list(JARS), default=list(JARS))
    a = ap.parse_args()
    refs, out = a.refs.resolve(), a.out.resolve()
    out.mkdir()
    def run(job):
        version, case = job
        directory = out / (version + "-" + case)
        directory.mkdir()
        jar = refs / ("haplogrep-" + version + ".jar")
        assert sha(jar) == JARS[version]
        source, kind, build, extra = CASES[case]
        args = ["java", "-XX:ActiveProcessorCount=2", "-Xmx2500m", "-jar", str(jar)]
        if version == "2.4.0": args.append("classify")
        args += ["--in", str(refs / source), "--format", kind, "--phylotree", build,
                 "--out", "report.tsv", *extra]
        with (directory / "console.txt").open("x") as log:
            rc = subprocess.run(args, cwd=directory, stdout=log, stderr=subprocess.STDOUT).returncode
        files = {p.name:dict(bytes=p.stat().st_size, sha256=sha(p))
                 for p in directory.iterdir() if p.name != "console.txt"}
        record = dict(version=version, case=case, exit_code=rc, source_sha256=sha(refs/source),
                      original_jar_sha256=JARS[version], files=files)
        (directory / "run.json").write_text(json.dumps(record,indent=2) + "\n")
        print(version, case, rc, {n:v['bytes'] for n,v in files.items()}, flush=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(run, ((v,c) for v in a.releases for c in a.cases)))


if __name__ == "__main__":
    main()
