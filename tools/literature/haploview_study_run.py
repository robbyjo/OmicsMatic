"""Run the same private paper-reference panels through direct and packaged Haploview paths."""
import argparse
import concurrent.futures
import hashlib
import shlex
import subprocess
from pathlib import Path

CLASS = "edu.mit.wi.haploview.HaploView"


def execute(command, folder, label):
    log = folder / (label + ".log")
    (folder / (label + ".command.txt")).write_text(shlex.join(map(str, command)) + "\n")
    with log.open("w") as handle:
        subprocess.run(command, cwd=folder, stdout=handle, stderr=subprocess.STDOUT, check=True)


def fit(job, args):
    panel, phase = job
    paper = panel.parent.name
    haps = phase == "phased"
    source = panel / ("panel.haps" if haps else "panel.ped")
    info = panel / "markers.info"
    direct = panel / ("direct-" + phase)
    if not (direct / "result.LD").exists():
        direct.mkdir()
        execute([args.original_java, "-Djava.awt.headless=true", "-cp", args.original_jar, CLASS, "-n",
                 "-haps" if haps else "-pedfile", source, "-info", info, "-skipcheck", "-dprime",
                 "-svg", "-ldcolorscheme", "RSQ", "-ldvalues", "RSQ", "-out", direct / "result"], direct, "run")
    base = ["java", "-jar", args.package, "haploview"]
    quiet = ["--no-config", "--no-log"]
    adapter = panel / ("adapter-" + phase)
    native = panel / ("native-" + phase)
    plot = panel / ("plot-" + phase)
    execute(base + ["call-original", "--runtime-version", "4.2", "--jar", args.original_jar,
                    "--java", args.original_java, "--haplotypes" if haps else "--ped", source,
                    "--info", info, "--skip-checks", "true", "--map", "svg", "--color", "rsq", "--values",
                    "rsq", "--out", adapter] + quiet, panel, adapter.name)
    execute(base + ["pairs", "--vcf", panel / "panel.vcf", "--chr", "1" if paper == "P192" else "19",
                    "--min-maf", "0", "--min-call-rate", "0", "--min-hwe", "0", "--phase", phase,
                    "--out", native] + quiet, panel, native.name)
    kwargs = ["--highlight", "rs10494217"] if paper == "P192" else []
    execute(base + ["plot", "--ld", native / "pairs.LD", "--info", info, "--color", "rsq",
                    "--values", "rsq", "--format", "both", "--out", plot] + kwargs + quiet, panel, plot.name)
    print(paper, panel.name, phase, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage", type=Path, required=True)
    for k in ("package", "original-jar", "original-java"):
        ap.add_argument("--" + k, type=Path, required=True)
    ap.add_argument("--package-sha256", required=True)
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    if hashlib.sha256(args.package.read_bytes()).hexdigest() != args.package_sha256:
        raise ValueError("Package SHA-256 differs")
    groups = sorted(p for p in (args.stage / "study").glob("*/*") if (p / "panel.vcf").exists())
    jobs = [(p, phase) for p in groups for phase in ("phased", "unphased")]
    with concurrent.futures.ThreadPoolExecutor(args.workers) as executor:
        for task in [executor.submit(fit, j, args) for j in jobs]:
            task.result()


if __name__ == "__main__":
    main()
