import argparse
import subprocess
import sys
from pathlib import Path

from native_compare import digest


def run():
    parser = argparse.ArgumentParser(description="Run both CELLECT annotation backends and compare the complete files.")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--jar-sha256", required=True)
    parser.add_argument("--specificity", type=Path, required=True)
    parser.add_argument("--bim", type=Path, required=True)
    parser.add_argument("--sizes", type=Path, required=True)
    parser.add_argument("--genes", type=Path, required=True)
    parser.add_argument("--chrom", type=int, required=True)
    parser.add_argument("--window-kb", type=int, required=True)
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if digest(args.jar) != args.jar_sha256:
        raise ValueError("JAR SHA-256 does not match the qualified artifact")
    out = args.output
    out.mkdir(exist_ok=False)
    for engine in ("native", "original"):
        command = ["java", "-Xmx2g", "-XX:ActiveProcessorCount=1", "-jar", str(args.jar), "cellect", "annotate",
                   "--backend", engine, "--specificity", str(args.specificity), "--bim", str(args.bim),
                   "--chrom-sizes", str(args.sizes), "--gene-coordinates", str(args.genes),
                   "--chrom", str(args.chrom), "--window-kb", str(args.window_kb), "--out", str(out / engine)]
        if engine == "original":
            command.extend(["--runtime", str(args.runtime)])
        with (out / (engine + ".log")).open("w") as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    subprocess.run([sys.executable, "-B", str(Path(__file__).with_name("native_compare.py")),
                    "--original", str(out / "original" / "results"), "--native", str(out / "native" / "results"),
                    "--bim", str(args.bim), "--genes", str(args.genes), "--sizes", str(args.sizes),
                    "--specificity", str(args.specificity), "--jar", str(args.jar),
                    "--window-kb", str(args.window_kb), "--out", str(out / "comparison.json")], check=True)


if __name__ == "__main__":
    run()
