"""Run the release JAR on the authors' measured retrospective inputs, with a new output per case."""
import argparse
import concurrent.futures
import csv
import hashlib
from pathlib import Path
import subprocess


def run(root, jar, profile):
    name = profile["profile"]
    data = root / "analysis" / name
    out = data / "packaged"
    if out.exists():
        raise FileExistsError(out)
    model = "hnscc" if name == "HNSCC" else "benchmark"
    command = ["java", "-Xmx1400m", "-jar", str(jar), "nichenet", "activity",
               "--model", str(data.parent / f"model-{model}.tsv.gz"),
               "--geneset", str(data / "geneset"), "--background", str(data / "background"),
               "--ligands", str(data / "ligands"), "--rank-by", "pearson",
               "--top-ligands", profile["top_ligands"], "--top-targets", "250",
               "--out", str(out)]
    if name == "HNSCC":
        for key, f in (("receptors", "receptors"), ("lr-network", "lr-network.tsv"),
                       ("weighted-lr", "weighted-lr.tsv")):
            command.extend(["--" + key, str(data / f)])
    with (data / "packaged.log").open("w") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", type=Path)
    ap.add_argument("jar", type=Path)
    ap.add_argument("--sha256", required=True)
    args = ap.parse_args()
    root, jar = args.stage.resolve(), args.jar.resolve()
    with jar.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == args.sha256
    with (root / "analysis/profiles.tsv").open() as f:
        profiles = list(csv.DictReader(f, delimiter="\t"))
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        for outcome in [pool.submit(run, root, jar, row) for row in profiles]:
            outcome.result()
