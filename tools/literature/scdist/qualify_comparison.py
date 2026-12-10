"""Compare an OmicsMatic JAR with the original scDist 1.1.5 cell-type function."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def run(jar, rscript, library, output):
    output.mkdir(parents=False, exist_ok=False)
    script = Path(__file__).with_name("qualify_compare.R").resolve()
    env = dict(os.environ, R_LIBS=str(library), R_LIBS_USER=str(library), OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", LC_ALL="C")
    cases = {}
    def execute(command, log, folder):
        with (folder/log).open("xb") as stream:
            return subprocess.run(list(map(str,command)), cwd=folder, env=env,
                                  stdout=stream, stderr=subprocess.STDOUT).returncode

    for case in ("pbmc", "weighted", "rank-limit", "one-type"):
        folder = output/case
        folder.mkdir()
        def oracle(action):
            return execute([rscript,"--vanilla",script,action,folder,case], action+".log",folder)
        if oracle("inputs") != 0:
            raise RuntimeError(f"Reference preparation failed: {folder/'inputs.log'}")
        direct_code = oracle("direct")
        command = ["java","-XX:ActiveProcessorCount=2","-Xmx1g","-jar",jar,"scdist","compare-original",
                   "--expression",folder/"expression.tsv","--metadata",folder/"metadata.tsv","--clusters","class",
                   "--condition","group","--pcs","2" if case == "rank-limit" else "3","--min-cells","6",
                   "--seed","641","--rscript",rscript,"--r-library",library,"--out",folder/"packaged"]
        if case == "weighted":
            command += ["--weights",folder/"weights.tsv"]
        code = execute(command, "packaged.log", folder)
        if direct_code != 0 or code != 0:
            if case == "one-type" and direct_code != 0 and code == 2:
                cases[case] = dict(direct_exit=direct_code, packaged_exit=code, source_failed=True)
                continue
            raise RuntimeError(f"{case} exited {direct_code} direct / {code} packaged. Inspect {folder}.")
        if oracle("check") != 0:
            raise RuntimeError(f"Comparison failed: {folder/'check.log'}")
        with (folder/"verified.tsv").open(newline="",encoding="utf8") as stream:
            record, = csv.DictReader(stream, delimiter="\t")
        cases[case] = dict(record, direct_exit=direct_code, packaged_exit=code)
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    receipt = dict(status="PASS", upstream="scDist 1.1.5",
                   source_commit="a198d22a2121474f5b0ebe53f2bd3c7d56fabb84",
                   oracle="condition_v_celltype_distance from the unmodified installed namespace",
                   reference="SeuratObject::pbmc_small normalized RNA assay and groups column",
                   reference_scope="Public PBMC demonstration measurements; group labels are used as a software control.",
                   jar_sha256=sha(jar), control_script_sha256=sha(script), cases=cases)
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar","rscript","library","out"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    run(args.jar.resolve(), args.rscript.resolve(), args.library.resolve(), args.out.resolve())
