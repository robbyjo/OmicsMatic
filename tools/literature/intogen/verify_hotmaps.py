"""Compare the packaged HotMAPS commands with a separate run of the pinned scripts."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import zipfile

from hotmaps_fixture import fixtures

SOURCE = "25164c0b421770e2ea618c0a6da3a0f8449ddb7c2efc864e67d9486701943166"

# Direct calls to the source formatter and the source structure worker. Run other
# stages as separate command-line processes, independently of the Java launcher.
FORMATTER = r"""
import csv, os, sys
sys.path.insert(0,os.path.abspath('upstream/core'))
os.environ['INTOGEN_DATASETS']=os.path.abspath('../data')
from intogen_core.formatters import hotmaps
with open('TEST.maf','wb') as handle:
    output=csv.writer(handle, delimiter='\t', lineterminator='\n')
    output.writerow(hotmaps.HEADER)
    output.writerows(hotmaps.parse('../data/TEST.parsed.tsv'))
"""
WORKER = r"""
import os, sys, csv, json
import bgreference
import numpy as np
sys.path.insert(0, os.path.abspath('upstream/scripts'))
import hotspot
bgreference.REF_PATHS['hg19']=os.path.abspath('../data/hg19')
bgreference.REF_MMAPS['hg19']={}
hotspot.opts = dict(radius=10., num_simulations=10000, seed=17, stop_criterion=np.inf,
                    tumor_type='EVERY', database='mapping.db')
info=hotspot.utils.read_pdb_info('../data/hotmaps/fully_described_pdb_info.txt','../data/hotmaps/pdb')
np.random.seed(17)
scores, count = hotspot.process_structures(True,'mutation_tcga.TEST.txt',
                  '../data/hotmaps/coordinates.txt.gz',{'probabilities':{('CCC','CTC'):1.0}},info.items())
with open('hotspots.tsv','wb') as handle:
    writer=csv.writer(handle,delimiter='\t',lineterminator='\n')
    writer.writerow(['Structure','Tumor Type','Model','Chain','Mutation Residues',
                     'Residue Mutation Count','Mutation Density','Hotspot P-value'])
    writer.writerows(scores)
"""


def require(condition, label):
    if not condition:
        raise ValueError(label)


def original(root, python):
    direct = root / "direct"
    direct.mkdir()
    archive = Path(__file__).resolve().parents[3] / "src/main/resources/org/jlinalg/omics/intogen/hotmaps_v2023.zip"
    require(hashlib.sha256(archive.read_bytes()).hexdigest() == SOURCE, "source digest")
    with zipfile.ZipFile(archive) as files:
        files.extractall(direct / "upstream")
    core = direct / "upstream/core/intogen_core"
    for directory in (core, core / "formatters"):
        (directory / "__init__.py").touch()
    shutil.copyfile(root / "data/hotmaps/mupit_database.db", direct / "mapping.db")
    env = dict(os.environ, INTOGEN_DATASETS=str(root / "data"), HOME=str(direct), USERPROFILE=str(direct),
               LOCALAPPDATA=str(direct), APPDATA=str(direct), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")

    def run(*args):
        subprocess.run([str(python), "-E", "-s", "-B", *args], cwd=direct, env=env, check=True)

    def command(name, *args):
        run("upstream/scripts/" + name + ".py", *args)

    run("-c", FORMATTER)
    command("map_maf_to_structure", "--data-dir", ".", "--match-regex", "TEST.maf",
            "--output-dir", ".", "--database", "mapping.db")
    command("convert_maf_to_mupit", "--maf", "TEST.maf", "--tumor-type", "TEST", "--no-stratify",
            "-mt", "1000", "-i", ".", "--output", "TEST.maf.mupit", "--database", "mapping.db")
    command("filter_hypermutated", "--raw-dir", ".", "--match-regex", "TEST.maf",
            "--mut-threshold", "1000", "--sample-col", "Tumor_Sample_Barcode", "--data-dir", ".")
    command("count_mutations", "--data-dir", ".")
    command("format_mutations_table", "--data-dir", ".")
    run("-c", WORKER)
    command("multiple_testing_correction", "-i", "hotspots.tsv", "-f", "min", "-q", "0.05",
            "-m", "TEST.maf.mupit", "-o", "corrected.tsv", "-s", "cutoffs.tsv")
    command("find_hotspot_regions_gene", "-m", "corrected.tsv", "-a", "TEST.maf.mupit",
            "-p", "../data/hotmaps/fully_described_pdb_info.txt", "-r", "10.0", "-q", "0.05",
            "-o", "regions.tsv", "--pdb", "../data/hotmaps/pdb")
    command("postprocess", "regions.tsv", "corrected.tsv", "TEST.out.gz", "TEST.clusters.gz")
    return direct


def canonical(path):
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    return data.decode().replace("\r\n", "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--python", required=True, type=Path, help="Isolated upstream Python 2.7 executable")
    parser.add_argument("--work", required=True, type=Path)
    args = parser.parse_args()
    root = args.work.resolve()
    root.mkdir(parents=True, exist_ok=False)
    data = root / "data"
    fixtures(data)
    before = {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in data.rglob("*") if p.is_file()}
    direct = original(root, args.python.resolve())
    runs = {}

    def run(label, operation, *options, code=0):
        cmd = [args.java, "-jar", str(args.jar.resolve()), "intogen", "hotmaps-" + operation,
               *map(str, options), "--out", label]
        result = subprocess.run(cmd, cwd=root, text=True, capture_output=True)
        dest = root / label
        require(result.returncode == code, [cmd, result.stderr, result.stdout])
        require(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code, label)
        if code:
            require(("SKIP3" if code == 3 else "FAIL2") in result.stderr, label)
            require(not any(p.suffix in {".tsv", ".gz", ".mupit"} for p in dest.iterdir()), label)
        runs[label] = code

    vep = ["--vep", "data/TEST.parsed.tsv", "--chain", "data/liftover/hg38ToHg19.over.chain.gz"]
    shared = ["--signature", "data/signature.json", "--datasets", data, "--hg19", data / "hg19",
              "--cohort", "TEST", "--seed", "17"]
    python = ["--python", args.python.resolve()]
    run("prepared", "prepare", *vep)
    require(canonical(root / "prepared/cohort.in.maf") == canonical(direct / "TEST.maf")
            == canonical(data / "TEST.in.maf"), "MAF preparation")
    run("native", "correct", "--hotspots", direct / "hotspots.tsv", "--mupit", direct / "TEST.maf.mupit")
    run("analysis", "original", *vep, *shared, *python)
    run("from-maf", "original", "--mutations", "prepared/cohort.in.maf", *shared, *python)
    run("unavailable", "original", *vep, *shared, "--python", root / "no-such-runtime", code=3)
    run("invalid", "original", *vep, *shared, *python, "--mutations", "prepared/cohort.in.maf", code=2)
    chrom = data / "hg19/chr1.txt"
    chrom.rename(chrom.with_suffix(".hold"))
    try:
        run("missing", "original", *vep, *shared, *python, code=3)
    finally:
        chrom.with_suffix(".hold").rename(chrom)

    hashes = {}
    for name in ("TEST.maf.mupit", "coverage_info.txt", "hotspots.tsv", "corrected.tsv", "cutoffs.tsv",
                 "regions.tsv", "TEST.out.gz", "TEST.clusters.gz"):
        ref = canonical(direct / name)
        for mode in ["analysis", "from-maf"]:
            require(ref == canonical(root / mode / name), (mode, name))
        hashes[name] = hashlib.sha256(ref.encode()).hexdigest()
    analysis = root / "analysis"
    require(canonical(root / "native/corrected.tsv") == canonical(analysis / "native-corrected.tsv"),
            "Standalone Java correction")
    require("ZULU/TXZULU/58" in (analysis / "WARNINGS.md").read_text(), "Unreported omitted group")
    runtime = json.loads((analysis / "runtime.json").read_text())
    require(runtime["simulations"] == 10000 and runtime["structures"] == 6, "Incomplete structure analysis")
    require(len(runtime["references"]) == 7, "Reference tracking")
    require(before == {p: hashlib.sha256(p.read_bytes()).hexdigest() for p in data.rglob("*") if p.is_file()},
            "The reference bundle changed")

    def rows(name):
        return list(csv.DictReader(io.StringIO(canonical(analysis / name)), delimiter="\t"))

    genes = rows("TEST.out.gz")
    require({r["GENE"]: int(r["TOTAL_HSP"]) for r in genes} ==
            {"ALPHA": 1, "BETA": 1, "GAMMA": 2, "DELTA": 0, "EPSILON": 0}, "Spatial control")
    clusters = rows("TEST.clusters.gz")
    require(len(clusters) == len(rows("corrected.tsv")) == 10, "Corrected site count")
    for row in clusters:
        old = list(map(int, row["genomic position hg19"].split(",")))
        new = list(map(int, row["genomic position"].split(",")))
        require([n + 100 for n in old] == new, "Codon projection")
    require(len(rows("TEST.maf.mupit")) == 26 and len(rows("hotspots.tsv")) == 6, "Mapping")
    require(sum(len(r["Mutation Residues"].split(",")) for r in rows("hotspots.tsv")) == 11,
            "Final group should exist before correction")
    report = dict(source_sha256=SOURCE, exits=runs, compared=hashes, mapped=26, structures=6,
                  simulations_per_structure=10000, residue_groups=11, retained=10, genes=5, regions=4,
                  omitted="ZULU/TXZULU/58", codon_bases_checked=30, seed=17)
    (root / "report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print("PASS", len(hashes), "reference tables per route,", len(runs), "exit codes")


if __name__ == "__main__":
    main()
