# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the pinned IntOGen v2023 HotMAPS stages in an isolated working directory."""
import csv
import hashlib
import json
import os
import re
import sys


def unavailable(message):
    sys.stderr.write("SKIP3. " + message + "\n")
    sys.exit(3)


def require(test, message):
    if not test:
        raise ValueError(message)


def step(name, *args):
    path = os.path.join(scripts, name + ".py")
    sys.argv = [path] + list(args)
    print("Running " + name)
    sys.stdout.flush()
    execfile(path, {"__name__": "__main__", "__file__": path})


class SerialPool(object):
    """Avoid relying on POSIX fork inheritance of the global hotspot.opts."""
    def __init__(self, cores):
        require(cores == 1, "Only serial execution is supported")

    def imap_unordered(self, worker, chunks):
        for chunk in chunks:
            yield worker(chunk)


if sys.version_info[:2] != (2, 7):
    unavailable("Supply an isolated Python 2.7 runtime. See the HotMAPS guide.")

cohort, datasets, reference, signature, seed = sys.argv[1:]
scripts = os.path.abspath("v2023/scripts")
sys.path.insert(0, scripts)
os.environ["INTOGEN_DATASETS"] = datasets
for key in ["HOME", "USERPROFILE", "APPDATA", "LOCALAPPDATA", "TMP", "TEMP", "TMPDIR"]:
    os.environ[key] = os.getcwd()
for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"]:
    os.environ[key] = "1"
try:
    import numpy as np
    import pandas
    import Bio.PDB
    import pyliftover
    import bgreference
    import hotspot
except ImportError as error:
    unavailable("Missing Python dependency. " + str(error))

versions = [np.__version__, pandas.__version__, Bio.__version__]
if versions != ["1.16.5", "0.24.2", "1.76"]:
    unavailable("Install NumPy 1.16.5, pandas 0.24.2 and Biopython 1.76 in the private interpreter.")
# Preload the local bgreference cache. Do not consult the data downloader.
bgreference.REF_PATHS["hg19"] = reference
bgreference.REF_MMAPS["hg19"] = {}
base = os.path.join(datasets, "hotmaps")
db = "mapping.db"
maf = cohort + ".maf"
mupit = maf + ".mupit"
info = os.path.join(base, "fully_described_pdb_info.txt")
pdb = os.path.join(base, "pdb")
coords = os.path.join(base, "coordinates.txt.gz")
mutation_file = "mutation_tcga." + cohort + ".txt"

step("map_maf_to_structure", "--data-dir", ".", "--match-regex", maf,
     "--output-dir", ".", "--database", db)
step("convert_maf_to_mupit", "--maf", maf, "--tumor-type", cohort, "--no-stratify",
     "-mt", "1000", "-i", ".", "--output", mupit, "--database", db)
step("filter_hypermutated", "--raw-dir", ".", "--match-regex", maf, "--mut-threshold",
     "1000", "--sample-col", "Tumor_Sample_Barcode", "--data-dir", ".")
step("count_mutations", "--data-dir", ".")
step("format_mutations_table", "--data-dir", ".")

def ids(path):
    with open(path, "r") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        return set(r[0] for r in reader)


selected = ids(mutation_file)
require(selected, "No mapped missense residues. Check the cohort and the hg19 mapping database.")
require(all(re.match(r"^[A-Za-z0-9_.-]+$", s) for s in selected), "Malformed structure identifier")
files = set()
descriptions = hotspot.utils.read_pdb_info(info, pdb)
for structure in selected:
    if structure not in descriptions:
        unavailable("No PDB annotation for " + structure)
    path = os.path.realpath(descriptions[structure]["path"])
    require(path.startswith(os.path.realpath(pdb) + os.sep), "PDB file outside the supplied reference directory")
    files.add(path)
coordinates = hotspot.simulation_signatures.read_file_coordinates(coords)
matched = coordinates[coordinates["pdb_id"].isin(selected)]
if set(matched["pdb_id"]) != selected:
    unavailable("Provide coordinates for every mapped structure.")
for chrom in set(matched["chromosome"]):
    key = str(chrom)
    name = bgreference.SEQUENCE_NAME_MAPS["hg19"].get(key, key)
    require(re.match(r"^[A-Za-z0-9_.-]+$", name), "Unsafe chromosome name")
    files.add(os.path.join(reference, name + ".txt"))


def reference_hashes():
    result = {}
    for path in sorted(files):
        if not os.path.isfile(path):
            unavailable("Missing local reference " + path)
        h = hashlib.sha256()
        with open(path, "rb") as handle:
            for block in iter(lambda: handle.read(1048576), b""):
                h.update(block)
        result[path] = h.hexdigest()
    return result


before = reference_hashes()
for _, segment in matched.iterrows():
    chrom = str(segment["chromosome"])
    first, last = int(segment["start"]), int(segment["end"])
    if first < 2 or last < first or segment["strand"] not in ("+", "-"):
        raise ValueError("Check hg19 coordinates, strand and flanking bases")
    length = last - first + 3
    bases = bgreference.hg19(chrom, first - 1, size=length)
    require(len(bases) == length and re.match(r"^[ACGTN]+\Z", bases),
            "Expected unwrapped hg19 DNA covering each interval and both flanks")

sys.argv = ["hotspot.py", "--log-level=INFO", "-m", mutation_file, "-a", info,
            "-t", "EVERY", "-n", "10000", "-r", "10.0", "-c", "1", "-o", "hotspots.tsv",
            "-e", "structure.err", "--log=stdout", "-gc", coords, "-S", signature,
            "--maf", maf, "--database", db, "--pdb", pdb]
hotspot.opts = hotspot.parse_arguments()
hotspot.Pool = SerialPool
np.random.seed(int(seed))
hotspot.main(hotspot.opts)
require(ids("hotspots.tsv") == selected, "Incomplete structure output. Check reference coverage and signature weights.")
step("multiple_testing_correction", "-i", "hotspots.tsv", "-f", "min", "-q", "0.05",
     "-m", mupit, "-o", "corrected.tsv", "-s", "cutoffs.tsv")
step("find_hotspot_regions_gene", "-m", "corrected.tsv", "-a", mupit, "-p", info,
     "-r", "10.0", "-q", "0.05", "-o", "regions.tsv", "--pdb", pdb)
step("postprocess", "regions.tsv", "corrected.tsv", cohort + ".out.gz", cohort + ".clusters.gz")
require(before == reference_hashes(), "One or more structure or genome files changed during analysis")
with open("runtime.json", "w") as handle:
    json.dump(dict(python=sys.version.split()[0], numpy=versions[0], pandas=versions[1],
                   biopython=versions[2], structures=len(selected), references=before,
                   seed=int(seed), cores=1, simulations=10000), handle, indent=2, sort_keys=True)
