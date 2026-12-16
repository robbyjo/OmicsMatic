"""Compare the packaged SCENT models to the hash-pinned P153 study notebooks and SCENT 1.0.0."""
import argparse
import csv
import hashlib
import json
import math
import random
import subprocess
from pathlib import Path

if not __debug__:
    raise SystemExit("Run this verifier without Python -O.")
parser = argparse.ArgumentParser(description=__doc__)
for arg in ("java", "jar", "rscript", "notebooks", "work", "receipt"):
    parser.add_argument("--" + arg, required=True, type=lambda p: Path(p).resolve())
a = parser.parse_args()
root = a.work
root.mkdir(parents=True)
assert not a.receipt.exists()


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("x", encoding="utf8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def run(label, *arguments, code=0):
    dest = root / label
    p = subprocess.run([a.java, "-jar", a.jar, "scent", *arguments, "--out", dest, "--no-config", "--no-log"],
                       cwd=root, capture_output=True, text=True, timeout=900)
    assert p.returncode == code, (label,p.stdout,p.stderr)
    assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == code
    if code:
        assert ("SKIP3" if code == 3 else "FAIL2") in p.stderr and not list(dest.glob("*.tsv"))
    return dest


notebooks = {
    "500.250204": "59b6a0b5ced97251535d85929df90843062ddc2ec35bdaa497e188c7b03fbb6e",
    "2500.250324": "5b1db96f0da9b6fe1672fcb3bdc0949f751e7bd946dd70842c2bc3042af7bd25",
    "25000.250329.reuse": "0ed4c39c6667a86e350d4a8a61290096e837a4eef21fc4f5ab5125d114bea315",
}
for name, expected in notebooks.items():
    p = a.notebooks / ("BMMC5.B." + name + ".ipynb")
    assert digest(p) == expected
    cells = ["".join(c["source"]) for c in json.loads(p.read_text(encoding="utf8"))["cells"] if c["cell_type"] == "code"]
    block, = [s for s in cells if "SCENT_algorithm.modified" in s and "function" in s and "boot::boot" in s]
    definition = block[block.index("SCENT_algorithm.modified"):]
    (root / ("reference-" + name.split(".")[0] + ".R")).write_text(definition, encoding="utf8")

rng = random.Random(732)
samples = ["s%03d" % i for i in range(160)]
groups = ["A"] * 80 + ["B"] * 80
totals = [rng.randint(100, 340) for s in samples]
mito = [rng.randint(1, 50) for s in samples]
access = [rng.choice([1,2,4]) if i%2 else 0 for i in range(len(samples))]
strong = [rng.randint(0,2) + (5 if x else 0) for x in access]
null = [rng.randint(0,6) for x in access]
rare = [int(i%80 < 4) for i in range(len(samples))]
write(root/"cells.tsv", [["cell","cell_type","nUMI","nMito"], *zip(samples,groups,totals,mito)])
write(root/"rna.tsv", [["gene", *samples], ["g1", *strong], ["g2", *null], ["g3", *rare]])
write(root/"atac.tsv", [["peak", *samples[::-1]], ["p1", *access[::-1]], ["p2", *([1]*len(samples))]])
write(root/"pairs.tsv", [["cell_type","gene","peak"], ["A","g1","p1"], ["A","g2","p1"], ["B","g2","p1"],
                         ["B","g3","p1"], ["A","g2","p2"]])

inputs = ["--cells","cells.tsv","--pairs","pairs.tsv","--rna","rna.tsv","--atac","atac.tsv","--seed","439"]
run("absent", "fit", *inputs, "--rscript", "unavailable", code=3)
run("invalid", "fit", *inputs, "--rscript", a.rscript, "--max-resamples", "3000", code=2)

fit = run("fit","fit",*inputs,"--rscript",a.rscript,"--keep-draws","true")
audit = read(fit/"audit.tsv")
assert [r["status"] for r in audit] == ["ok"]*3 + ["support","constant"]
observed = read(fit/"scores.tsv")
assert int(observed[0]["replicates"]) == 25000
rescored = run("rescore","score","--draws",fit/"draws.tsv")
independent = read(rescored/"scores.tsv")
reference = Path(__file__).with_name("reference.R")
subprocess.run([a.rscript,"--vanilla",reference],cwd=root,timeout=900,check=True)
expected = read(root/"expected.tsv")
assert len(observed) == len(independent) == len(expected) == 3
max_error = 0
for x,y,z in zip(observed,expected,independent,strict=True):
    for k in ("gene","peak","cell_type"):
        assert x[k] == y[k] == z[k]
    for k in ("beta","se","z","p","boot_basic_p","signed_log10","FDR"):
        v,w = float(x[k]),float(y[k])
        assert math.isclose(v,w,rel_tol=1e-10,abs_tol=1e-12), (k,v,w)
        max_error = max(max_error,abs(v-w))
        if k not in ("se","z","p"):
            assert x[k] == z[k], (k,x[k],z[k])
summary = dict(jar_sha256=digest(a.jar), notebooks_sha256=notebooks,reference_sha256=digest(reference),
               verifier_sha256=digest(Path(__file__)),versions=(fit/"versions.txt").read_text().splitlines(),
               synthetic=True, observations=len(samples), scored=len(observed), checked_fields=len(observed)*7,
               resamples=[int(r["replicates"]) for r in observed], identical_native_rescore=True,
               exclusions=["support","constant"], max_absolute_error=max_error, exits=[0,2,3])
with a.receipt.open("x",encoding="utf8") as f:
    print(json.dumps(summary,indent=2),file=f)
print(summary)
