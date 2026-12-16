"""Compare one deterministic simulated locus against upstream MR-link-2 v1.0.0."""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def simulate(root):
    rng = np.random.default_rng(10107)
    n, m = 400, 64
    g = rng.binomial(2, rng.uniform(.10, .45, size=m), size=(n, m))
    # Correlated blocks with some independent draws.
    for j in range(m):
        if j % 8:
            keep = rng.random(n) < .6
            g[keep, j] = g[keep, j - 1]
    ld = np.corrcoef(g.T)
    x = .12 * ld[:, 32] - .055 * ld[:, 15]
    y = .4 * x + .035 * ld[:, 50]
    packed = np.array([3, 2, 0], dtype=np.uint8)[g.T]
    packed[0, 0] = 1  # One missing genotype. Upstream removes this marker.
    packed[1] = 3     # Monomorphic.
    packed[2] = packed[3]  # Perfect LD. Upstream removes one of this pair.
    (root / "ref.bed").write_bytes(b"\x6c\x1b\x01" + (
        packed.reshape(m, -1, 4) @ np.array([1, 4, 16, 64], dtype=np.uint8)).tobytes())
    (root / "ref.fam").write_text("".join(f"F{i} I{i} 0 0 0 -9\n" for i in range(n)))
    (root / "ref.bim").write_text("".join(
        f"1 rs{j+10000} 0 {840000+j*5000} A G\n" for j in range(m)))
    for name, effect, size, offset in [("x", x, 40000, 0), ("y", y, 70000, 1)]:
        with (root / (name + ".tsv")).open("w", newline="") as f:
            rows = csv.writer(f, delimiter="\t", lineterminator="\n")
            rows.writerow("rsid chromosome base_pair_location effect_allele other_allele "
                          "beta standard_error p_value n".split())
            for j, beta in enumerate(effect):
                se = 1 / math.sqrt(size)
                beta += rng.normal() * se
                swap = (j + offset) % 3 == 0
                rows.writerow([f"rs{j+10000}", 1, 840000+j*5000, *("GA" if swap else "AG"),
                               -beta if swap else beta, se, math.erfc(abs(beta / se) / math.sqrt(2)), size])


def validate(jar, script, root, pilot=False):
    root.mkdir()
    assert sha(script) == "afa079939f3fddd578e18dcfd418ba5f174ce71433917f8c127541f84e04e638"
    simulate(root)
    environment = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONHASHSEED="0")
    direct = [sys.executable, str(script), "--prespecified_regions", "1:750000-1250000",
              "--sumstats_exposure", "x.tsv", "--sumstats_outcome", "y.tsv",
              "--reference_bed", "ref", "--var_explained_grid", ".99",
              "--maf_threshold", ".005", "--out", "direct.tsv"]
    subprocess.run(direct, cwd=root, check=True, env=environment, timeout=120)

    def run(name, expected, **changes):
        opts = dict(exposure="x.tsv", outcome="y.tsv", chromosome="1", center="1000000",
                    script=str(script), python=sys.executable, out=name)
        opts["reference-bed"] = "ref"
        opts.update(changes)
        command = ["java", "-jar", str(jar)]
        if not pilot:
            command += ["mr-link-2", "--no-config", "--no-log"]
        command += ["fit"]
        for key, value in opts.items():
            command.extend(["--" + key, value])
        call = subprocess.run(command, cwd=root, capture_output=True, text=True, env=environment, timeout=150)
        assert call.returncode == expected, (call.returncode, call.stdout[-500:], call.stderr[-1200:])
        dest = root / name
        status = json.loads((dest / "analysis-status.json").read_text())
        assert status["exit_code"] == expected
        if expected:
            tag = "SKIP3" if expected == 3 else "FAIL2"
            assert tag in call.stderr and tag in (dest / "WARNINGS.md").read_text()
            assert not (dest / "results.tsv").exists()
        else:
            assert status["status"] == "completed-with-warnings"
            assert "61 of 64" in call.stderr
        return status

    def rows(path):
        with path.open() as f:
            return list(csv.DictReader(f, delimiter="\t"))

    status = {"original": run("original", 0)}
    direct_row, = rows(root / "direct.tsv")
    fit, = rows(root / "original/results.tsv")
    assert fit.keys() == direct_row.keys()
    assert fit["m_snps_overlap"] == "61" and fit["region"] == "1:750000-1250000"
    assert 0.2 < float(fit["alpha"]) < 0.6
    for key in direct_row:
        if key != "function_time":
            assert fit[key] == direct_row[key], (key, fit[key], direct_row[key])
    audit = rows(root / "original/panel.tsv")
    assert len(audit) == 64 and sum(row["passes_before_ld"] == "true" for row in audit) == 62
    assert audit[0]["missing_calls"] == "1" and audit[1]["maf"] == "0.0"
    assert sum(row["exposure_swapped"] == "true" for row in audit) == 22
    assert sum(row["outcome_swapped"] == "true" for row in audit) == 21

    original = (root / "y.tsv").read_text()
    (root / "bad.tsv").write_text(original.replace("\tA\tG\t", "\tA\tC\t", 1))
    status["mismatch"] = run("mismatch", 2, outcome="bad.tsv")
    assert "BIM allele mismatch" in (root / "mismatch/WARNINGS.md").read_text()
    status["absent"] = run("absent", 3, python=str(root / "missing-python"))
    # Change the reported allele and reverse beta. Inference should be unchanged.
    flipped = rows(root / "y.tsv")
    with (root / "flip.tsv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=flipped[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in flipped:
            row["effect_allele"], row["other_allele"] = row["other_allele"], row["effect_allele"]
            row["beta"] = str(-float(row["beta"]))
            writer.writerow(row)
    status["reoriented"] = run("reoriented", 0, outcome="flip.tsv")
    reverse, = rows(root / "reoriented/results.tsv")
    for key in fit:
        if key != "function_time":
            assert fit[key] == reverse[key], (key, fit[key], reverse[key])
    fields = {k: value for k, value in fit.items() if k != "function_time"}
    return {"scope": "Synthetic autosomal cis sensitivity estimate only, no study subjects",
            "jar_sha256": sha(jar), "upstream_sha256": sha(script), "validation_sha256": sha(Path(__file__)),
            "inputs": {name: sha(root / name) for name in ("ref.bed", "ref.bim", "ref.fam", "x.tsv", "y.tsv")},
            "direct_output_sha256": sha(root / "direct.tsv"),
            "adapter_output_sha256": sha(root / "original/results.tsv"),
            "python": sys.version.split()[0],
            "runtime": {pkg: version(pkg) for pkg in ("numpy", "pandas", "scipy", "duckdb", "bitarray", "pyarrow")},
            "cases": status, "equal_except_time": fields, "reorientation_invariant": True}


if __name__ == "__main__":
    from importlib.metadata import version
    jar, script, root = map(lambda p: Path(p).absolute(), sys.argv[1:4])
    receipt = validate(jar, script, root, "--pilot" in sys.argv[4:])
    (root / "verification.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))
