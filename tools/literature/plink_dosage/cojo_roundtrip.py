# SPDX-License-Identifier: GPL-3.0-or-later
"""Check synthetic BED → PLINK 2 BGEN → Java BED → Java COJO continuity."""
import json
import math
from pathlib import Path
import runpy
import subprocess


def check_cojo(root: Path, java: Path, jar: Path, plink: Path) -> dict:
    """Run in an empty scratch directory. The shared GCTA verifier imports openpyxl."""
    if any(root.iterdir()):
        raise ValueError("COJO round-trip requires an empty working directory")

    def run(*cmd):
        result = subprocess.run(cmd, cwd=root, capture_output=True, timeout=180)
        if result.returncode:
            raise RuntimeError(f"{cmd[0].name} exited {result.returncode}\n"
                               f"{result.stdout[-800:]!r}\n{result.stderr[-1200:]!r}")

    # Reuse the exact synthetic backward-selection control compared with GCTA
    # 1.94.1 in the COJO verifier. Neither a study panel nor GCTA is run here.
    verifier = runpy.run_path(str(Path(__file__).resolve().parents[1] / "gcta_cojo" / "verify.py"))
    verifier["backward_case"](root)
    rows = verifier["rows"]
    run(plink, "--threads", "1", "--memory", "768", "--bfile", "small",
        "--export", "bgen-1.2", "bits=16", "ref-first", "id-paste=iid", "--out", "export")
    cli = (java, "-jar", jar)
    run(*cli, "plink-tools", "--task", "make-bed", "--bgen", "export.bgen",
        "--sample", "export.sample", "--ref-mode", "ref-first",
        "--genome-build", "GRCh37", "--out", "imported")
    if (root / "small.bed").read_bytes() != (root / "imported/panel.bed").read_bytes():
        raise ValueError("COJO round-trip changed the encoded genotype calls")

    def columns(name, n):
        return [line.split()[:n] for line in (root / name).read_text().splitlines()]

    for ext, count in (("bim", 6), ("fam", 2)):
        if columns("small." + ext, count) != columns("imported/panel." + ext, count):
            raise ValueError(f"COJO round-trip changed {ext} marker order, alleles or identity")

    for panel, dest in (("small", "original"), ("imported/panel", "roundtrip")):
        run(*cli, "gcta-tools", "cojo", "--mode", "select", "--p", ".001",
            "--bfile", panel, "--cojo-file", "small.ma", "--out", dest)
        if json.loads((root / dest / "analysis-status.json").read_text(encoding="utf-8"))["exit_code"] != 0:
            raise ValueError(f"COJO {dest} did not report success")

    tables = {}
    for name in ("joint", "ld", "selection", "excluded", "conditional"):
        original = root / "original" / (name + ".tsv")
        actual = root / "roundtrip" / (name + ".tsv")
        if original.read_bytes() != actual.read_bytes():
            raise ValueError(f"COJO {name} table changed after BGEN conversion")
        tables[name] = rows(actual)
    actions = [row["action"] for row in tables["selection"]]
    if actions != ["LEAD", "ENTER", "ENTER", "REMOVE"] or tables["excluded"]:
        raise ValueError("Unexpected COJO selection steps or exclusions")
    if [row["SNP"] for row in tables["joint"]] != ["s1", "s2"] or len(tables["ld"]) != 2:
        raise ValueError("Expected two selected variants and their LD matrix")
    # The retained variants are orthogonal, so their joint effects are the
    # original marginal effects. Check this independently of table equality.
    effects = [float(row["bJ"]) for row in tables["joint"]]
    if not all(math.isclose(x, y, rel_tol=1e-12) for x, y in zip(effects, (0.077, 0.076))):
        raise ValueError("Unexpected synthetic COJO joint effects")
    return dict(fixture="gcta_cojo.verify.backward_case", synthetic=True,
                samples=8, variants=5, bgen="1.2, 16-bit, ref-first",
                engine="native Java COJO", mode="select", p=0.001,
                bed_identical=True, identical_table_rows={k: len(v) for k, v in tables.items()},
                selection=actions, joint_effects=dict(zip(("s1", "s2"), effects)))
