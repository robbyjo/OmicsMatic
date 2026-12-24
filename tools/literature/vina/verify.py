#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged P006 command with a separate run of the upstream executable."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

from prepare import check

CONTROL = [
    "--receptor", "O75386.pdbqt", "--ligand", "9903.pdbqt",
    "--center_x", "-7.762", "--center_y", "7.738", "--center_z", "-16.0915",
    "--size_x", "24", "--size_y", "24", "--size_z", "24",
    "--cpu", "1", "--seed", "39695235", "--exhaustiveness", "8",
    "--num_modes", "9", "--energy_range", "3", "--out", "poses.pdbqt", "--log", "vina.log",
]


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for b in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def compare(direct, wrapped):
    for name in ("vina.log", "poses.pdbqt"):
        require(sha(direct / name) == sha(wrapped / name), "Different " + name)
    status = json.loads((wrapped / "analysis-status.json").read_text())
    require(status == {"status": "completed-with-warnings", "exit_code": 0}, "Missing successful status")
    warnings = (wrapped / "WARNINGS.md").read_text()
    require("postdates" in warnings and "measured affinity" in warnings, "Missing scope warning")
    with (wrapped / "poses.tsv").open() as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    require(rows[0] == ["mode", "score_kcal_mol", "rmsd_lower_A", "rmsd_upper_A"], "Unexpected summary")
    poses = (direct / "poses.pdbqt").read_text().splitlines()
    scores = [line.split()[3:] for line in poses if line.startswith("REMARK VINA RESULT:")]
    require(1 <= len(scores) <= 9 and len(scores) == poses.count("ENDMDL"), "Invalid model count")
    for i, score in enumerate(scores, 1):
        require(rows[i] == [str(i)] + score, f"Different mode {i}")
    require(len(rows) == len(scores) + 1, "Unexpected summary count")
    return dict(modes=len(scores), atom_records=sum(x.startswith("ATOM  ") for x in poses),
                identical_files={k: sha(direct / k) for k in ("vina.log", "poses.pdbqt")},
                summary_sha256=sha(wrapped / "poses.tsv"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "inputs", "executable", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists() and args.out.parent.is_dir(), "Choose a new report file")
    java, jar, inputs, exe = [p.resolve(strict=True) for p in (args.java, args.jar, args.inputs, args.executable)]
    check("vina", exe.read_bytes())
    with tempfile.TemporaryDirectory(prefix="p006-") as tmp:
        root = Path(tmp)
        fit = root / "fit"
        for name in ("9903.pdbqt", "O75386.pdbqt"):
            data = (inputs / name).read_bytes()
            check(name, data)
            (root / name).write_bytes(data)
        subprocess.run([exe, *CONTROL], cwd=root, check=True, timeout=600)
        subprocess.run([java, "-jar", jar, "vina", "p006", "--executable", exe, "--inputs", inputs,
                        "--out", fit, "--no-config", "--no-log"], cwd=root, check=True, timeout=630)
        result = compare(root, fit)
        result["jar_sha256"] = sha(jar)
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
