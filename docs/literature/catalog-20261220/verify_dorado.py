# SPDX-License-Identifier: GPL-3.0-or-later
"""Check an independently run Dorado 0.7.2 aligned SUP 6mA BAM against the packaged command.

Run with Python 3.11 or newer, without -O. Pass a single prepared POD5, the
actual reference FASTA, and the two unpacked model directories under --models.
The original should use the study's sup,6mA selector and the same device and
batch size as the verifier (CPU, 1). No external network access is needed.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ORACLE = Path(__file__).with_name("dorado_oracle.py")
spec = importlib.util.spec_from_file_location("dorado_oracle", ORACLE)
oracle = importlib.util.module_from_spec(spec)
spec.loader.exec_module(oracle)
BASE = "dna_r10.4.1_e8.2_400bps_sup@v5.0.0"
MOD = BASE + "_6mA@v1"
FIELDS = "records primary mapped_primary primary_bases adenines calls ml_sum".split()


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def model_digest(path):
    h = hashlib.sha256()
    for p in sorted(path.iterdir(), key=lambda f: f.name):
        if p.is_symlink() or not p.is_file():
            raise ValueError("Expected unmodified flat model directories.")
        h.update((sha(p) + "  " + p.name + "\n").encode())
    return h.hexdigest()


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for option in ("jar", "input", "fasta", "models", "executable", "original", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a fresh report path.")
    java = shutil.which(args.java)
    if not java:
        raise SystemExit("Supply Java 17 or newer.")
    paths = {k: getattr(args, k).resolve(strict=True) for k in ("input", "fasta", "models", "executable")}
    checked = {k: paths[k] for k in ("input", "fasta", "executable")}
    checked.update(jar=args.jar.resolve(strict=True), original=args.original.resolve(strict=True),
                   java=Path(java).resolve(), verifier=Path(__file__), oracle=ORACLE)

    def hashes():
        state = {k + "_sha256": sha(p) for k, p in checked.items()}
        state["models_sha256"] = {name: model_digest(paths["models"] / name) for name in (BASE, MOD)}
        return state

    before = hashes()
    expected = oracle.inspect(checked["original"])
    assert expected["primary"] and expected["mapped_primary"] and expected["calls"], "Use a mapped 6mA control."
    cases = {}
    with tempfile.TemporaryDirectory(prefix="p110-") as name:
        root = Path(name)

        def invoke(case, code, **changes):
            dest = root / case
            command = [checked["java"], "-jar", checked["jar"], "dorado", "6ma"]
            for key, value in (paths | changes).items():
                command.extend(["--" + key, value])
            command.extend(["--out", dest, "--no-log", "--no-config", "--timeout-seconds", "2100"])
            run = subprocess.run(command, cwd=root, env={**os.environ, "TMPDIR": str(root)},
                                 capture_output=True, timeout=2310)
            assert run.returncode == code, (case, run.returncode, "expected", code)
            state = json.loads((dest / "analysis-status.json").read_bytes())
            status = {0: "completed", 2: "failed", 3: "skipped"}[code]
            assert state["status"] == status and state["exit_code"] == code
            assert not (dest / "work").exists()
            alerts = (dest / "WARNINGS.md").read_text(encoding="utf8")
            if code:
                marker = "FAIL2" if code == 2 else "SKIP3"
                assert marker in alerts and marker.encode() in run.stderr
                assert not list(dest.rglob("*.bam")) and not (dest / "summary.tsv").exists()
            else:
                assert "Modkit" in alerts and "SUP" in alerts
            cases[case] = state
            return dest

        absent = root / "missing"
        for key in paths:
            invoke("missing_" + key, 3, **{key: absent})
        invoke("wrong_executable", 2, executable=checked["java"])
        invoke("invalid_device", 2, device="bad")
        for name in (BASE, MOD):
            model = root / "invalid" / name
            model.mkdir(parents=True)
            (model / "config.toml").write_text("placeholder\n")
        invoke("invalid_models", 2, models=root / "invalid")
        damaged = root / "damaged.pod5"
        damaged.write_bytes(b"damaged input")
        invoke("damaged_pod5", 2, input=damaged)
        bad_ref = root / "invalid.fa"
        bad_ref.write_bytes(b">A\nAC\n>A\nC\n")
        invoke("invalid_reference", 2, fasta=bad_ref)
        dest = invoke("basecall", 0)
        actual = oracle.inspect(dest / "calls.bam")
        with (dest / "summary.tsv").open(encoding="utf8", newline="") as f:
            stats, = csv.DictReader(f, delimiter="\t")
        assert list(stats) == FIELDS
        summary = {k: int(value) for k, value in stats.items()}
        cases["basecall"]["summary"] = summary
        differences = [key for key in expected if actual.get(key) != expected[key]]
        differences += ["summary." + key for key in FIELDS if summary[key] != actual[key]]
    assert hashes() == before, "An input changed during validation."
    report = dict(status="mismatch" if differences else "verified", cases=cases,
                  direct=expected, packaged=actual, differences=differences, **before)
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")
    if differences:
        raise SystemExit("Dorado outputs differed. See the report before using these results.")


if __name__ == "__main__":
    main()
