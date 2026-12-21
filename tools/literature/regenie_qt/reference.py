"""Rebuild the quantitative controls using pinned Linux REGENIE releases, one thread."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import urllib.request
import zipfile

RELEASES = json.loads(Path(__file__).with_name("releases.json").read_text())
FIXTURES = ["example_3chr." + x for x in ["bed", "bim", "fam"]] + ["phenotype.txt", "covariates.txt"]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def mask_calls(bed_bytes):
    """Mask one call in 13 across 500 diploid samples, shifting by marker."""
    bed = bytearray(bed_bytes)
    for marker in range(500):
        for i in range(marker % 13, 500, 13):
            k, shift = 3 + 125 * marker + i // 4, (i % 4) * 2
            bed[k] = (bed[k] & ~(3 << shift)) | (1 << shift)
    return bytes(bed)


def run_profile(version, profile, fixtures, dest):
    with tempfile.TemporaryDirectory(prefix="regenie-qt-") as folder:
        root = Path(folder).resolve()
        env = dict(os.environ, TMPDIR=str(root), MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        archive = profile["linux"]
        with urllib.request.urlopen(archive["url"], timeout=60) as f:
            data = f.read()
        if len(data) != archive["bytes"] or sha(data) != archive["sha256"]:
            raise ValueError("REGENIE archive changed")
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            exe = z.read(archive["member"])
        if sha(exe) != archive["executable_sha256"]:
            raise ValueError("REGENIE executable changed")
        engine = root / "regenie"
        engine.write_bytes(exe)
        engine.chmod(0o700)
        for name in FIXTURES:
            shutil.copyfile(fixtures / name, root / name)
        (root / "masked.bed").write_bytes(mask_calls((root / "example_3chr.bed").read_bytes()))
        for ext in ("fam", "bim"):
            shutil.copyfile(root / ("example_3chr." + ext), root / ("masked." + ext))
        commands = []
        output = dest / version
        output.mkdir()
        for kind in ("raw", "rint"):
            args = ["--bed", "example_3chr", "--phenoFile", "phenotype.txt", "--phenoColList", "Y1",
                    "--covarFile", "covariates.txt", "--covarColList", "V1,V2,V3", "--bsize", "100",
                    "--threads", "1"]
            if version == "4.1.3":
                args += ["--seed", "17"]
            if kind == "rint":
                args += ["--apply-rint"]

            def invoke(command):
                commands.append(command)
                p = subprocess.run([str(engine)] + command, cwd=root, env=env, timeout=60,
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
                if p.returncode:
                    raise RuntimeError(f"{version} {command}: {p.stdout.decode(errors='replace')[-700:]}")

            invoke(["--step", "1"] + args + ["--cv", "5", "--lowmem", "--lowmem-prefix", "lowmem", "--out", kind])
            pred = kind + "_pred.list"
            row = (root / pred).read_text().split()
            if len(row) != 2 or row[0] != "Y1":
                raise ValueError("Unexpected single trait prediction list")
            shutil.copyfile(root / Path(row[1]).name, output / (kind + ".loco"))
            for case in (["default", "first", "masked"] if kind == "raw" else ["rint"]):
                extra = ["--ref-first"] if case == "first" else []
                test = list(args)
                if case == "masked":
                    test[1] = "masked"
                mac = {"masked": "50", "first": "5"}.get(case, "1")
                invoke(["--step", "2"] + test + ["--pred", pred, "--minMAC", mac]
                       + extra + ["--out", "assoc"])
                (root / "assoc_Y1.regenie").rename(root / (case + ".table"))
                shutil.copyfile(root / (case + ".table"), output / (case + ".regenie"))
        (output / "commands.json").write_text(json.dumps(commands, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fixtures", type=Path)
    args = parser.parse_args()
    fixtures = args.fixtures or Path(__file__).resolve().parents[3] / "src/test/resources/regenie"
    meta = (fixtures / "provenance.json").read_bytes()
    if sha(meta) != "946d7839bdebf28d53e156f07ed339194beefebed9175094675c1f286a5c60aa":
        raise ValueError("Unexpected fixture manifest, use a checkout with original LF bytes")
    pins = json.loads(meta)["files"]
    for name in FIXTURES:
        if sha((fixtures / name).read_bytes()) != pins[name]:
            raise ValueError("Changed example file " + name)
    args.output.mkdir()
    for version, profile in RELEASES.items():
        run_profile(version, profile, fixtures, args.output)


if __name__ == "__main__":
    main()
