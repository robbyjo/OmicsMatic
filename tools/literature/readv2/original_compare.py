"""Reproduce the exact-source and packaged comparison on all measured Srubnaya example genotypes."""
import argparse
import collections
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import urllib.request

ROOT = Path("/tmp/omicsmatic-readv2-original-20261208")
SOURCE = "https://raw.githubusercontent.com/GuntherLab/READv2/73739bef65b3725315417e70ad8edf6aca21f7b3/READ2.py"
SOURCE_SHA = "63e8915a9887b756173547d0655611a796450cc5cef28c17f79daff4ad1e3134"
PYTHON = ROOT / "runtime/venv/bin/python"
PREFIX = ROOT / "reference/Srubnaya.subset_bed"
CASES = {
    "median-genome": ([], []),
    "mean-windows": (["--norm_method", "mean", "--window_size", "10000000", "--window_est"],
                     ["--norm-method", "mean", "--window-size", "10000000", "--window-est"]),
    "max-2pow": (["--norm_method", "max", "--window_size", "50000000", "--2pow"],
                 ["--norm-method", "max", "--window-size", "50000000", "--2pow"]),
    "external": (["--norm_method", "value", "--norm_value", "0.25"],
                 ["--norm-method", "value", "--norm-value", "0.25"]),
}
OUTPUTS = ("Read_Results.tsv", "meansP0_AncientDNA_normalized_READv2", "READ.pdf")


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def run(direct, jar):
    standalone = ROOT / "publisher.py"
    if direct and not standalone.exists():
        with urllib.request.urlopen(SOURCE, timeout=60) as response:
            data = response.read()
        assert hashlib.sha256(data).hexdigest() == SOURCE_SHA
        with standalone.open("xb") as file:
            file.write(data)
    assert sha(standalone) == SOURCE_SHA
    for name, (original, wrapped) in CASES.items():
        base = ROOT / ("direct" if direct else "package")
        base.mkdir(exist_ok=True)
        dest = base / name
        assert not dest.exists()
        env = os.environ.copy()
        env.update(MPLBACKEND="Agg", SOURCE_DATE_EPOCH="946684800", PYTHONDONTWRITEBYTECODE="1")
        if direct:
            dest.mkdir()
            env["MPLCONFIGDIR"] = str(ROOT / "direct-plot-cache")
            for ext in ("bed","bim","fam"):
                (dest / ("panel." + ext)).symlink_to(Path(str(PREFIX) + "." + ext))
            cmd = [str(PYTHON), "-B", str(standalone), "-i", "panel"] + original
        else:
            cmd = ["java", "-jar", str(jar), "readv2", "original", "--bfile", str(PREFIX),
                   "--python", str(PYTHON), "--out", str(dest)] + wrapped
        with (base / (name + ".console")).open("x") as log:
            subprocess.run(cmd, cwd=dest if direct else ROOT, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
        assert all((dest / output).is_file() for output in OUTPUTS)
        print("direct" if direct else "package", name, "complete", flush=True)


def compare(jar):
    cases = {}
    for name, (original, wrapper) in CASES.items():
        direct = ROOT / "direct" / name
        wrapped = ROOT / "package" / name
        files = {}
        for product in OUTPUTS:
            one, two = direct / product, wrapped / product
            assert one.read_bytes() == two.read_bytes()
            files[product] = dict(bytes=one.stat().st_size, sha256=sha(one))
        with (direct / OUTPUTS[0]).open() as f:
            table = list(csv.DictReader(f, delimiter="\t"))
        with (direct / OUTPUTS[1]).open() as f:
            means = list(csv.DictReader(f, delimiter="\t"))
        assert len(table) == len(means) == 91
        assert len(set(r["PairIndividuals"] for r in table)) == 91
        cases[name] = dict(reported_pairs=len(table), classifications=dict(collections.Counter(r["Rel"] for r in table)),
                           original_arguments=original, adapter_arguments=wrapper, products=files,
                           columns=len(table[0]), means_columns=len(means[0]), adapter_status=json.loads((wrapped / "analysis-status.json").read_bytes()))
    info = dict(status="PASS", panel="Srubnaya.subset_bed", individuals=14, loci=1151240,
                source_sha256=SOURCE_SHA, final_jar_sha256=sha(jar), cases=cases,
                pdf_metadata_epoch=946684800, reference_receipt_sha256=sha(ROOT / "ORIGINAL-REFERENCE.json"))
    (ROOT / "ORIGINAL-COMPARISON.json").write_text(json.dumps(info, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["direct","package","compare"])
    parser.add_argument("--jar", type=Path)
    args = parser.parse_args()
    if args.action == "compare":
        compare(args.jar.resolve(strict=True))
    else:
        run(args.action == "direct", args.jar)
