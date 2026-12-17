"""Verify the Java numerical reports with wg-blimp 0.10.0 and published R031 tables."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import runpy
import subprocess
import tempfile
import urllib.request

RELEASE = "b63eaba2c7dd077a0c4f7cd7c130896f1efb5f9f"
REPO = f"https://raw.githubusercontent.com/MarWoes/wg-blimp/{RELEASE}/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11179423.1/"
SOURCES = {
    "shiny/server.R": "d712a5a61e2ad5cd95def2d652411139a5528ab0ae2769924353a7eb1e6a280e",
    "snakemake_wrapper/scripts/dmrAnnotation.R": "bbe28fa911520dadd1dc1f805ff74e6e66d491fea67803a0a079363583f4eb23",
    "snakemake_wrapper/scripts/dmrCombination.R": "10ae189d3f4d62c5349939ab5bfe51cdcfd77abf456ecd3444581b4d132e7e04",
    "snakemake_wrapper/scripts/methylationMetrics.R": "1a7cc8a3f3e7134384b0d783cea8e9b8c9e91439d094e063b4c8b6af2dda1d85",
    "snakemake_wrapper/scripts/regionAnnotation.R": "48c5e2bd7d2ce43ee9467913a65992a1971c4b4555a326cb4266a4ef2223124b",
    "mmc3.xlsx": "e76435edac44281aa539d4d0ad93a086b038962e4e2db0bf8eb30ee75a20f777",
    "mmc5.xlsx": "447d82315105a8cbbe75c9bc1fbdf0c1a87e585aa6b24692e30776dbf933bd90",
    "mmc10.xlsx": "15d5fb06d8fdbbbdea1c6a7e85b45457ef1edd25722f366b9b53ab2ab5b7cc56",
}


def inputs(source, folder):
    tables, provenance = {}, {}
    for name, digest in SOURCES.items():
        file = name.replace("/", "_")
        sheet = name.endswith(".xlsx")
        url = (PMC if sheet else REPO) + name
        if source:
            payload = (source / file).read_bytes()
        else:
            with urllib.request.urlopen(url, timeout=90) as response:
                payload = response.read()
        if hashlib.sha256(payload).hexdigest() != digest:
            raise ValueError(f"Unexpected SHA-256 for {name}")
        provenance[file] = dict(sha256=digest, url=url)
        if sheet:
            tables[name] = payload
        else:
            (folder / file).write_bytes(payload)
    return tables, provenance


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def numerical(folder, run):
    metrics = run("metrics", folder / "metrics.tsv", "--axes", folder / "axes.tsv")
    missing = 0
    errors = []
    for x, y in zip(read(folder / "expect-metrics.tsv"), read(metrics / "metrics.tsv"), strict=True):
        assert (x["sample"], x["axis"]) == (y["sample"], y["axis"])
        if x["mean"] == "NaN":
            assert y["mean"] == "NaN"
            missing += 1
        else:
            errors.append(abs(float(x["mean"]) - float(y["mean"])))
    assert missing + len(errors) == 12 and missing == 6

    def combined(*flags):
        result = run("combine", folder / "regions.tsv", "--order", folder / "order.tsv",
                     "--coverage", folder / "coverage.tsv", *flags)
        return read(result / "combined.tsv")

    expected = read(folder / "expect-regions.tsv")
    observed = combined()
    for x, y in zip(expected, observed, strict=True):
        assert x["row"] == y["row"] and x["selected"].lower() == y["selected"]
        if x["mean_cov"] == "NA":
            assert y["mean_cov"] == "NA"
        else:
            errors.append(abs(float(x["mean_cov"]) - float(y["mean_cov"])))
    assert len(observed) == 27 and max(errors) < 1e-12
    assert sum(y["selected"] == "true" for y in observed) == 18
    boundary = ["--tools", "metilene", "--min-q"]
    for flags, wanted in [(boundary + [".01"], {1, 9, 11, 18, 20, 21, 25}),
                          (boundary + [".05"], {1, 9, 18, 25}),
                          (boundary + [".05", "--min-length", "8", "--max-length", "8",
                                       "--max-sites", "5", "--max-diff", ".2"], {1})]:
        current = combined(*flags)
        assert [x["row"] for x in current] == [x["row"] for x in expected]
        assert {int(x["row"]) for x in current if x["selected"] == "true"} == wanted
    return dict(metrics=12, nan=missing, combined=len(observed), selected=18,
                boundary_settings=3, max_absolute_error=max(errors))


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions to verify R031")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--source", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    opts = parser.parse_args()
    jar = opts.jar.resolve(strict=True)
    here = Path(__file__).resolve().parent
    study = runpy.run_path(str(here / "study.py"))["study"]
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        code, synthetic, paper = folder / "source", folder / "synthetic", folder / "study"
        for d in (code, synthetic, paper):
            d.mkdir()
        tables, provenance = inputs(opts.source, code)
        subprocess.run([opts.rscript, "--vanilla", here / "reference.R", code, synthetic],
                       cwd=folder, check=True, timeout=120)
        serial = 0

        def run(op, source, *flags):
            nonlocal serial
            serial += 1
            result = folder / f"java{serial}"
            subprocess.run([opts.java, "-jar", jar, "wg-blimp", op, "--input", source, *flags,
                            "--out", result, "--no-log", "--no-config"], cwd=folder, check=True, timeout=120)
            return result

        report = dict(jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),
                      upstream=provenance, release=RELEASE, controls=numerical(synthetic, run),
                      published=study(tables, paper, run),
                      scope="Anonymous statistical reports and synthetic controls. No raw study execution.")
    with opts.out.open("x", encoding="utf8") as out:
        json.dump(report, out, sort_keys=True, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
