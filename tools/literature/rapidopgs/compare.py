"""Compare both assemblies and the R048 PLINK path against original RapidoPGS R code."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile

from panel import panel

ORACLE = Path(__file__).with_name("oracle.R").resolve()
ARCHIVES = {
    "2.3.2": "d630697e2fd17a88993524c8671a06ac7b907596a0c32dc18b2658637fd26605",
    "2.3.0": "2839c5c24140056b0008f6ab1850cd8c3d23a8a8478073e323f30981d22e7a4a",
    "2.2.0": "f794f347cacf8696c5faef751d73a82f6b41e6a18b2e0b98b5480bcb0e93295c",
}
PINS = {
    "paper-RapidoPGS_PLINK.R": "963f525218ef5f24811bfeb2e9d24387fc4e8eb0150deec05cf51f3b4565a23c",
    "shaprs-phenoA_sumstats": "048e6422ec88256f61372af302a04829ac13ea8d5f89f5504b6362b4b70ef118",
    "shaprs-phenoB_sumstats": "96d28b96b86cf8598e10352b92d533c16973ec316961f72cde94d169543d0d23",
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def tsv(path):
    with path.open(encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def delta(a, b, rel=2e-11, atol=2e-14):
    a, b = float(a), float(b)
    assert math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=rel, abs_tol=atol), (a, b)
    return abs(a-b)


def compare(dest, expected):
    errors = {}
    count = 0
    for r, j in zip(tsv(expected), tsv(dest/"posteriors.tsv"), strict=True):
        count += 1
        for k in ("SNPID", "ALT", "ld.block"):
            assert r[k] == j[k], (expected.name, count, k, r[k], j[k])
        for k in ("ppi", "weight", "sdY"):
            if k in r:
                errors[k] = max(errors.get(k, 0), delta(r[k], j[k]))
    assert count
    return dict(rows=count, max_abs_error=errors, excluded=sum(1 for _ in tsv(dest/"exclusions.tsv")))


def verify(args, d, version):
    print("Checking", version, flush=True)
    archive = args.refs/f"RapidoPGS_{version}.tar.gz"
    assert sha(archive) == ARCHIVES[version]
    legacy = version == "2.2.0"
    files = ["R/rapfunc.R"]
    if not legacy:
        files += [f"data/{name}{build}.rda" for name in ("EUR_ld.blocks", "michailidou") for build in ("19", "38")]
    with tarfile.open(archive) as tar:
        for file in files:
            (d/Path(file).name).write_bytes(tar.extractfile("RapidoPGS/"+file).read())
    (d/"wrapper.R").write_bytes((args.refs/"paper-RapidoPGS_PLINK.R").read_bytes())
    codes, cases, maps = {}, {}, {}
    env = dict(os.environ, RAPIDO_VERSION=version, RAPIDO_LIB=str(args.r_lib or ""), LC_ALL="C")

    def run(cmd, code=0):
        p = subprocess.run(cmd, cwd=d, env=env, capture_output=True, timeout=360)
        assert p.returncode == code, (cmd, p.returncode, p.stdout[-500:], p.stderr[-1400:])

    def java(tag, cmd, code=0):
        run([args.java, "-jar", args.jar, "rapidopgs", *cmd, "--out", tag, "--no-config", "--no-log"], code)
        codes[tag] = code
        dest = d/tag
        assert json.loads((dest/"analysis-status.json").read_text())["exit_code"] == code
        if code:
            assert ("SKIP3" if code == 3 else "FAIL2") in (dest/"WARNINGS.md").read_text()
            assert not list(dest.glob("*.tsv")) and not list(dest.glob("*.score"))
        return dest

    def fit(tag, cmd):
        dest = java("fit-"+tag, cmd.split())
        cases[tag] = compare(dest, d/(tag+".expected"))
        return dest

    def score(tag, dest):
        source = (d/tag).read_text().splitlines()
        generated = (dest/"plink.score").read_text().splitlines()
        assert len(source) == len(generated) == 7
        for a, b in zip(source, generated):
            assert a.split()[:2] == b.split()[:2]
            delta(a.split()[2], b.split()[2])
        prefix = "sum-"+tag
        run([args.plink, "--bfile", "panel", "--score", tag, "1", "2", "3", "sum",
             "--threads", "1", "--memory", "96", "--out", prefix])
        run([args.java, "-jar", args.jar, "genotype-score", "--bfile", "panel", "--weights", dest/"weights.tsv",
             "--genome-build", "GRCh37", "--missing", "error", "--out", prefix, "--no-config"])
        lines = (d/(prefix+".profile")).read_text().splitlines()
        assert lines[0].split()[-1] == "SCORESUM"
        expected = {(r[0], r[1]): r[-1] for r in map(str.split, lines[1:])}
        actual = {(r["fid"], r["iid"]): r["score_sum"] for r in tsv(d/prefix/"results.tsv")}
        assert expected.keys() == actual.keys() and len(actual) == 48
        cases[tag].update(samples=len(actual), max_score_error=max(
            delta(expected[k], actual[k], 5.1e-6, 1e-15) for k in actual))

    if legacy:
        run([args.rscript, "--vanilla", ORACLE])
    else:
        panel(args.refs, d)
        for build, size in (("19", 1703), ("38", 1336)):
            base = ["blocks", "--build", "hg"+build, "--archive", archive, "--rscript"]
            dest = java("map"+build, base+[args.rscript])
            assert sum(1 for _ in tsv(dest/"blocks.tsv")) == size
            maps[build] = sha(dest/"blocks.tsv")
        java("noR", base+[d/"absent.exe"], 3)
        java("noData", "single --trait cc --input absent.tsv".split(), 3)
        java("wrongBuild", "single --input absent.tsv --trait cc --blocks map38/blocks.tsv".split(), 2)
        for tag, label, n in [("A", "A", 13302), ("B", "B", 17554),
                              ("combinedA", "A", 30856), ("combinedB", "B", 30856)]:
            name = tag+".score"
            run([args.rscript, "--vanilla", ORACLE, label+".qassoc", str(n), "panel.frq", "./", name])
            dest = fit(name, f"plink --assoc {label}.qassoc --freq panel.frq --n {n} --blocks map19/blocks.tsv")
            score(name, dest)
        fit("edges", "single --input edges.tsv --trait quant --n-column N --blocks map19/blocks.tsv")
        for build, kept in (("19", 100000), ("38", 15)):
            name = "full"+build
            dest = fit(name, f"single --input input{build}.tsv --trait cc --build hg{build} --blocks map{build}/blocks.tsv")
            assert cases[name]["rows"] == kept and cases[name]["excluded"] == 100000-kept
            if build == "19":
                assert not (dest/"weights.tsv").exists() and "REF" in (dest/"WARNINGS.md").read_text()
            else:
                assert "single positions" in (dest/"WARNINGS.md").read_text()

    for name, flags in [
        ("scalar", "quant --n 900"),
        ("column", "quant --n-column N --pi .07 --sd-prior .18 --filter .0001"),
        ("top", "cc --pi .03 --sd-prior .18 --filter 4"),
        ("fixed", "cc --filter .0001 --recalc false"),
    ]:
        fit(name, "single --input direct.tsv --trait "+flags)
    fit("partial", "single --input partial.tsv --trait quant --n-column N")
    if not legacy or (d/"prior.expected").exists():
        dest = java("prior", "prior --input dup.tsv --n-column N --h2 .3 --pi .02".split())
        row, = tsv(dest/"prior.tsv")
        assert row["duplicates"] == "1" and row["unique_variants"] == "8"
        cases["prior"] = dict(max_abs_error={"sd_prior": delta((d/"prior.expected").read_text(), row["sd_prior"])})
    return dict(cases=cases, exit_codes=codes, maps=maps, runtime=(d/"runtime.txt").read_text().splitlines())


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "refs", "plink", "out"):
        parser.add_argument("--"+key, type=lambda s: Path(s).resolve(), required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--r-lib", type=lambda s: Path(s).resolve())
    args = parser.parse_args()
    assert not args.out.exists()
    for name, digest in PINS.items():
        assert sha(args.refs/name) == digest
    results = {}
    for version in ARCHIVES:
        with tempfile.TemporaryDirectory() as folder:
            results[version] = verify(args, Path(folder), version)
    assert results["2.3.0"] == results["2.3.2"]
    report = dict(status="PASS", jar_sha256=sha(args.jar), oracle_sha256=sha(ORACLE),
                  plink_sha256=sha(args.plink), controls=results, archives=ARCHIVES)
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
