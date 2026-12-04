"""Compare the packaged native CLI with the unmodified unweighted functions in two historical corto releases."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import random
import subprocess
import tarfile
import zipfile
from pathlib import Path

RELEASES = {
    "1.2.2": "3d1c7290a20b6026a08bbbe8d3cd9614f1ab34d49e511b0b83d3443dc2b4e678",
    "1.2.4": "634dab513a3f60e64cb62d8cf1a604d521a5685e437b2e355b3b15dba64999e6",
}
TOLERANCE = 1e-12


def sha(path):
    result = hashlib.sha256()
    with path.open("rb") as reader:
        for block in iter(lambda: reader.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as out:
        csv.writer(out, delimiter="\t", lineterminator="\n").writerows(rows)


def rows(path):
    with path.open(encoding="utf-8", newline="") as file:
        return list(csv.reader(file, delimiter="\t"))


def cases():
    genes = ["g3", "g2", "g1", "g4"]
    groups = [["Z-path", "description", "g3", "g3", "g2", "missing"],
              ["A-path", "description", "g1", "g4"]]
    standard = [["Spec-Z", 1, 2, 3, 1], ["Spec-A", 1, 2, 4, 5], ["Spec-99", 0, 2, 5, 3]]
    edge = [["S-Z", "NA", 1, "-Inf", 1], ["S-A", "NaN", "Inf", 0, 5], ["S-X", "NA", 2, 3, 3]]
    for scale in (True, False):
        yield f"ties-duplicates-missing-member-{scale}", genes, standard, groups, scale, 1, True
        yield f"na-nan-infinities-constant-{scale}", genes, edge, groups, scale, 1, True
        yield f"one-sample-{scale}", genes, standard[:1], groups, scale, 1, not scale
        yield f"one-feature-{scale}", ["g3"], [r[:2] for r in standard], groups, scale, 1, False
        yield f"no-survivors-{scale}", genes, standard, groups, scale, 10, False
    yield "zero-samples", genes, [], groups, False, 1, False
    yield "zero-features", [], [["a"], ["b"]], groups, False, 1, False
    yield "signed-zero-duplicate-sample-labels", genes, [["A", "-0.0", "0.0", -1, 3], ["A", 5, 4, 3, 2]], groups, False, 1, True
    mx = float.fromhex("0x1.fffffffffffffp1023")
    tiny = float.fromhex("0x0.0000000000001p-1022")
    extremes = [["G3", mx, -mx, tiny, 1], ["G1", mx / 2, mx, 2 * tiny, 2], ["G2", mx / 4, 1, 3 * tiny, 3]]
    yield "finite-overflow-and-subnormal-expressions", genes, extremes, groups, True, 1, True
    near = random.Random(38472951)
    narrow_genes = [f"g{j}" for j in range(54)]
    narrow_groups = [[f"set-{start}", "d", *narrow_genes[start:start + 11]] for start in (0, 7, 19, 41)]
    base = [near.uniform(-100, 100) for _ in narrow_genes]
    increments = [near.uniform(-0.3, 0.3) for _ in narrow_genes]
    narrow = [[f"n{t}", *[x + t * step for x, step in zip(base, increments)]] for t in range(5)]
    for n in (2, 3, 5):
        yield f"near-tied-across-cohort-scale-{n}", narrow_genes, narrow[:n], narrow_groups, True, 10, True
    duplicated = ["g3", "g3", "g1", "g4"]
    yield "duplicate-matrix-features", duplicated, standard, groups, False, 1, True
    yield "empty-set-explicit-min-zero", genes, standard, groups + [["empty", "d"]], True, 0, True
    yield "singleton-surviving-set", genes, standard, groups[:1], False, 1, True
    yield "all-ranks-missing", genes, [["z"] + ["NA"] * 4, ["a"] + ["NaN"] * 4], groups, True, 1, True
    rng = random.Random(1759321)
    genes = [f"feature-{j:04d}" for j in range(257)]
    samples = [[f"sample-{i:02d}"] + [
        "NA" if (i * 13 + j) % 317 == 0 else
        4 if j % 47 == 0 else rng.randint(-3, 7) if j % 5 == 0 else rng.gauss(0, 3)
        for j in range(len(genes))] for i in range(67)]
    groups = [[f"path-{i:02d}", "d", *rng.sample(genes, i + 9)] for i in range(19)]
    for scale in (True, False):
        yield f"randomized-default-cutoff-nine-vs-ten-{scale}", genes, samples, groups, scale, 10, True


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar", type=Path, required=True)
    ap.add_argument("--archive-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True, help="fresh directory for generated controls and report")
    args = ap.parse_args()
    args.out.mkdir()
    script = Path(__file__).with_name("ssgsea_reference.R")
    report = {"scope": "Unweighted corto::ssgsea and arena with a named gene-set list",
              "java_jar_sha256": sha(args.jar), "rscript": subprocess.check_output(
                  ["Rscript", "--version"], stderr=subprocess.STDOUT, text=True).strip(),
              "r_probe_sha256": sha(script), "verifier_sha256": sha(Path(__file__)),
              "absolute_tolerance": TOLERANCE, "archives": {}, "cases": []}
    report["r_long_double_significand_bits"] = int(subprocess.check_output(
        ["Rscript", "--vanilla", "-e", "cat(.Machine$longdouble.digits)"], text=True))
    assert report["r_long_double_significand_bits"] == 64
    with zipfile.ZipFile(args.jar) as jar:
        names = ["org/jlinalg/cli/SignatureScoreCli.class", "org/jlinalg/cli/CortoSsgseaCli.class",
                 "org/jlinalg/cli/CortoSsgseaCli$Cohort.class", "org/jlinalg/enrichment/CortoSsgsea.class",
                 "org/jlinalg/settest/RSourceColumnSum.class", "org/jlinalg/settest/RLongDoubleSum.class"]
        report["java_class_sha256"] = {n: hashlib.sha256(jar.read(n)).hexdigest() for n in names}
    for version, expected in RELEASES.items():
        path = args.archive_dir / f"corto_{version}.tar.gz"
        assert sha(path) == expected, path
        with tarfile.open(path) as archive:
            source = {name: hashlib.sha256(archive.extractfile(name).read()).hexdigest()
                      for name in ("corto/R/gsea.R", "corto/R/functions.R")}
        report["archives"][version] = {"sha256": expected, "bytes": path.stat().st_size,
                                      "url": f"https://cran.r-project.org/src/contrib/Archive/corto/{path.name}",
                                      "license": "LGPL-3", "source_members_sha256": source}

    total = 0
    maximum = 0.0
    for name, genes, values, groups, scale, minsize, success in cases():
        out = args.out / name
        out.mkdir()
        matrix, gmt = out / "input.tsv", out / "signatures.gmt"
        tsv(matrix, [["sample_id", *genes], *values])
        tsv(gmt, groups)
        with gzip.GzipFile(filename=str(out / "input.tsv.gz"), mode="wb", mtime=0) as file:
            file.write(matrix.read_bytes())
        target = out / "java"
        cmd = ["java", "-jar", str(args.jar), "signature-score", "--method", "corto-ssgsea",
               "--matrix", str(out / "input.tsv.gz"), "--gene-sets", str(gmt), "--out", str(target)]
        if not scale:
            cmd += ["--cohort-scale", "false"]
        if minsize != 10:
            cmd += ["--min-size", str(minsize)]
        run = subprocess.run(cmd, text=True, capture_output=True)
        compared = []
        entry = {"name": name, "samples": len(values), "features": len(genes), "cohort_scale": scale,
                 "minsize": minsize, "java_exit": run.returncode, "references": {}}
        assert run.returncode == (0 if success else 2), (name, run.stderr)
        assert (target / "scores.tsv").exists() == success, name
        if not success:
            assert (target / "WARNINGS.md").is_file(), name
        for release in RELEASES:
            ref = out / (release + ".tsv")
            ref_run = subprocess.run(["Rscript", "--vanilla", str(script), str(args.archive_dir / f"corto_{release}.tar.gz"),
                                      str(matrix), str(gmt), str(scale).upper(), str(minsize), str(ref)],
                                     text=True, capture_output=True)
            assert ref_run.returncode == 0, (name, release, ref_run.stderr)
            state, detail = Path(str(ref) + ".status").read_text().rstrip().split("\t", 1)
            assert (state == "OK") == success, (name, release, detail)
            compare = {"original_status": state}
            if success:
                original, native = rows(ref), rows(target / "scores.tsv")
                assert len(original) == len(native) == 1 + len(values)
                assert original[0] == native[0]
                assert original[0][1:] == [g[0] for g in groups if len(set(g[2:]) & set(genes)) >= minsize]
                assert detail == ("NULL" if scale else "NAMED"), (name, detail)
                compared = []
                nan_count = 0
                for a, b, sample in zip(original[1:], native[1:], values):
                    assert a[0] == b[0] == sample[0] and len(a) == len(b)
                    for expected, observed in zip(a[1:], b[1:]):
                        v, w = float(expected), float(observed)
                        assert math.isnan(v) == math.isnan(w), (name, v, w)
                        if math.isnan(v):
                            nan_count += 1
                        else:
                            delta = abs(v - w)
                            assert math.isfinite(delta) and delta <= TOLERANCE, (name, expected, observed)
                            compared.append(delta)
                compare.update({"original_sample_axis": detail, "finite_scores": len(compared),
                                "matched_nan": nan_count, "max_absolute_difference": max(compared, default=0.0)})
                total += len(compared)
                maximum = max(maximum, max(compared, default=0.0))
            else:
                compare["original_error"] = detail
            entry["references"][release] = compare
        if name == "singleton-surviving-set":
            before = {p.name: sha(p) for p in target.iterdir() if p.is_file()}
            repeat = subprocess.run(cmd, capture_output=True, text=True)
            after = {p.name: sha(p) for p in target.iterdir() if p.is_file()}
            assert repeat.returncode == 2 and "already exists" in repeat.stderr and before == after, repeat.stderr
            entry["repeated_output"] = "exit 2, all existing outputs byte-identical"
        report["cases"].append(entry)
    report.update({"cases_total": len(report["cases"]), "successful_cases": sum(x["java_exit"] == 0 for x in report["cases"]),
                   "finite_score_comparisons_across_both_releases": total, "maximum_absolute_difference": maximum})
    (args.out / "SCORING-CONTROLS.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"{len(report['cases'])} cases; {total} comparisons; maximum absolute difference {maximum:.3g}")


if __name__ == "__main__":
    main()
