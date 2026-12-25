# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare weighted gene sets with released scDRS data and the two historical munging functions."""
import argparse
import ast
import contextlib
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import time
from types import SimpleNamespace
from typing import List
import zipfile

import numpy as np
import pandas as pd
import scipy as sp
import scipy.stats
import statsmodels
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from control import compare, traits

PINS = {
    "gene_annotation.zip": "e44d5e89ac35bef428d4ed0b2d709e63bfa07b1a8a92656836dac5ababd60cc4",
    "gs_file.zip": "e63d6b74adf91576f7c363074ac9043e1e3cc657e005125986647f2287b0e251",
    "gwas_data.zip": "22ab19563ea609b034c74861e1b631e5f99b87f89d684901245e813109112887",
    "scdrs-1.0.1.whl": "4e54d7b1f057ba781ddb997e247f822d7ce5f187a74fb0ec7414b157442f6311",
    "scdrs-1.0.2.whl": "a2df81f3ea177f099e9d1b7735a11c7b53243f9a15983f6dc4eb486b0226f752"
}
MAGMA_FIXTURES = {
    "raw-linreg.genes.out.txt": "743f98ddf784276401e4fb60b74a3a318b3eff8d817a8de71d5d36e29a841e42",
    "summary-mean.genes.out.txt": "9f1e600239fbe1a9ed64721b66293038101000c112b814129f45a6ee1e0ce8cf",
    "summary-multi.genes.out.txt": "9af988acfac43d165463b158205e2f900d4c8474bd9c4f3342753106563b7851",
    "summary-top.genes.out.txt": "02bc226e62d92384ec177c15abca67ee23c0f900c321e769dabf9bf5ce527583"
}
Z_MEMBER = "gene_annotation/MAGMA-v108/MAGMA_v108_GENE_10_ZSTAT_for_scDRS.txt"
GS_MEMBER = "gs_file/magma_10kb_top1000_zscore.74_traits.rv1.gs"
AD_MEMBER = "gwas_data/gene_pvals_ad_bellenguez.csv"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def original(inputs, version):
    """Load only the reviewed functions. The original CLI banner is not required."""
    path = inputs / f"scdrs-{version}.whl"
    body = path.read_bytes()
    if hashlib.sha256(body).hexdigest() != PINS[path.name]:
        raise ValueError("Unexpected scDRS wheel")
    with zipfile.ZipFile(io.BytesIO(body)) as z:
        def load(member, function, namespace):
            tree = ast.parse(z.read(member))
            node, = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == function]
            exec(compile(ast.Module([node], type_ignores=[]), member, "exec"), namespace)
            return namespace[function]
        util = SimpleNamespace(**{name: load("scdrs/util.py", name, {"sp": sp, "np": np})
                                  for name in ("zsc2pval", "pval2zsc")})
        env = dict(np=np, pd=pd, time=time, scdrs=SimpleNamespace(util=util),
                   multipletests=multipletests, get_cli_head=lambda: "")
        munge = load(f"scdrs-{version}.data/scripts/scdrs", "munge_gs", env)
        read = load("scdrs/util.py", "load_gs", {"np": np, "pd": pd, "List": List})
        return munge, read


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unpack(inputs, out, archive, member, target):
    with zipfile.ZipFile(inputs / archive) as z:
        (out / target).write_bytes(z.read(member))
    return out / target


def single(path):
    with path.open(encoding="utf8") as f:
        header, row = f.read().splitlines()
    require(header == "TRAIT\tGENESET", str(path))
    label, pairs = row.split("\t")
    results = {}
    for pair in pairs.split(","):
        gene, value = pair.split(":")
        require(gene not in results, pair)
        results[gene] = float(value)
    return label, results


def check_upstream(versions, out, path, expected, kind, size, **kwargs):
    label, java = single(expected)
    for version, (munge, read) in versions.items():
        source = out / (expected.parent.name + "-" + expected.stem + "-" + version + ".gs")
        with contextlib.redirect_stdout(io.StringIO()):
            munge(out_file=str(source), n_max=size, **{kind+"_file": str(path)}, **kwargs)
        original_label, original_scores = single(source)
        require(original_label == label and original_scores == java, f"{version} {expected} upstream selection")
        from_java = read(str(expected), src_species="human", dst_species="human")
        genes, weights = from_java[label]
        require(list(java.items()) == list(zip(genes, weights, strict=True)), f"{version} .gs readback")
    return len(java)


def trajectory(inputs, out, run, versions):
    path = unpack(inputs, out, "gwas_data.zip", AD_MEMBER, "trajectory.csv")
    with path.open(encoding="utf8", newline="") as f:
        rows = [(r["gene"], r["pval"]) for r in csv.DictReader(f)]
    require(len(rows) == len(dict(rows)) == 18871 and "APOE" in dict(rows), "P024 table")
    pvalues = out / "trajectory.tsv"
    with pvalues.open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["GENE", "AD_trajectory"])
        writer.writerows(rows)
    directory = run("trajectory", "pvalue", pvalues, "--sizes", "1000")
    top = directory / "top-1000.gs"
    selected = check_upstream(versions, out, pvalues, top, "pval", 1000)
    ordered = sorted(rows, key=lambda r: float(r[1]))
    require(list(single(top)[1]) == [r[0] for r in ordered[:1000]], "P024 independent P ranking")
    require(ordered[999][1] != ordered[1000][1], "P024 cutoff tie")
    return dict(rows=len(rows), selected=selected, first=ordered[0], last=ordered[999],
                next_gene=ordered[1000], apoe_p=dict(rows)["APOE"],
                role="Independent public trajectory control only. No AD locus exclusion or original gene-set claim.")


def sensitivity(out, run, versions):
    # A controlled MHC boundary and expression panel, separate from the released GWAS.
    scores, positions, expression = [out / s for s in ("z.tsv", "positions.tsv", "expressed.tsv")]
    ids = [f"G{i:04d}" for i in range(2200)]
    z = {gene: (2300-i) / 413 for i, gene in enumerate(ids)}
    positions.write_text("GENE\tCHR\tSTART\tSTOP\n" + "".join(
        f"{g}\t6\t{24999950+i}\t{24999951+i}\n" if i < 75 else f"{g}\t1\t{i}\t{i+10}\n"
        for i, g in enumerate(ids)), encoding="utf8")
    expressed = ids[::3]
    expression.write_text("GENE\n" + "\n".join(expressed) + "\n", encoding="utf8")
    eligible = ids[:49] + ids[75:]
    control = out / "outside.tsv"
    for target, names in [(scores, ids), (control, eligible)]:
        target.write_text("GENE\tMS\n" + "".join(f"{g}\t{z[g]}\n" for g in names), encoding="utf8")
    sizes = [500, 750, 1000, 1250, 1500]
    dest = run("sensitivity", "zscore", scores, "--sizes", ",".join(map(str, sizes)), "--build", "synthetic",
               "--positions", positions, "--exclude-region", "6:25000000-34000000", "--expressed", expression)
    summary = []
    for size in sizes:
        target = dest / f"top-{size}.gs"
        check_upstream(versions, out, control, target, "zscore", size)
        require(list(single(target)[1]) == eligible[:size], f"MS synthetic selection {size}")
        matched = dest / f"top-{size}.expressed.gs"
        for _, read in versions.values():
            a = read(str(target), to_intersect=expressed)
            b = read(str(matched))
            require(a == b, "Expression intersection after ranking")
        summary.append(dict(size=size, expressed=len(single(matched)[1])))
    return dict(genes=len(z), excluded=len(ids)-len(eligible), panels=summary)


def filters(out, run, versions):
    matrix = out / "filter.tsv"
    matrix.write_text("GENE\tTest\n" + "".join(
        f"G{i:03d}\t{(i+1)**3/1000000}\n" for i in range(99)), encoding="utf8")
    result = {}
    for filter_name in ("fdr", "fwer"):
        path = run(filter_name, "pvalue", matrix, "--minimum", "2", "--sizes", "60",
                   "--"+filter_name, "0.05")
        result[filter_name] = check_upstream(versions, out, matrix, path / "top-60.gs", "pval", 60,
                                              n_min=2, **{filter_name: 0.05})
    return result


def fixtures(run):
    root = Path(__file__).resolve().parents[3] / "src/test/resources/magma"
    counts = {}
    for name, expected in MAGMA_FIXTURES.items():
        path = root / name
        require(digest(path) == expected, name)
        lines = path.read_text(encoding="utf8").splitlines()
        columns = lines[0].split()
        raw = [line.split() for line in lines[1:]]
        result = run("frozen-" + name.split(".")[0], "magma", path, "--trait", "Fixture",
                     "--sizes", "201", "--weights", "raw")
        ordered = sorted(((row[columns.index("GENE")], float(row[columns.index("ZSTAT")])) for row in raw),
                         key=lambda pair: -pair[1])
        label, generated = single(result / "top-201.gs")
        require(label == "Fixture" and len(ordered) == 201 and ordered == list(generated.items()), name)
        counts[name] = len(ordered)
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    out, inputs = args.out, args.inputs
    for name, expected in PINS.items():
        require(digest(inputs / name) == expected, f"Restore the pinned {name}")
    out.mkdir(parents=True, exist_ok=False)
    commands = []

    def run(name, fmt, src, *options):
        target = out / name
        command = [args.java, "-Xmx2g", "-jar", args.jar, "magma-tools", "rank", "--format", fmt,
                   "--input", src, "--out", target, "--no-config", "--no-log", *options]
        subprocess.run(command, check=True)
        commands.append(name)
        return target

    versions = {version: original(inputs, version) for version in ("1.0.1", "1.0.2")}
    report = dict(inputs=PINS, checked_versions=list(versions),
                  dependencies=dict(python=sys.version.split()[0], pandas=pd.__version__,
                                    numpy=np.__version__, scipy=sp.__version__, statsmodels=statsmodels.__version__),
                  magma_fixture_pins=MAGMA_FIXTURES)
    report["frozen"] = fixtures(run)
    report["trajectory"] = trajectory(inputs, out, run, versions)
    report["synthetic_region"] = sensitivity(out, run, versions)
    report["synthetic_thresholds"] = filters(out, run, versions)
    matrix = unpack(inputs, out, "gene_annotation.zip", Z_MEMBER, "matrix.tsv")
    reference = unpack(inputs, out, "gs_file.zip", GS_MEMBER, "published.gs")
    traits(reference, out / "traits.tsv")
    release = run("release", "zscore", matrix, "--header", "implicit", "--traits", out / "traits.tsv",
                  "--weights", "scdrs", "--sizes", "1000")
    report["release"] = compare(matrix, reference, release / "top-1000.gs")
    for version, (_, read) in versions.items():
        loaded = read(str(release / "top-1000.gs"))
        require(len(loaded) == 74 and all(len(g) == len(w) == 1000 for g, w in loaded.values()), version)
    report["commands"] = commands
    report["outputs"] = {f.relative_to(out).as_posix(): digest(f) for name in commands
                         for f in sorted((out / name).iterdir()) if f.suffix in (".gs", ".tsv")}
    (out / "comparison.json").write_text(json.dumps(report, allow_nan=False, indent=2) + "\n", encoding="utf8")
    print(f"Matched weights across {report['release']['selected']} released entries. "
          f"Cutoff substitutions: {report['release']['substitutions']}")


if __name__ == "__main__":
    main()
