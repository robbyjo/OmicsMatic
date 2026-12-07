"""Compare original dRep 2.6.2 and the normal packaged CLI on four public freshwater assemblies."""

import argparse
import csv
import hashlib
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


CASES = {
    "compare-animf": ("compare", "ANImf", "none"), "compare-fastani": ("compare", "fastANI", "none"),
    "dereplicate-animf": ("dereplicate", "ANImf", "supplied"),
    "dereplicate-fastani": ("dereplicate", "fastANI", "supplied"),
    "filter-animf": ("dereplicate", "ANImf", "strict"),
    "noquality-animf": ("dereplicate", "ANImf", "ignore"),
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        return reader.fieldnames, list(reader)


def run(args, log, env):
    with log.open("x") as fd:
        proc = subprocess.run(args, env=env, stdout=fd, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(f"Exit {proc.returncode} from {args[0]}; see {log}")


def run_case(case, args, env, direct):
    op, alg, quality = CASES[case]
    root = (args.direct if direct else args.out) / case
    exe = [args.runtime / "bin/dRep", op, root] if direct else [
        "java", "-jar", args.jar, "drep", op + "-original", "--runtime-dir", args.runtime, "--out", root]
    paths = args.inputs / "genomes.list"
    if direct:
        exe += ["-g", *paths.read_text().splitlines(), "-pa", "0.90", "-sa", "0.95", "-nc", "0.4",
                "--S_algorithm", alg, "-p", "2"]
    else:
        exe += ["--genomes", paths, "--primary-ani", "0.90", "--secondary-ani", "0.95",
                "--minimum-coverage", "0.4", "--algorithm", alg, "--processors", "2"]
    if quality in {"supplied", "strict"}:
        exe += ["--genomeInfo" if direct else "--genome-info", args.inputs / "quality.csv"]
    if quality == "strict":
        exe += ["-comp", "98", "-con", "1"] if direct else ["--completeness", "98", "--contamination", "1"]
    if quality == "ignore":
        exe += ["--ignoreGenomeQuality"] if direct else ["--ignore-genome-quality", "true"]
    run(exe, root.with_suffix(".log"), env)


def compare_tables(source, packaged):
    left = sorted(p.name for p in source.glob("*.csv"))
    assert left == sorted(p.name for p in packaged.glob("*.csv"))
    result = {}
    for name in left:
        cols, a = table(source / name)
        out_cols, b = table(packaged / name)
        assert cols == out_cols and len(a) == len(b), name
        def values(row):
            # The external CLI records the absolute input location in Bdb.
            return tuple(Path(row[c]).name if c == "location" else row[c] for c in cols)
        va, vb = list(map(values, a)), list(map(values, b))
        assert sorted(va) == sorted(vb), name
        result[name] = dict(rows=len(a), fields_per_row=len(cols), all_fields_equal=True, same_row_order=va == vb)
    return result


def compare_case(case, direct, out):
    source, packaged = direct / case, out / case
    data = compare_tables(source / "data_tables", packaged / "data_tables")
    cdb = table(source / "data_tables/Cdb.csv")[1]
    nd = table(source / "data_tables/Ndb.csv")[1]
    proof = dict(data_tables=data,
                 secondary_clusters={r["genome"]: r["secondary_cluster"] for r in cdb},
                 directed_secondary_comparisons=len(nd))
    if "Wdb.csv" in data:
        winners = table(source / "data_tables/Wdb.csv")[1]
        expected = {r["genome"]: sha(source / "dereplicated_genomes" / r["genome"]) for r in winners}
        actual = {p.name: sha(p) for p in (packaged / "dereplicated_genomes").iterdir()}
        assert expected == actual
        proof.update(winners=winners, representative_FASTAs_all_bytes_equal=True)
    proof["figure_files"] = sorted(p.name for p in (source / "figures").glob("*.pdf"))
    assert proof["figure_files"] == sorted(p.name for p in (packaged / "figures").glob("*.pdf"))
    for filename in proof["figure_files"]:
        assert (packaged / "figures" / filename).read_bytes().startswith(b"%PDF")
    return proof


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, required=True, help="Prepared genomes.list and quality.csv")
    p.add_argument("--runtime", type=Path, required=True)
    p.add_argument("--direct", type=Path, required=True, help="Source jobs directory")
    p.add_argument("--run-direct", action="store_true", help="Create and run six source controls")
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True, help="New directory for all packaged runs")
    a = p.parse_args()
    for key in ("inputs", "runtime", "direct", "jar", "out"):
        setattr(a, key, getattr(a, key).resolve())
    a.out.mkdir(mode=0o700)
    env = {**os.environ, "PATH": str(a.runtime / "bin") + os.pathsep + os.environ["PATH"],
           "MPLBACKEND": "Agg", "MPLCONFIGDIR": str(a.out / "mpl"), "PYTHONNOUSERSITE": "1",
           "OPENBLAS_NUM_THREADS": "1"}
    if a.run_direct:
        a.direct.mkdir(mode=0o700)
        with ThreadPoolExecutor(max_workers=3) as workers:
            list(workers.map(lambda name: run_case(name, a, env, True), CASES))
    with ThreadPoolExecutor(max_workers=3) as workers:
        list(workers.map(lambda name: run_case(name, a, env, False), CASES))
    comparisons = {name: compare_case(name, a.direct, a.out) for name in CASES}
    from original_native_compare import compare_native
    native = compare_native(a, env)
    pair = {}
    for mode in ("animf", "fastani"):
        rows = table(a.direct / f"compare-{mode}" / "data_tables/Ndb.csv")[1]
        pair[mode] = [r for r in rows if {r["querry"], r["reference"]} == {"UTEX2973.fna", "PCC7942.fna"}]
        assert len(pair[mode]) == 2
    result = dict(status="PASS", jar_sha256=sha(a.jar), release="2.6.2", direct_versus_packaged=comparisons,
                  native_versus_original=native, published_genomes=dict(
                      comparison="2015 UTEX 2973 publication described 99.8% genomic identity to PCC 7942. "
                                 "The original dRep methods evaluate their own aligned bases or mapped fragments.",
                      doi="10.1038/srep08132", reported_percent=99.8, observed_directional_pairs=pair))
    (a.out / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
