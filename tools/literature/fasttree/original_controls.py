"""Compare the packaged FastTree operation with serial originals on observed primate mtDNA/protein."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

TIPS = ["human", "chimpanzee", "bonobo", "gorilla", "orangutan", "Sumatran", "gibbon"]
MODELS = {"protein": ("jtt", "lg", "wag"), "nucleotide": ("jc", "gtr")}
SOURCE_HASHES = {"protein": "b892bcb304177b12cf8b4acb0d28f50543ff9b34dd7eb8b258f7ae32299d5f8d",
                 "nucleotide": "a61c88fa78bd12cd7ebc3261070948e50b372c7311d5f156cc7479eeb7fd3d2f"}
NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def prepare(source, out):
    out.mkdir()
    for kind, name in (("protein", "mtCDNApri.aa"), ("nucleotide", "mtCDNApri.nuc")):
        path = source / name
        if digest(path) != SOURCE_HASHES[kind]:
            raise ValueError("Restore the exact released " + name)
        lines = iter(line.strip() for line in path.read_text().splitlines() if line.strip())
        count, width = map(int, next(lines).split())
        assert count == len(TIPS) and width == (3331 if kind == "protein" else 9993)
        with (out / (kind + ".fa")).open("x", encoding="ascii", newline="\n") as output:
            for expected in TIPS:
                fields = next(lines).split()
                taxon = fields[0]
                if taxon != expected:
                    raise ValueError("Unexpected taxon order")
                parts = fields[1:]
                n = sum(map(len, parts))
                while n < width:
                    s = next(lines)
                    parts.append(s)
                    n += len(s)
                sequence = "".join(parts)
                if n != width or not re.fullmatch("[ACGT]+" if kind == "nucleotide" else "[A-Z]+", sequence):
                    raise ValueError("Invalid or incomplete original sequence")
                output.write(f">{taxon}\n{sequence}\n")


def tree_summary(path):
    # Restricted to these known, unquoted, single-word labels and fully resolved original trees.
    tree = path.read_text(encoding="ascii").strip()
    names = re.findall(r"(?:\(|,)([A-Za-z]+):", tree)
    supports = [float(v) for v in re.findall(r"\)(" + NUMBER + "):", tree)]
    lengths = [float(v) for v in re.findall(r":(" + NUMBER + r")(?=[,)])", tree)]
    if (not tree.endswith(");") or tree.count("(") != tree.count(")") or Counter(names) != Counter(TIPS)
            or len(lengths) != 2 * len(TIPS) - 3 or len(supports) != len(TIPS) - 3
            or not all(math.isfinite(v) and v >= 0 for v in lengths) or not all(0 <= v <= 1 for v in supports)):
        raise ValueError("Unexpected original tree axes, branch lengths or support values")
    return dict(tips=len(names), branches=len(lengths), support_values=len(supports),
                length_min=min(lengths), length_max=max(lengths), support_min=min(supports),
                support_max=max(supports), tree_sha256=digest(path))


def cases():
    for version in ["2.1.10", "2.1.11"]:
        for kind, models in MODELS.items():
            for model in models:
                for gamma in (False, True):
                    yield version, kind, model, gamma


def name_of(case):
    version, kind, model, gamma = case
    return "-".join((version, kind, model, "gamma20" if gamma else "cat"))


def original(case, inputs, directory, runtime):
    version, kind, model, gamma = case
    flags = (["-nt"] if kind == "nucleotide" else []) + (["-" + model] if model in ("wag", "lg", "gtr") else [])
    if gamma:
        flags.append("-gamma")
    out = directory / name_of(case)
    out.mkdir()
    exe = runtime / version / "bin/FastTree"
    manifest = json.loads((exe.parent.parent / "RUNTIME.json").read_text())
    if digest(exe) != manifest["executable_sha256"] or manifest["version"] != version:
        raise ValueError("Original binary and source-bound runtime manifest differ")
    with (out / "tree.nwk").open("xb") as tree, (out / "original.log").open("xb") as log:
        subprocess.run([exe, *flags, inputs / (kind + ".fa")], stdout=tree, stderr=log, check=True)
    text = (out / "original.log").read_text()
    if f"FastTree Version {version}" not in text or ("Gamma(20) LogLk =" in text) != gamma:
        raise ValueError(f"Original banner or likelihood model was unexpected for {out.name}")
    return dict(original_flags=flags, **tree_summary(out / "tree.nwk"))


def compare(case, args):
    v, kind, model, gamma = case
    name = name_of(case)
    ref = args.originals / name
    target = args.packaged / name
    invocation = ["java", "-jar", str(args.jar), "fasttree", "infer", "--alignment", str(args.inputs / (kind + ".fa")),
                  "--type", kind, "--model", model, "--version", v, "--out", str(target)]
    if gamma:
        invocation.append("--gamma")
    subprocess.run(invocation, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    portable = target / "results/tree.nwk"
    if portable.read_bytes() != (ref / "tree.nwk").read_bytes():
        raise RuntimeError("Packaged original tree bytes differ for " + name)
    logged = (target / "original.log").read_text()
    if f"FastTree Version {v}" not in logged or ("Gamma(20) LogLk =" in logged) != gamma:
        raise RuntimeError("Packaged original likelihood model differs for " + name)
    record = tree_summary(portable)
    return name, dict(**record, complete_tree_identical=True, version=v, model=model, type=kind, gamma20=gamma)


def boundaries(args):
    panels = {"one": ">a\nACGT\n", "same": ">a\nACGT\n>b\nACGT\n",
              "distinct": ">a\nACGT\n>b\nACTT\n", "duplicate": ">a:alt\nACGT\n>a\nACTT\n"}
    results = []
    for name, fasta in panels.items():
        path = args.packaged / ("input-" + name + ".fa")
        path.write_text(fasta, encoding="ascii")
        for ver in ("2.1.10", "2.1.11"):
            exe = args.runtime / ver / "bin/FastTree"
            direct = subprocess.run([exe, "-nt", path], capture_output=True)
            out = args.packaged / ("boundary-" + name + "-" + ver)
            app = subprocess.run(["java", "-jar", args.jar, "fasttree", "infer", "--alignment", path,
                                  "--type", "nucleotide", "--version", ver, "--out", out], capture_output=True)
            tree = out / "results/tree.nwk"
            if name == "duplicate":
                if (direct.returncode != 1 or direct.stdout or b"Non-unique name" not in direct.stderr
                        or app.returncode != 2 or tree.exists()):
                    raise ValueError("Normalized duplicate-tip names did not fail cleanly")
            elif direct.returncode != 0 or app.returncode != 0 or tree.read_bytes() != direct.stdout:
                raise ValueError("Single- or two-taxon source behavior differs: " + str(out))
            results.append(dict(version=ver, case=name, upstream_exit=direct.returncode, packaged_exit=app.returncode,
                                original_newick=direct.stdout.decode().strip() or None, tree_published=tree.is_file()))
    return results


def warnings(args):
    path = args.packaged / "unknown.fa"
    path.write_text(">a\nACG?\n>b\nACTT\n>c\nAGCT\n>d\nGGCG\n", encoding="ascii")
    result = []
    for version in ("2.1.10", "2.1.11"):
        exe = args.runtime / version / "bin/FastTree"
        direct = subprocess.run([exe, "-nt", path], capture_output=True, check=True)
        target = args.packaged / ("warning-" + version)
        subprocess.run(["java", "-jar", args.jar, "fasttree", "infer", "--alignment", path,
                        "--type", "nucleotide", "--version", version, "--out", target],
                       capture_output=True, check=True)
        warning = "Ignored unknown character ? (seen 1 times)"
        if (warning.encode() not in direct.stderr or warning not in (target / "WARNINGS.md").read_text()
                or direct.stdout != (target / "results/tree.nwk").read_bytes()):
            raise ValueError("Source warning or original tree differed for " + version)
        result.append(dict(version=version, upstream_warning=warning, prominent_warning_matched=True,
                           complete_tree_identical=True))
    return result


def negative(args, actual, requested):
    out = args.packaged / f"mismatch-{actual}-{requested}"
    binary = args.runtime / actual / "bin/FastTree"
    run = subprocess.run(["java", "-jar", str(args.jar), "fasttree", "infer", "--alignment", str(args.inputs / "protein.fa"),
        "--executable", str(binary), "--version", requested, "--out", str(out)], capture_output=True, text=True)
    if run.returncode not in (2, 3) or (out / "results/tree.nwk").exists():
        raise ValueError("Different installed edition was accepted or published a tree")
    return dict(requested_version=requested, supplied_version=actual, exit_code=run.returncode, tree_published=False)


def gzip_seed(args):
    uncompressed = (args.inputs / "protein.fa").read_bytes()
    raw = args.packaged / "primates.fa.gz"
    with raw.open("xb") as f, gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as gz:
        gz.write(uncompressed)
    assert gzip.decompress(raw.read_bytes()) == uncompressed
    exe = args.runtime / "2.1.11/bin/FastTree"
    direct = subprocess.run([exe, "-seed", "41"], input=uncompressed, capture_output=True, check=True)
    target = args.packaged / "seed41-gzip"
    subprocess.run(["java", "-jar", args.jar, "fasttree", "infer", "--alignment", raw, "--seed",
                    "41", "--out", target], capture_output=True, check=True)
    meta = json.loads((target / "results/summary.json").read_text())
    manifest = (target / "manifest.yaml").read_text()
    compressed_sha = digest(raw)
    plain_sha = hashlib.sha256(uncompressed).hexdigest()
    if (meta["alignment_sha256"] != plain_sha or meta["seed_override"] != 41 or meta["model"] != "jtt"
            or not re.search(r"^source_alignment_sha256: " + compressed_sha + r"$", manifest, re.MULTILINE)
            or (target / "results/tree.nwk").read_bytes() != direct.stdout):
        raise ValueError("Compressed-source hash, decompressed axis, seed, default model or tree differs")
    return dict(version="2.1.11", seed=41, default_model="jtt", input_gzip_sha256=compressed_sha,
                decompressed_alignment_sha256=plain_sha, both_hashes_match_package=True,
                complete_tree_identical=True, **tree_summary(target / "results/tree.nwk"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    s = p.add_subparsers(dest="phase", required=True)
    prep = s.add_parser("prepare")
    prep.add_argument("public", type=Path)
    prep.add_argument("inputs", type=Path)
    direct = s.add_parser("original")
    direct.add_argument("inputs", type=Path)
    direct.add_argument("originals", type=Path)
    checks = s.add_parser("compare")
    for name in ["inputs", "originals", "jar", "packaged", "receipt"]:
        checks.add_argument(name, type=Path)
    for sp in [direct, checks]:
        sp.add_argument("--runtime", type=Path, default=Path.home() / ".local/opt/omicsmatic/fasttree")
    args = p.parse_args()
    if args.phase == "prepare":
        prepare(args.public, args.inputs)
    elif args.phase == "original":
        args.originals.mkdir()
        with ThreadPoolExecutor(max_workers=2) as pool:
            list(pool.map(lambda case: original(case, args.inputs, args.originals, args.runtime), cases()))
    else:
        args.packaged.mkdir()
        with ThreadPoolExecutor(max_workers=2) as pool:
            runs = dict(pool.map(lambda case: compare(case, args), cases()))
        refusals = [negative(args, v, r) for v, r in (("2.1.10", "2.1.11"), ("2.1.11", "2.1.10"))]
        receipt = dict(jar_sha256=digest(args.jar), primate_taxa=TIPS,
                       aligned_sites={"nucleotide": 9993, "protein": 3331}, runs=runs, wrong_version=refusals,
                       boundary_cases=boundaries(args), ignored_character_controls=warnings(args),
                       gzip_seed_control=gzip_seed(args),
                       complete_tree_matches=len(runs), tip_identities_checked=sum(r["tips"] for r in runs.values()),
                       branch_lengths_checked=sum(r["branches"] for r in runs.values()),
                       support_values_checked=sum(r["support_values"] for r in runs.values()))
        with args.receipt.open("x", encoding="utf-8") as out:
            json.dump(receipt, out, indent=2)
            out.write("\n")


if __name__ == "__main__":
    main()
