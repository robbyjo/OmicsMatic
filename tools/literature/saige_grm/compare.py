# SPDX-License-Identifier: GPL-3.0-or-later
"""Check native SAIGE GRMs with the pinned synthetic example, independent R and an exhaustive graph."""
from argparse import ArgumentParser
import csv
import hashlib
import json
from pathlib import Path
import struct
import subprocess

ROOT = "nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr"
PINS = {
    ROOT + "_random1000": (
        "8e77bf9618a666e9fc1695f77d2b18f1b6fbd2f9a534a97ed3b2ad0f966e2529",
        "56c90b65138d5f3a607c7f47b526cc18544db2b13363e4f9901efba8300fbc58",
        "8cebe9787f2552fee7e284b825bbbfa95dcfda00f3626f5cdaeb3e049099a59d"),
    ROOT: (
        "9e684fb3e87732b62b1cb05a0c8179897c63c31148c0a3b4c3186620f76c62a5",
        "336cd5322f3c4559151d58f154532c00fd24ef4c8c0b9198edeef2091082a9f9",
        "2fc1a48d02ce910d652db7acfdf1e2bf01de1e1e62bdd40e52da737b8964fbc7"),
}
SUFFIXES = (".bed", ".bim", ".fam")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(p):
    with p.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def save(p, obj):
    p.write_text(json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n",
                 encoding="utf-8", newline="\n")


def panel(source, folder):
    """Take 96 synthetic samples and 6,000 distinct common loci. Add missing-call controls."""
    dest = folder / "panel"
    bed = source.with_suffix(".bed").read_bytes()
    bim = source.with_suffix(".bim").read_bytes().splitlines()
    fam = source.with_suffix(".fam").read_bytes().splitlines()[:96]
    output = bytearray(bed[:3])
    lookup = [sum((2, 0, 1, 0)[(x >> s) & 3] for s in range(0, 8, 2)) for x in range(256)]
    chosen = []
    for j, line in enumerate(bim):
        start = 3 + 250 * j
        block = bytearray(bed[start:start + 24])
        if not 12 <= sum(lookup[x] for x in block) <= 180:
            continue
        if len(chosen) % 17 == 0:
            block[0] = (block[0] & 252) | 1
        if len(chosen) % 83 == 0:
            block[:2] = b"\x55\x55"
        chosen.append(line)
        output.extend(block)
        if len(chosen) == 6000:
            break
    require(len(chosen) == 6000, "Unexpected synthetic source")
    dest.with_suffix(".bed").write_bytes(output)
    dest.with_suffix(".fam").write_bytes(b"\n".join(fam) + b"\n")
    dest.with_suffix(".bim").write_bytes(b"\n".join(chosen) + b"\n")
    return dest


def matrix(path, n):
    with path.open() as f:
        require(f.readline().rstrip() == "%%MatrixMarket matrix coordinate real symmetric", "Matrix format")
        i, j, nnz = map(int, f.readline().split())
        result = {}
        for line in f:
            a, b, x = line.split()
            key = int(a), int(b)
            require(1 <= key[1] <= key[0] <= n and key not in result, "Coordinate outside lower triangle or duplicated")
            result[key] = float(x)
    require(i == j == n and nnz == len(result), "Matrix dimensions")
    return result


def java(args, *command):
    subprocess.run([args.java, "-jar", args.jar, *map(str, command)], cwd=args.out, check=True)


def graph(args, folder, source, ids, coefficients, cutoff):
    """Independent complete-case selection with explicit input-order ties."""
    path = folder / "eligibility.tsv"
    eligible = {x for i, x in enumerate(ids) if i % 7 != 0}
    path.write_text("sample_id\teligible\n" + "".join(
        f"{x}\t{str(x in eligible).lower()}\n" for x in ids), encoding="utf-8")
    observed = [(r["sample_a"], r["sample_b"], float(r["relatedness"])) for r in rows(source / "pairs.tsv")]
    require(observed == [(ids[i - 1], ids[j - 1], x) for (i, j), x in coefficients.items() if i > j],
            "Incomplete graph export")
    adj = {x: set() for x in ids if x in eligible}
    threshold = 2 ** -3.5
    for x, y, weight in observed:
        if x in adj and y in adj and weight > threshold:
            adj[x].add(y)
            adj[y].add(x)
    excluded = set()
    retained = []
    for x in sorted(adj, key=lambda k: len(adj[k])):
        if x not in excluded:
            retained.append(x)
            excluded.update(adj[x])
    dest = folder / "selection"
    java(args, "unrelated-select", "--samples", path, "--pairs", source / "pairs.tsv", "--out", dest,
         "--cutoff", threshold, "--pair-generation-cutoff", cutoff, "--ties", "input-order",
         "--scale", "additive-grm", "--pair-coverage", "complete-above-cutoff")
    require((dest / "retained-visit-order.txt").read_text().splitlines() == retained, "Selection order")
    require({x["sample_id"] for x in rows(dest / "retained-samples.tsv")} == set(retained), "Selection roster")
    return dict(eligible=len(eligible), retained=len(retained), ineligible=len(ids) - len(eligible),
                cutoff=threshold, decisions_sha256=digest(dest / "decisions.tsv"))

def compare(args, name, prefix, k, cutoff):
    folder = args.out / name
    folder.mkdir()
    recipe = folder / "recipe.json"
    save(recipe, dict(version=1, operation="sparse-grm", assembly="synthetic control",
                      genotypes=str(prefix), genotype_coding="diploid-autosomal-plink-bed",
                      parameters=dict(random_markers=k, relatedness_cutoff=cutoff, min_maf=.05,
                                      max_missing=.05, diagonal="observed", seed=1),
                      resources=dict(threads=2, memory_chunk_gib=.1, max_matrix_entries=500500)))
    r = folder / "reference"
    subprocess.run([args.rscript, "--vanilla", Path(__file__).resolve().with_name("reference.R"),
                    prefix, str(k), str(cutoff), "0.05", "0.05", r], cwd=args.out, check=True)
    ids = [s.split()[1] for s in prefix.with_suffix(".fam").read_text().splitlines()]
    n = len(ids)
    bound = struct.unpack("f", struct.pack("f", cutoff))[0]
    matrices = {}
    hashes = {}
    metadata = {}
    for mode in ["sampled", "all"]:
        dest = folder / mode
        java(args, "saige-tools", "--engine", "native", "--pair-screen", mode, "--recipe", recipe, "--out", dest)
        hashes[mode] = {p.name: digest(p) for p in dest.iterdir() if p.suffix in (".mtx", ".txt", ".tsv")}
        require((dest / "sample-ids.txt").read_text().splitlines() == ids, "Changed IDs or order")
        require((dest / "pairs.tsv").exists() == (mode == "all"), "Unsafe pair export")
        meta = json.loads((dest / "native-audit.json").read_text())
        metadata[mode] = {key: meta[key] for key in ["refinement_markers", "sampling_pool", "refined_pairs",
                                                     "random_markers_used", "float_cutoff"]}
        for a, b in zip(rows(dest / "markers.tsv"), rows(r / "markers.tsv"), strict=True):
            for key in ("variant_index", "marker", "passed", "missing"):
                require(a[key] == b[key], f"Unexpected {key} at {b['marker']}")
            require(float(a["frequency"]) == float(b["frequency"]), "Post-imputation frequency")
            require(a["draw"] == (b["draw"] if mode == "sampled" else "0"), "R draw order")
        matrices[mode] = matrix(dest / "grm.mtx", n)
    seen = 0
    errors = dict(all=0., sampled=0.)
    closest = dict(full=1., screen=1.)
    expected = dict(all=0, sampled=0)
    omitted = (n // 2 + 1 if n % 2 == 0 else n, n // 2)
    for record in rows(r / "full.tsv"):
        seen += 1
        i, j = int(record["i"]), int(record["j"])
        key = i, j
        value, screen = float(record["value"]), float(record["screen"])
        if i != j:
            closest["full"] = min(closest["full"], abs(value - bound))
            closest["screen"] = min(closest["screen"], abs(screen - bound))
        for mode, table in matrices.items():
            keep = i == j or (value >= bound and (mode == "all" or (screen >= bound and key != omitted)))
            require(keep == (key in table), f"Unexpected pair at {key} in {mode}")
            if keep:
                expected[mode] += 1
                delta = abs(value - table[key])
                require(delta < 1e-5, f"Unexpected coefficient at {key}")
                errors[mode] = max(errors[mode], delta)
    require(seen == n * (n + 1) // 2, "Incomplete exhaustive reference")
    require(all(expected[m] == len(t) for m, t in matrices.items()), "Entry count mismatch")
    require(all(matrices["all"][key] == v for key, v in matrices["sampled"].items()), "Refinement changed")
    result = dict(samples=n, reference_coordinates=seen, nearest_cutoff_distance=closest,
                  max_abs_difference_R=errors, native_sha256=hashes, settings=metadata,
                  above_cutoff_pairs=expected["all"] - n, sampled_pairs=expected["sampled"] - n,
                  missed_pairs=expected["all"] - expected["sampled"], cutoff=cutoff,
                  panel={s:digest(prefix.with_suffix(s)) for s in SUFFIXES})
    if name == "upstream" and args.original:
        raw = args.original / "grm.mtx"
        roster = args.original / "sample-ids.txt"
        require(roster.read_text().splitlines() == ids, "Original PLINK sample roster")
        original = matrix(raw, n)
        require(original == matrices["sampled"], "Coordinates or coefficients differ from original SAIGE")
        result["original"] = dict(entries=len(original), matrix_sha256=digest(raw), ids_sha256=digest(roster),
                                  max_abs_difference=0.0)
    if name == "lower_cutoff":
        result["selection"] = graph(args, folder, folder / "all", ids, matrices["all"], bound)
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True, help="Pinned SAIGE extdata/input")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--original", type=Path, help="Original 1.5.2 output containing grm.mtx and sample-ids.txt")
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.inputs = args.inputs.resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    args.out = args.out.resolve()
    for name, pins in PINS.items():
        require(tuple(digest((args.inputs / name).with_suffix(ext)) for ext in SUFFIXES) == pins, name)
    args.out.mkdir(parents=True)
    second = panel(args.inputs / ROOT, args.out)
    results = dict(upstream=compare(args, "upstream", args.inputs / (ROOT + "_random1000"), 100, .125),
                   higher_cutoff=compare(args, "higher_cutoff", second, 5000, .125),
                   lower_cutoff=compare(args, "lower_cutoff", second, 5000, .05))
    save(args.out / "checks.json", results)
    for label, result in results.items():
        print(label, result["sampled_pairs"], result["above_cutoff_pairs"], result["max_abs_difference_R"])


if __name__ == "__main__":
    main()
