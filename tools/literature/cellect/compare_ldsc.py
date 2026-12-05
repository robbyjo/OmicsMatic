"""Compare all autosomal LDSC outputs with independently run original CELLECT Snakemake."""
import argparse
import ast
import csv
import gzip
import hashlib
import itertools
import json
import zipfile
from pathlib import Path


def sha(file):
    digest = hashlib.sha256()
    with file.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def equal_file(first, second, zipped):
    opener = gzip.open if zipped else open
    lines = 0
    last = b""
    with opener(first, "rb") as f1, opener(second, "rb") as f2:
        for a, b in itertools.zip_longest(iter(lambda:f1.read(2**19), b""), iter(lambda:f2.read(2**19), b"")):
            if a != b:
                raise ValueError("Unequal original and packaged LD score bytes in " + first.name + ". Check columns, labels, and source panels.")
            lines += a.count(b"\n")
            last = a[-1:]
    return lines + int(bool(last) and last != b"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", required=True, type=Path, help="Original CELLECT Snakemake precomputation directory")
    parser.add_argument("--blocks", required=True, type=Path, help="Parent of packaged chr1..chr22 runs")
    parser.add_argument("--dataset", required=True, help="Original Snakemake specificity ID, before '__'")
    parser.add_argument("--direct-results", required=True, type=Path, help="Original .cell_type_results.txt")
    parser.add_argument("--packaged-results", required=True, type=Path, help="Packaged prioritize results/")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--chromosome-jar", required=True, type=Path, help="Package used for the complete per-chromosome run")
    parser.add_argument("--final-chr22", required=True, type=Path, help="Independent fresh final-package chromosome 22 results")
    parser.add_argument("--original-annotation", required=True, type=Path, help="Author-test direct original annotation output")
    parser.add_argument("--final-annotation", required=True, type=Path, help="Fresh final-package original annotation results")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    with zipfile.ZipFile(args.jar) as final, zipfile.ZipFile(args.chromosome_jar) as previous:
        components = [name for name in final.namelist()
                      if name.startswith(("org/jlinalg/cli/CellectCli", "org/jlinalg/cli/CellectRuntime")) and name.endswith(".class")]
        if len(components) < 2 or any(final.read(name) != previous.read(name) for name in components):
            raise ValueError("The packaged chromosome dispatcher or runtime class changed between qualifications.")
        resource = "org/jlinalg/omics/cellect/workflow.py"
        def functions(archive):
            module = ast.parse(archive.read(resource))
            return {node.name: ast.dump(node, include_attributes=False) for node in module.body if isinstance(node, ast.FunctionDef)}
        old, new = functions(previous), functions(final)
        if old.keys() != new.keys():
            raise ValueError("The set of original bridge operations changed.")
        changed = sorted(name for name in old if old[name] != new[name])
        if set(changed) - {"specificity", "validate_labels"}:
            raise ValueError("Original bridge changes extend beyond cell-type label validation: " + str(changed))
        bridge_hashes = [hashlib.sha256(jar.read(resource)).hexdigest() for jar in (previous, final)]
    cases, totals = [], {}
    final_ld_files=0
    suffixes = (".l2.ldscore.gz", ".l2.M", ".l2.M_5_50")
    for chrom in range(1, 23):
        block = args.blocks / ("chr%d" % chrom) / "results"
        metadata = json.loads((block / "run.json").read_bytes())
        labels = metadata["annotations"]
        files, counts = 0, {}
        for label in [None] + labels:
            if label is None:
                direct = args.direct / "control.all_genes_in_dataset" / ("all_genes_in_" + args.dataset)
                our = block / "scores/all_genes_in_dataset"
            else:
                direct = args.direct / args.dataset / "per_annotation" / (args.dataset + "__" + label)
                our = block / "scores" / ("dataset__" + label)
            for tail in suffixes:
                suffix = "." + str(chrom) + tail
                n = equal_file(Path(str(direct) + suffix), Path(str(our) + suffix), tail.endswith(".gz"))
                if chrom == 22:
                    equal_file(Path(str(direct) + suffix), args.final_chr22 / "scores" / (our.name + suffix), tail.endswith(".gz"))
                    final_ld_files += 1
                files += 1
                counts[tail] = counts.get(tail, 0) + n
                totals[tail] = totals.get(tail, 0) + n
        cases.append(dict(chromosome=chrom, annotation_and_control_columns=len(labels)+1,
                          exact_files=files, decompressed_rows_including_headers=counts))
    def read(path, prefix):
        with path.open() as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            expected = ["Name", "Coefficient", "Coefficient_std_error", "Coefficient_P_value"]
            if reader.fieldnames != expected:
                raise ValueError("Missing original LD score regression columns.")
            values = []
            for row in reader:
                if not row["Name"].startswith(prefix + "__"):
                    raise ValueError("Unexpected label in original regression output.")
                values.append([row["Name"][len(prefix)+2:]] + [row[k] for k in expected[1:]])
        return values
    direct = read(args.direct_results, args.dataset)
    packaged = read(args.packaged_results / "original.cell_type_results.txt", "dataset")
    if not direct or direct != packaged:
        raise ValueError("Reported raw regression labels/order or coefficient/SE/P fields differ.")
    canonical = list(csv.reader((args.packaged_results / "prioritization.tsv").open(),delimiter="\t"))
    if canonical[0] != ["annotation", "beta", "beta_se", "pvalue"] or canonical[1:] != packaged:
        raise ValueError("Canonical table lost original fields.")
    author_tables = {}
    for name in ("annotation.tsv.gz", "control.tsv.gz", "variants.tsv.gz"):
        author_tables[name] = equal_file(args.original_annotation / name, args.final_annotation / name, True) - 1
    record = dict(jar_sha256=sha(args.jar), cellect_release="1.3.0", autosomes=22,
                  complete_chromosome_run_jar_sha256=sha(args.chromosome_jar),
                  dispatcher_and_runtime_classes_byte_identical=components,
                  bridge_sha256_chromosome_package_and_final=bridge_hashes, changed_bridge_functions=changed,
                  all_original_ld_score_and_regression_function_bodies_unchanged=True,
                  final_jar_chromosome22_exact_ld_files=final_ld_files,
                  final_jar_complete_author_chr22_annotation_rows=author_tables,
                  exact_ld_files=sum(c["exact_files"] for c in cases), source_ld_text_exact_after_decompression=True,
                  chromosomes=cases, complete_file_line_counts=totals, ordered_regression_labels=len(direct),
                  exact_regression_numeric_fields=3*len(direct), canonical_and_raw_results_preserve_all_original_fields=True)
    with args.out.open("x") as out:
        out.write(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
