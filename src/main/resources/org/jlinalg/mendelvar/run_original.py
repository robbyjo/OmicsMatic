import sys
import os
import shutil
import subprocess
from pathlib import Path


def fail(message, code):
    print(("SKIP3. " if code == 3 else "FAIL2. ") + message, file=sys.stderr, flush=True)
    return code


def main():
    assembly, reference, upstream, downstream = sys.argv[1:]
    paths = {name: shutil.which(name) for name in ("giggle", "bgzip", "sort", "cat")}
    missing = [name for name, path in paths.items() if not path]
    if missing:
        return fail("Install " + ", ".join(missing) + " on Linux and add the executable directories to PATH.", 3)
    try:
        import pandas
        import importlib.util
        spec = importlib.util.spec_from_file_location("find_gene_overlaps", Path("find_gene_overlaps.py"))
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
    except ImportError as error:
        return fail(f"Install pandas and its dependencies in the selected Python environment: {error}", 3)

    params = {"assembly": assembly, "gene_overlap_upstream": int(upstream),
              "gene_overlap_downstream": int(downstream)}
    root = Path(reference)
    genome = "gencode.v19" if assembly == "GRCh37" else "gencode.v31"
    refs = (root / "genome" / (genome + ".annotation_filtered_transcript_appris_final.txt"),
            root / "disease/g_d_integrated_basic_desc_added2_hpo_removed.txt",
            root / "ontology/hgnc_complete_set.txt")
    for ref in refs:
        if not ref.is_file():
            return fail(f"Supply the requested MendelVar reference file at {ref}.", 3)

    chromosomes = {"chr" + str(i) for i in range(1, 23)} | {"chrX", "chrY"}
    with Path("query.bed").open("r", encoding="utf-8") as handle:
        count = 0
        for count, line in enumerate(handle, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 4 or fields[0] not in chromosomes:
                return fail(f"Interval {count} must contain chromosome, start, end and ID as four tab-separated fields; use chr1..chr22, chrX or chrY.", 2)
            if not fields[1].isascii() or not fields[1].isdigit() or not fields[2].isascii() or not fields[2].isdigit():
                return fail(f"Interval {count} requires nonnegative integer coordinates.", 2)
            start, end = int(fields[1]), int(fields[2])
            if start > end or end > 2147483647 or not fields[3].strip() or any(ord(c) < 32 for c in fields[3]):
                return fail(f"Interval {count} has invalid bounds or an empty or unsafe ID.", 2)
        if not count:
            return fail("Supply at least one prepared interval on the requested assembly.", 2)
    print("Original MendelVar overlap module; assembly", assembly, "intervals", count,
          "Python", sys.version.split()[0], "pandas", pandas.__version__, flush=True)
    # Upstream uses only fixed relative filenames in its shell-based calls.
    # Paths supplied by the caller are consumed by Python file APIs.
    with open("query.bed.gz", "wb") as target:
        subprocess.run([paths["bgzip"], "-c", "query.bed"], stdout=target, check=True)
    with open("upstream.log", "w", encoding="utf-8") as log:
        module.run_gene_overlaps(params, log, "query.bed", str(root.resolve()) + os.sep)
    result = Path("disease_overlap.txt")
    with result.open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        if "hgnc_id" not in header or not handle.readline():
            return fail("The original module returned an empty or incomplete disease_overlap.txt; inspect original.log and upstream.log.", 2)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as error:  # Upstream uses bare Exception for empty overlaps.
        sys.exit(fail(f"Original overlap execution failed: {error}. Check original.log and upstream.log, the reference format, and the selected assembly.", 2))
