"""Exercise packaged EWCE failures and compare optional analysis settings with unmodified EWCE 1.16.0."""
import argparse
import csv
import hashlib
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


DIRECT = """
a <- commandArgs(TRUE)
stopifnot(packageVersion('EWCE') == '1.16.0')
set.seed(1234)
x <- EWCE::bootstrap_enrichment_test(
    sct_data=readRDS(a[1]), hits=readLines(a[2]), bg=readLines(a[3]),
    genelistSpecies='human', sctSpecies='human', output_species='human', annotLevel=1L, reps=25L, no_cores=1L,
    mtc_method=NULL, sort_results=FALSE, standardise_sct_data=FALSE, store_gene_data=FALSE)
# Compare two deserialized objects. data.table allocates a process-local self reference.
direct_file <- tempfile(fileext = ".rds")
saveRDS(x, direct_file)
x <- readRDS(direct_file)
unlink(direct_file)
y <- readRDS(a[4])
stopifnot(identical(names(x), names(y)))
for (field in names(x)) if (!identical(x[[field]], y[[field]])) stop("Original object field differs: ", field)
write.table(x$results, a[5], quote=FALSE, sep='\\t', row.names=FALSE)
"""


def diagnose(o):
    scratch = o.scratch.resolve()
    scratch.mkdir()
    refs = scratch / "input files with spaces"
    refs.mkdir()
    for name, path in (("ctd.rds", o.ctd), ("hits.txt", o.hits), ("background.txt", o.background)):
        (refs / name).symlink_to(path.resolve())
    empty = refs / "empty"
    empty.touch()
    invalid = refs / "invalid.rds"
    invalid.write_text("invalid serialization fixture\n")
    small = refs / "under four genes"
    small.write_text(o.hits.read_text().splitlines()[0] + "\n")
    invalid_hits = refs / "invalid gene rows"
    invalid_hits.write_text("GENE1 GENE2\n")
    source = dict(ctd=refs / "ctd.rds", hits=refs / "hits.txt", background=refs / "background.txt")
    baseline = dict(source, **{"r-library": o.library.resolve(), "rscript": o.rscript, "seed": 1234})
    absent = refs / "absent"

    def check(entry):
        name, expected, fragment, options = entry
        dest = scratch / name
        args = [o.java, "-jar", str(o.jar.resolve()), "ewce", "run"]
        for k, v in dict(baseline, **options, out=dest).items():
            args.extend(["--" + k, str(v)])
        p = subprocess.run(args, capture_output=True, text=True, timeout=900)
        status_path = dest / "analysis-status.json"
        if not status_path.is_file():
            raise ValueError(f"{name}: no terminal status. {p.stderr}")
        status = json.loads(status_path.read_text())
        assert status["exit_code"] == p.returncode == expected, (entry, status, p.stderr)
        assert not (dest / "run.R").exists(), name
        warning = (dest / "WARNINGS.md").read_text()
        assert warning.strip() in p.stderr and fragment in warning, (name, warning, p.stderr)
        record = {"status": status["status"], "exit_code": p.returncode, "warning_fragment": fragment}
        if expected:
            assert status["status"] == ("skipped" if expected == 3 else "failed")
            assert not (dest / "results.tsv").exists() and not (dest / "original").exists()
            record["result_table_published"] = False
        else:
            assert status["status"] == "completed-with-warnings"
            assert (dest / "original/ewce.rds").stat().st_size > 0
            assert "17 hit genes from 22" in warning
        return name, record

    cases = [
        ("missing-ctd", 3, "SKIP3", {"ctd": absent}),
        ("missing-hits", 3, "SKIP3", {"hits": absent}),
        ("missing-background", 3, "SKIP3", {"background": absent}),
        ("missing-rscript", 3, "SKIP3", {"rscript": absent}),
        ("missing-library", 3, "R library", {"r-library": absent}),
        ("empty-file", 2, "Expected nonempty", {"hits": empty}),
        ("bad-method", 2, "Unknown --method", {"method": "unrecognized"}),
        ("bad-adjustment", 2, "Unknown --mtc-method", {"mtc-method": "unrecognized"}),
        ("ambiguous-control", 2, "one CTD cell type", {"controlled-celltype": "A,B"}),
        ("unsupported-control-species", 2, "requires --genes-species human", {"genes-species": "mouse", "gene-size-control": "true"}),
        ("original-invalid-ctd", 2, "Original EWCE exited", {"ctd": invalid}),
        ("original-invalid-genes", 2, "one gene symbol", {"hits": invalid_hits}),
        ("original-invalid-level", 2, "valid annotLevel", {"level": 8}),
        ("original-invalid-control", 2, "invalid celltype name", {"controlled-celltype": "unrepresented"}),
        ("original-too-few-hits", 2, "Original EWCE exited", {"hits": small}),
        ("unadjusted-unsorted", 0, "17 hit genes from 22", {"mtc-method": "null", "sort-results": "false", "reps": 25,
                                                          "standardise-ctd": "false", "store-gene-data": "false"}),
    ]
    with ThreadPoolExecutor(max_workers=3) as pool:
        checked = dict(pool.map(check, cases))
    dest = scratch / "unadjusted-unsorted"
    direct_table = scratch / "direct-results.tsv"
    command = [o.rscript, "--vanilla", "-e", DIRECT, str(source["ctd"]), str(source["hits"]),
               str(source["background"]), str(dest / "original/ewce.rds"), str(direct_table)]
    env = dict(os.environ, R_LIBS_USER=str(o.library.resolve()))
    with (scratch / "direct-comparison.log").open("w") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=env, timeout=900, check=True)
    output = dest / "results.tsv"
    assert direct_table.read_bytes() == output.read_bytes()
    with output.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        assert "q" not in reader.fieldnames
        labels = [r["CellType"] for r in reader]
    assert len(labels) == 6
    checked["unadjusted-unsorted"].update(
        results_sha256=sha(output), cell_types=labels, replicates=25, seed=1234,
        original_table_byte_identical=True, original_fields_identical=["results","hit.cells","gene_data","bootstrap_data"])
    return {"status":"PASS", "jar_sha256":sha(o.jar),"package_version":"1.16.0","cases":checked}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for opt in ("ctd", "hits", "background", "jar", "library", "scratch", "report"):
        p.add_argument("--" + opt, required=True, type=Path)
    p.add_argument("--java", default="java")
    p.add_argument("--rscript", default="Rscript")
    options = p.parse_args()
    options.report.write_text(json.dumps(diagnose(options), indent=2) + "\n")
