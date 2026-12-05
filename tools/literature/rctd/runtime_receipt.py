"""Record the pinned original package and verify both complete vignette runs."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

PIN = "9f5dc33c8060f946c6072a138b70e189636e1435"
LATER = "6be49015228d19aa293c92d615beabe90be56a97"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def git(repo, *args):
    return subprocess.check_output(["git", *args], cwd=repo, text=True).strip()


def check_run(work, mode, archive):
    directory = work / "controls" / mode
    data = json.loads((directory / "comparison.json").read_bytes())
    if data["version"] != "2.2.1" or data["mode"] != mode or data["seed"] != 117 or data["max_cores"] != 1:
        raise ValueError("Vignette used a different mode, package or configuration")
    names = ["reference_counts", "reference_metadata", "spatial_counts", "coordinates"]
    if dict(zip(names, (r["sha256"] for r in archive["objects"]))) != data["input_sha256"]:
        raise ValueError("The analytical inputs differ from the retained original example")
    files = {"weights.tsv"} if mode == "full" else {"weights.tsv", "two-type-weights.tsv", "classifications.tsv"}
    if set(data["output_sha256"]) != files or not all(sha(directory / n) == data["output_sha256"][n] for n in files):
        raise ValueError("The recorded results differ from the original fit")
    return data


def report(work, runtime, author_audit):
    repo, wrapper = work / "upstream", runtime / "bin/Rscript"
    if git(repo, "rev-parse", "HEAD") != PIN:
        raise ValueError("Unexpected RCTD source checkout")
    if git(repo, "rev-list", "-n", "1", "--before=2026-05-18T00:00:00Z", "origin/master") != PIN:
        raise ValueError("Latest pre-archive upstream revision changed")
    changed = git(repo, "diff", "--name-only", PIN, LATER, "--", "R", "src", "inst", "DESCRIPTION", "NAMESPACE").splitlines()
    if changed != ["R/CSIDE.R", "R/CSIDE_class.R", "R/CSIDE_plots.R", "R/RCTDreplicates.R"]:
        raise ValueError("Unexpected changes to the later original release")
    probe = """
suppressPackageStartupMessages(library(spacexr))
pkgs <- sort(loadedNamespaces())
cat(jsonlite::toJSON(list(R=R.version.string, platform=R.version$platform, version=as.character(packageVersion('spacexr')),
    location=find.package('spacexr'), libraries=.libPaths(),
    namespaces=as.list(setNames(vapply(pkgs, function(x) as.character(packageVersion(x)), ''), pkgs))),
    auto_unbox=TRUE))
"""
    installed = json.loads(subprocess.check_output([str(wrapper), "--vanilla", "-e", probe], text=True))
    if installed["version"] != "2.2.1" or Path(installed["location"]) != runtime / "library/spacexr":
        raise ValueError("Private standard package does not load")
    archive = json.loads((work / "VIGNETTE-REFERENCE-GCS.json").read_bytes())
    modes = {name: check_run(work, name, archive) for name in ["full", "doublet"]}
    keys = ["input_sha256", "reference_cells", "reference_genes", "input_spots", "input_genes", "cell_types", "fitted_spots"]
    if any(modes["full"][key] != modes["doublet"][key] for key in keys):
        raise ValueError("The two modes used different example populations")
    example = repo / "inst/extdata/Reference/Vignette"
    with (example / "dge.csv").open() as stream:
        rows = csv.reader(stream)
        cells = next(rows)[1:]
        sums = [0] * len(cells)
        for row in rows:
            sums = [a + int(b) for a, b in zip(sums, row[1:])]
    with (example / "meta_data.csv").open() as stream:
        totals = {r["barcode"]: int(r["nUMI"]) for r in csv.DictReader(stream)}
    if set(totals) != set(cells) or len(cells) != modes["full"]["reference_cells"]:
        raise ValueError("The original reference population changed")
    differences = [totals[k] - n for k, n in zip(cells, sums)]
    message = "Reference: nUMI does not match colSums of counts."
    if not all(message in (work / (mode + ".log")).read_text() for mode in modes):
        raise ValueError("Upstream reference-total diagnostic changed")
    warnings = dict(upstream_reference_warning=message, affected_cells=sum(n != 0 for n in differences),
                    supplied_minus_matrix_total_range=[min(differences), max(differences)],
                    handling="Both modes kept the original supplied reference nUMIs as directed by the vignette.")
    authors = json.loads(author_audit.read_bytes())
    notebooks = authors["notebooks"]
    if len(notebooks) != 4 or authors["lockfiles"] or any(v["installation_pin_lines"] for v in notebooks.values()):
        raise ValueError("The deposited author code changed its package version evidence")
    if sum(v["run_RCTD_function_references"] for v in notebooks.values()) != 18:
        raise ValueError("The checked notebooks changed their RCTD calls")
    return dict(
        scope="Direct tests of the standard upstream full and doublet modes on the complete public mouse cerebellum vignette.",
        paper="P117 reports spacexr 2.2.1. Its archived code identifies the package and does not specify its Git revision.",
        pin_selection="Last upstream commit before deposit of the authors' May 2026 code archive. Reconstructed runtime revision.",
        repository="https://github.com/dmcable/spacexr", commit=PIN, source_commit_date=git(repo,"show","-s","--format=%cI",PIN),
        description_sha256=sha(repo / "DESCRIPTION"), license="GPL-3", later_comparison_commit=LATER,
        changed_package_sources_in_later_revision=changed, original_extdata_tree=git(repo,"rev-parse",PIN+":inst/extdata"),
        author_code=authors, runtime=installed,
        wrapper=str(wrapper), wrapper_sha256=sha(wrapper), control_script_sha256=sha(work / "check_runtime.R"),
        original_vignette_sha256=sha(repo / "vignettes/spatial-transcriptomics.Rmd"),
        build_source_archives={p.name:sha(p) for p in sorted((work / "downloads").glob("*.tar.gz"))},
        reference_generations="VIGNETTE-REFERENCE-GCS.json", reference_receipt_sha256=sha(work / "VIGNETTE-REFERENCE-GCS.json"),
        original_runs=modes, warnings=warnings, scope_limit="P055 used a modified solver. Paper-specific data comparisons are recorded independently.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "runtime", "author-audit", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    data = report(args.work.resolve(), args.runtime.resolve(), args.author_audit.resolve())
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, indent=2)
        stream.write("\n")
