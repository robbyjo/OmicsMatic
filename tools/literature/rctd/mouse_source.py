"""Inspect pinned author repositories for the modified mouse atlas RCTD fitting code."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
import zipfile


ATLAS = "MacoskoLab/brain-atlas"
FORK = "JZL/RCTD"
ATLAS_BRANCHES = {
    "main": "c478f73b5dc6e222275c4671e232f9ae1a6abab0",
    "HailParallelized": "606c615df927e9fe846f76e1193fd042b5708ebb",
    "docs": "603fb559f8c298708e220060f1a561a2fb31477d",
    "figures": "fed9a9ee177a9720aa34d06faa7f3eadf0895b94",
    "full-jaccard": "d0152c56dd5b55e9743e91512793bde93d7c88a6",
    "hail-diffexp": "7ca32d587e5c33a41fe86da0df4cf909e1f0227a",
}
FORK_BRANCHES = {"master": "61d57ee94261d18e7dbe0ccf9ce122e5fbe07ae9",
                 "dev": "b51e624fb58b3767c97ffb9bd7c7d89cc465ce85",
                 "workspace": "35eb7594f377185ec8f665c8610b203979fba92d"}
MARKERS = re.compile(r"\bosqp\b|\bRcpp\b|\bridge\b|quadprog|solve\.QP", re.I)


def get(url):
    request = Request(url, headers={"User-Agent": "OmicsMatic-P055-public-sources"})
    with urlopen(request, timeout=60) as res:
        return res.read()


def tree(repo, commit):
    data = json.loads(get(f"https://api.github.com/repos/{repo}/git/trees/{commit}?recursive=1"))
    if data["truncated"]:
        raise ValueError("Incomplete source tree.")
    return {e["path"]: e["sha"] for e in data["tree"] if e["type"] == "blob"}


def blob(repo, commit, name, expected):
    raw = get(f"https://raw.githubusercontent.com/{repo}/{commit}/{name}")
    if hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\x00" + raw).hexdigest() != expected:
        raise ValueError("Git source blob differs: " + name)
    return raw


def inspect():
    atlas = {}
    placeholders = {}
    figure_source = {}
    for label, commit in ATLAS_BRANCHES.items():
        paths = tree(ATLAS, commit)
        atlas[label] = dict(commit=commit, files=len(paths),
                            solver_or_workflow_paths=sorted(p for p in paths if re.search(
                                r"rctd|spacexr|osqp|deconvol|\.wdl$|\.(cpp|cc)$", p, re.I)))
        archive_bytes = get(f"https://codeload.github.com/{ATLAS}/zip/{commit}")
        text_files = 0
        hits = {}
        with zipfile.ZipFile(io.BytesIO(archive_bytes)) as archive:
            for item in archive.infolist():
                if item.is_dir():
                    continue
                name = item.filename.split("/", 1)[1]
                raw = archive.read(item)
                git_id = hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\x00" + raw).hexdigest()
                if paths.get(name) != git_id:
                    raise ValueError("The atlas source archive differs from its Git tree: " + name)
                try:
                    content = raw.decode()
                except UnicodeDecodeError:
                    continue
                text_files += 1
                terms = sorted({m.group().lower() for m in re.finditer(
                    r"\bosqp\b|\bRcpp\b|choose_sigma_c|fitPixels|run\.RCTD|create\.RCTD", content, re.I)})
                if terms:
                    hits[name] = terms
        atlas[label].update(text_files_scanned=text_files, modified_fit_markers=hits)
        if label == "figures":
            name = "figures/main_figures/D13_Cortex.forExport.Rmd"
            raw = blob(ATLAS, commit, name, paths[name])
            lines = raw.decode().splitlines()
            if "MegaMapping_pastThresh = MegaMapping > 0.3" not in lines or not any("RcppAlphahull::ahull" in x for x in lines):
                raise ValueError("Figure 1b source no longer matches the identified operations.")
            figure_source = dict(url=f"https://github.com/{ATLAS}/blob/{commit}/{name}",
                                 sha256=hashlib.sha256(raw).hexdigest(),
                                 first_line_strict_confidence=1 + lines.index("MegaMapping_pastThresh = MegaMapping > 0.3"),
                                 role="Loads the released global RCTD maps, filters confidence >0.3, retains isocortical neurons with more than 50 depth observations and aggregates radial depth by type. RcppAlphahull builds cortical geometry.")
        if label == "main":
            readme = blob(ATLAS, commit, "README.md", paths["README.md"])
            if b"https://github.com/dmcable/spacexr" not in readme:
                raise ValueError("The atlas README's RCTD link changed.")
            atlas[label]["readme_sha256"] = hashlib.sha256(readme).hexdigest()
            for p, file_id in paths.items():
                if p.startswith("figures/") and p.endswith(".R"):
                    raw = blob(ATLAS, commit, p, file_id)
                    if b"Under construction" in raw:
                        placeholders[p] = hashlib.sha256(raw).hexdigest()
    fork, cache = {}, {}
    for label, commit in FORK_BRANCHES.items():
        paths = tree(FORK, commit)
        inspect_paths = {p:s for p,s in paths.items() if p == "DESCRIPTION" or p.startswith(("R/", "src/"))}
        def fetch(item):
            p, git_blob = item
            return git_blob, blob(FORK, commit, p, git_blob)
        pending = [(p, h) for p, h in inspect_paths.items() if h not in cache]
        with ThreadPoolExecutor(6) as pool:
            cache.update(pool.map(fetch, pending))
        matches = {}
        for name, key in inspect_paths.items():
            hits = sorted({m.group().lower() for m in MARKERS.finditer(cache[key].decode(errors="replace"))})
            if hits:
                matches[name] = hits
        desc = cache[inspect_paths["DESCRIPTION"]].decode()
        fork[label] = dict(commit=commit, version=re.search(r"(?m)^Version: (.+)$", desc).group(1),
                           inspected_source_blobs=inspect_paths, solver_terms=matches)
    return dict(paper="P055", doi="10.1038/s41586-023-06818-7",
                paper_reported=dict(solver="OSQP with Rcpp for choose_sigma_c and fitPixels",
                                    ridge_strengths=[.01, .001], high_priority_cell_types=10,
                                    exhaustive_regions=["cerebellum", "striatum"], pair_likelihood_window=30,
                                    confidence_threshold=.3, minimum_local_reference_cells=50,
                                    minimum_total_reference_cells=100, regional_genes=5000,
                                    minimum_bead_umi=150, minimum_regional_gene_umi=20),
                atlas_url="https://github.com/" + ATLAS, atlas_branches=atlas,
                main_figure_placeholders=placeholders, alternate_branch_figure_1b=figure_source, first_author_fork="https://github.com/" + FORK,
                first_author_branches=fork, atlas_readme_software_link="https://github.com/dmcable/spacexr",
                status="Modified fit skipped: the inspected public author branches did not supply the reported OSQP/Rcpp fitting and pair-selection implementation.",
                action="Supply the versioned modified RCTD package or original executable workflow, its matched regional inputs, and the atlas run options to compare fitted results.",
                public_maps="https://docs.braincelldata.org/downloads/")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    if args.receipt.exists():
        parser.error("Choose a new receipt.")
    record = inspect()
    with args.receipt.open("x") as out:
        json.dump(record, out, indent=2)
        out.write("\n")
