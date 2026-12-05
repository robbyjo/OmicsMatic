"""Check article mentions and the archived author-code anchors for the igraph review."""
import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile

from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs
from paper_role_publication import require

ROOT = Path(__file__).resolve().parents[2]
CODE_RECEIPT = "docs/literature/igraph/AUTHOR-CODE.json"
DATA = "docs/literature/omics-2023-2026"
SRC32 = "https://zenodo.org/api/records/13924126/files/Main_figure_scripts.zip/content"
SRC100 = "https://raw.githubusercontent.com/OMIC-coding/Spatial_multiomics_analysis_MASLD/85767ada483db0d326477b7b3d5d8d355426664b/single_cell_analysis/LAMs_Functional_analysis.ipynb"
ARTICLE_FILE = "Main_figure_scripts/Main_Fig3b-c_pseudobulk_directed_network_plots_regualtors.R"
NOTEBOOK = "single_cell_analysis/LAMs_Functional_analysis.ipynb"
DEFINITIONS = {
    "igraph": ("igraph", r"\bigraph\b", "Construct and analyze graphs"),
    "ggraph": ("ggraph", r"\bggraph\b", "Visualize graphs with node and edge aesthetics"),
    "rann": ("RANN", r"\bRANN\b", "Find nearest neighbors of points in multidimensional space"),
    "tidygraph": ("tidygraph", r"\btidygraph\b", "Represent and manipulate graphs as tidy tables"),
    "influential": ("influential", r"\binfluential\b", "Analyze and visualize networks in R"),
}
STAGES = {
    120: dict(edition="2.1.4", function="igraph::graph", study_input="Mouse PDAC and myocardial-infarction spot coordinates and a stats::dist matrix.", operation="Construct a graph of immediate neighbors on the two-dimensional spot grid.", limit="The article does not specify the exact distance cutoff or tie handling."),
    125: dict(edition="2.1.1", function="cluster_louvain", study_input="A human lung shared-nearest-neighbor graph built by scran with Jaccard weights from PCA.", operation="Run Louvain community detection at multiple resolutions on that supplied graph.", limit="The paper omits the particular resolutions, vertex order and random state. scran supplied the graph."),
    127: dict(edition=None, function="undirected graph construction", study_input="Spatial coordinates, six neighbors from RANN 2.6.2, and Euclidean distances at most 250 units.", operation="Represent spatial contacts as an undirected graph with physical-distance edge weights before first-order neighborhood summaries.", limit="This paragraph names igraph without giving its version. The neighborhood summaries are separately described study calculations."),
}
# The primary key is an article paragraph index or a qualified archived-code locator.
ROLES = {
    ("igraph", "P032"): ("code", None, "Construct directed graphs and export their edge tables",
        "The authors' Figure 3 R script constructs directed graphs with supplied vertices and explicitly calls igraph::as_data_frame to recover the edge table. The Figure 4 script constructs directed graphs with inferred vertices.",
        "The article names the plotting tools. The archived code identifies igraph. The original study version is unspecified. The package comparison uses the released graph tables."),
    ("igraph", "P051"): (120, "2.1.4 and 2.1.1", "Construct spatial neighbor graphs and cluster a supplied shared-neighbor graph",
        "The authors used igraph 2.1.4 to connect immediate spatial grid neighbors, 2.1.1 for Louvain on a scran Jaccard graph from human lung cells, and an unspecified igraph edition to represent distance-weighted spatial neighborhoods.",
        "The three stages have different inputs, versions and parameter evidence. The published human sample alone does not specify the final Jaccard graph, resolutions or random state."),
    ("igraph", "P055"): (90, "1.2.7", "Construct and prune a bipartite mouse brain graph and calculate degree",
        "igraph 1.2.7 represented genes and regional cell types as separate vertex sets. The authors pruned edges with weight below 1.3 and selected core genes with unweighted degree greater than 18.",
        "Weights use one plus the source correlation. Published correlation precision limits exact decisions at the boundary. The released incidence table supports a degree comparison."),
    ("igraph", "P100"): (48, "2.0.3", "Construct a directed graph with expression and importance attributes",
        "After upstream network inference, igraph 2.0.3 constructed the final directed regulator-to-target graph. The authors' notebook provides edge importance and vertex attributes before visualization.",
        "The figure workbook supports checking the supplied edge and vertex data. Rerunning upstream selection or matching layout coordinates requires separate inputs."),
    ("ggraph", "P032"): (38, "2.1.0", "Draw directed gene-network plots",
        "The authors used ggraph 2.1.0 and influential 2.2.7 to visualize connections among differentially expressed genes. Their figure scripts call ggraph and map graph attributes onto the plotted nodes and edges.",
        "Constructing and exporting the graph and rendering the figure are separate operations. ggraph awaits runtime qualification."),
    ("ggraph", "P100"): (48, "2.1.0", "Visualize the attributed regulatory graph",
        "ggraph 2.1.0 drew the final regulatory graph. The notebook requests an igraph Fruchterman–Reingold layout and maps regulatory importance onto edge width.",
        "The published graph tables supply the network. Matching the exact plotted coordinates requires the original layout state. ggraph awaits runtime qualification."),
    ("rann", "P051"): (127, "2.6.2", "Find spatial nearest neighbors for a proximity graph",
        "RANN 2.6.2 supplied six nearest neighbors from the x and y coordinates of each spatial spot. The authors excluded distances over 250 units before constructing an undirected graph with igraph.",
        "The paper specifies the neighbor count and distance ceiling. The distance-weighted igraph and neighborhood summaries occur downstream. RANN awaits runtime qualification."),
    ("tidygraph", "P100"): ("code", None, "Convert the attributed igraph into a tidy graph for plotting",
        "The figure notebook wraps the directed, vertex-attributed igraph in tidygraph::as_tbl_graph before ggraph draws the regulatory network.",
        "The notebook names the function. It gives no tidygraph edition. This conversion awaits runtime qualification."),
    ("influential", "P032"): (38, "2.2.7", "Support the network-visualization workflow",
        "The authors report influential 2.2.7 together with ggraph for visualizing connections. Both archived directed-network figure scripts load influential.",
        "The source establishes use in the visualization workflow. It does not establish a particular influential centrality calculation. The package awaits qualification."),
}
EXCLUSIONS = {
    ("influential", "P014"): "A cited paper title uses the adjective to describe factors affecting composition.",
    ("influential", "P220"): "A cited statistics paper uses the adjective to describe influential observations in regression.",
    ("influential", "P061"): "The ordinary adjective describes the influence of transcription factors.",
    ("influential", "P148"): "The ordinary adjective describes contributors to a subtype.",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def retrieve(url):
    with urlopen(Request(url, headers={"User-Agent": "OmicsMatic literature audit"}), timeout=90) as f:
        return f.read()


def code_anchor(tid, source, start, stop, section, locator, token):
    lines = source.splitlines(keepends=True)
    block = "".join(lines[start - 1:stop])
    require(token in block, "Changed author call: " + tid)
    return dict(section=section, evidence_locator=locator, file_source_sha256=sha(source.encode()),
                line_start=start, line_end=stop, paragraph_index=None, paragraph_sha256=sha(block.encode()),
                matched_text=token, evidence_source_kind="primary-author-code")


def original_code():
    data = retrieve(SRC32)
    require(len(data) == 54404 and sha(data) == "f2c74e65c0f6dc980ac47c0f4ce9ac4ab30c96b8e427754d4191840454038ee3", "P032 archive changed")
    with ZipFile(io.BytesIO(data)) as z:
        script = z.read(ARTICLE_FILE)
    require(sha(script) == "f906378140b0a666c20dbaec0d316ee5f4a520a95e785683ca80c975d0170afe", "P032 script changed")
    cell_data = retrieve(SRC100)
    require(len(cell_data) == 23875686 and sha(cell_data) == "670f215a6aeb20e443177f442328c20da4579a4136011f247e763ac44254be13", "P100 notebook changed")
    cell = "".join(json.loads(cell_data)["cells"][11]["source"])
    require(sha(cell.encode()) == "ac6116854246d04c9da40ed0c5255c1860560a4e4275b63f952aa5c1dd3c4dd0", "P100 notebook cell changed")
    source32 = script.decode("utf-8")
    loc32 = "https://doi.org/10.5281/zenodo.13924126 (Main_figure_scripts.zip, " + ARTICLE_FILE + ")"
    loc100 = "https://github.com/OMIC-coding/Spatial_multiomics_analysis_MASLD/blob/85767ada483db0d326477b7b3d5d8d355426664b/" + NOTEBOOK + " (zero-based cell 11)"
    code = {
        "P032": {t: code_anchor(t, source32, i, j, "Archived Figure 3 directed-network R script", loc32, token)
                 for t, i, j, token in [("igraph", 63, 64, "igraph::as_data_frame"), ("ggraph", 69, 69, "ggraph("),
                                       ("influential", 8, 8, "library(influential)")]},
        "P100": {t: code_anchor(t, cell, i, j, "Archived LAMs functional analysis notebook", loc100, token)
                 for t, i, j, token in [("igraph", 27, 27, "igraph::graph_from_data_frame"),
                                       ("tidygraph", 27, 27, "tidygraph::as_tbl_graph"), ("ggraph", 28, 29, "ggraph::ggraph")]},
    }
    return dict(archives={
        "P032": dict(url=SRC32, doi="10.5281/zenodo.13924126", archive_sha256=sha(data), member=ARTICLE_FILE, member_sha256=sha(script)),
        "P100": dict(url=SRC100, doi="10.5281/zenodo.17192831", commit="85767ada483db0d326477b7b3d5d8d355426664b",
                     notebook_sha256=sha(cell_data), cell_index_zero_based=11, cell_source_sha256=sha(cell.encode()))}, anchors=code)


def census(papers, cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    authors = json.loads((ROOT / CODE_RECEIPT).read_bytes())["anchors"]
    patterns = {tid: re.compile(pattern, re.I) for tid, (_, pattern, _) in DEFINITIONS.items()}
    roles = {tid: {} for tid in patterns}
    full_article = {tid: {} for tid in patterns}
    for p in papers:
        raw = gzip.decompress((cache / (p["pmcid"] + ".xml.gz")).read_bytes())
        require(sha(raw) == p["xml_sha256"], "Changed primary XML: " + p["paper_id"])
        xml = ET.fromstring(raw)
        alltext = " ".join(xml.itertext())
        rows = list(paragraphs(xml))
        pid = p["paper_id"]
        for tid, pat in patterns.items():
            mentions = len(pat.findall(alltext))
            if mentions:
                full_article[tid][pid] = mentions
            named = []
            for row in rows:
                match = pat.search(row["match_text"])
                if match:
                    named.append(dict(paragraph_index=row["paragraph_index"], paragraph_sha256=sha(row["text"].encode()),
                                      section=row["section"], matched_text=match[0], evidence_source_kind="primary-jats"))
            code = authors.get(pid, {}).get(tid)
            key = tid, pid
            references = []
            if mentions:
                for ref in xml.findall(".//ref-list/ref"):
                    text = " ".join("".join(ref.itertext()).split())
                    match = pat.search(text)
                    if match:
                        references.append(dict(xml_id=ref.get("id"), text_sha256=sha(text.encode()), matched_text=match[0]))
            if not named and not code and not references:
                require(not mentions, "Unreviewed mention outside body: " + str(key))
                continue
            row = dict(pmcid=p["pmcid"], doi=p["doi"], xml_sha256=p["xml_sha256"], named_paragraphs=named)
            if references:
                row["cited_references"] = references
            if key in EXCLUSIONS:
                row.update(review_disposition="context-only", scope=EXCLUSIONS[key])
            else:
                require(key in ROLES, "Unreviewed package mention: " + str(key))
                idx, version, role, summary, scope = ROLES[key]
                if code:
                    row["author_code_anchor"] = code
                primary = code if idx == "code" else next(a for a in named if a["paragraph_index"] == idx)
                require(primary is not None, "Missing primary source: " + str(key))
                row.update(primary=primary, primary_paragraph_index=primary["paragraph_index"], review_disposition="direct",
                           role=role, use_summary=summary, scope=scope, version_reported=version)
                if key == ("igraph", "P051"):
                    require([a["paragraph_index"] for a in named] == list(STAGES), "P051 stages differ")
                    row["method_stages"] = [dict(paragraph_index=i, **stage) for i, stage in STAGES.items()]
            roles[tid][pid] = row
    require({(t, p) for t, rs in roles.items() for p in rs} == ROLES.keys() | EXCLUSIONS.keys(), "Membership changed")
    return dict(checked_papers=len(papers), checked_primary_jats="All article text and body paragraph contexts",
                full_document_candidate_occurrences=full_article, author_code_receipt=CODE_RECEIPT, roles=roles)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify-code", action="store_true", required=True)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    b = (json.dumps(original_code(), indent=2, ensure_ascii=False) + "\n").encode()
    path = ROOT / CODE_RECEIPT
    if args.write and not path.exists():
        path.write_bytes(b)
    require(path.read_bytes() == b, "Author-code record differs")
    print("Author archive and notebook sources, exact calls and code anchors verified.")
