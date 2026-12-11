"""Verify the article role, author scripts and pinned upstream NS-Forest implementation."""
import argparse
import ast
import gzip
import hashlib
import json
import sys
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs

ARCHIVE = ROOT / "docs/literature/gsea-catalog-sources/P096-author-code.zip"
RESOURCES = ROOT / "src/main/resources/org/jlinalg/nsforest"
METHOD = "a10b1a51d23100f7d304a90f9efd252979be9a67742f3cbafec145acd5f24824"
RESULT = "8fbd2b2918cf498c31936b6d51e6a5d282483ca80198fa9eb2b7d785b7ac7122"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def functions(blob):
    return {n.name: n for n in ast.parse(blob).body if isinstance(n, ast.FunctionDef)}


def audit(xml):
    packed = xml.read_bytes()
    raw = gzip.decompress(packed) if packed.startswith(b"\x1f\x8b") else packed
    paper, = (p for p in json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
              if p["paper_id"] == "P096")
    assert paper["doi"] == "10.1038/s41588-024-01990-6" and paper["xml_sha256"] == digest(raw)
    rows = paragraphs(ElementTree.fromstring(raw))
    primary, results = rows[42], rows[12]
    assert primary["paragraph_index"] == 43 and digest(primary["text"].encode()) == METHOD
    assert results["paragraph_index"] == 13 and digest(results["text"].encode()) == RESULT
    assert all(t in primary["text"] for t in ("v.2.0", "4,865", "30,000", "0.5", "script 16"))
    with ZipFile(ARCHIVE) as archive:
        scripts = {name: archive.read("scripts/" + name) for name in ("Script_14.R", "Script_15.py", "Script_16.R")}
        record = json.loads(archive.read("record.json"))
    assert record["doi"] == "10.5281/zenodo.13321265"
    author = scripts["Script_15.py"]
    upstream = (RESOURCES / "nsforest_upstream.py").read_bytes()
    assert (RESOURCES / "Script_15.py").read_bytes() == author
    authored, released = functions(author), functions(upstream)
    assert len(authored) == 5 and authored.keys() == released.keys()
    for name, node in authored.items():
        assert [ast.dump(b) for b in node.body] == [ast.dump(b) for b in released[name].body], name
    ns = authored["NSForest"]
    defaults = dict(zip([n.arg for n in ns.args.args][-len(ns.args.defaults):],
                        (ast.literal_eval(v) for v in ns.args.defaults)))
    assert defaults["n_trees"] == 30000 and defaults["n_top_genes"] == 15 and defaults["n_genes_eval"] == 6
    assert defaults["n_binary_genes"] == 10 and defaults["beta"] == 0.5
    prep = scripts["Script_14.R"].decode()
    assert all(t in prep for t in ("Biological_replicate", "min(table(", "downsample = min", "4671",
                                   'assay_X = "RNA"', 'slot_X = "data"'))
    return {
        "paper_id": "P096", "doi": paper["doi"], "article_url": paper["fulltext_url"],
        "xml_url": paper["xml_url"], "xml_sha256": digest(raw),
        "methods": {"index": 43, "section": primary["section"], "sha256": METHOD},
        "results": {"index": 13, "section": results["section"], "sha256": RESULT},
        "study_role": "Identify combinations of markers for annotated temporal cortex cell types in pediatric and adult nuclei separately. The authors subsequently used these markers as integration anchors in a separate Seurat experiment.",
        "reported_version": "2.0", "reported_nuclei_per_sample": 4865,
        "code_doi": record["doi"], "code_license": "CC BY 4.0", "code_archive_sha256": digest(ARCHIVE.read_bytes()),
        "script_sha256": {n: digest(v) for n,v in scripts.items()},
        "upstream_revision": "f0b7bb8cdde3b1f6c5822ba594a7c78e0a4d5c76",
        "upstream_module_sha256": digest(upstream), "identical_function_bodies": sorted(authored),
        "study_function_defaults": defaults, "preprocessing_comment_nuclei_per_sample": 4671,
        "input_assay": "RNA", "input_slot": "data", "sampling_stratum": "Biological_replicate",
        "final_invocation_present": any(isinstance(n,ast.Expr) and isinstance(n.value,ast.Call)
            and isinstance(n.value.func,ast.Name) and n.value.func.id == "NSForest" for n in ast.parse(author).body),
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xml", required=True, type=Path, help="Original Europe PMC article XML or its gzip copy")
    ap.add_argument("--output", required=True, type=Path)
    opts = ap.parse_args()
    report = audit(opts.xml)
    assert not report["final_invocation_present"]
    content = (json.dumps(report, indent=2, ensure_ascii=False) + "\n").encode()
    if opts.output.exists() and opts.output.read_bytes() != content:
        ap.error("Use a new location for a changed source audit")
    opts.output.parent.mkdir(parents=True, exist_ok=True)
    opts.output.write_bytes(content)
