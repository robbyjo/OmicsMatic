"""Check the three P094 analysis notebooks and archive the public original source files."""
import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
from face_references import GCS, mirror_original, save

REV = "ea1a5fcc81495d889c3d4252f62d658ce53df0b2"
BASE = f"https://raw.githubusercontent.com/TBouderlique/human_face_development/{REV}/spatial/visium/"
FILES = {
    "A1": ("tangram_V12U07-297_A1_alltissue_W9_eye_periocular.ipynb", "5ac12acd5f4050f1ac9ff2faa9468dd700aaae5c0d72419bba1556d5f7c0134e"),
    "B1": ("tangram_V12U07-297_B1_W11_Sag-Mandible-tongue.ipynb", "bcfb81b16d3a32cf05de36124b24ad13c42d7b8b4285976e5641ce09effc4e61"),
    "D1": ("tangram_V12U07-297_D1_W8_frontal-mandible.ipynb", "4cba2bdfadcccca8e578372f9a1ebfddd4333a33012c8b03a7711d591e94c14b"),
}


def one(matches, label):
    if len(matches) != 1:
        raise ValueError(f"Expected one {label}, observed {len(matches)}")
    return matches[0]


def inspect(root, section, archive):
    name, expected = FILES[section]
    path = root / name
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("Notebook differs from the pinned source: " + name)
    cells = [(c, "".join(c["source"])) for c in json.loads(data)["cells"] if c["cell_type"] == "code"]
    code = "\n".join(s for _, s in cells)
    ref = one(re.findall(r"(?m)^\s*sc_ref\s*=\s*['\"]([^'\"]+)['\"]", code), "single-cell reference")
    mark = one([s for _, s in cells if "sc.tl.rank_genes_groups" in s and "markers_df" in s], "marker selection")
    if ".iloc[0:100, :]" not in mark or 'groupby="cell_types_cleaned"' not in mark:
        raise ValueError("Unexpected marker selection: " + name)
    map_cell, mapping = one([(c, s) for c, s in cells if "ad_map = tg.map_cells_to_space(" in s], "mapping")
    call = one([n for n in ast.walk(ast.parse(mapping)) if isinstance(n, ast.Call) and
                isinstance(n.func, ast.Attribute) and n.func.attr == "map_cells_to_space"], "original mapper")
    options = {k.arg: ast.literal_eval(k.value) for k in call.keywords}
    if options.get("mode") != "clusters" or options.get("cluster_label") != "cell_types_cleaned" or options.get("num_epochs") != 500:
        raise ValueError("Unexpected study mapping options")
    def text(cell):
        return "\n".join("".join(o.get("text", [])) for o in cell.get("outputs", []))
    training = one([c for c, s in cells if "tg.pp_adatas(" in s], "training panel")
    n_genes = int(one(re.findall(r"(\d+) training genes are saved", text(training)), "training-gene census"))
    spots = int(one(re.findall(r"#cells after MT filter:\s*(\d+)", "\n".join(text(c) for c, _ in cells)), "retained spots"))
    projection = one([s for _, s in cells if "tg.project_cell_annotations(" in s], "annotation projection")
    if 'annotation="cell_types_cleaned"' not in projection:
        raise ValueError("Unexpected projected labels")
    row = dict(section=section, notebook=name, source=BASE+name, sha256=expected, reference_basename=ref,
               fitting_options=options, spots_after_mt_filter=spots, training_genes=n_genes, ranked_markers_per_type=100,
               mapping_gene_expression_scores=[float(x) for x in re.findall(r"Score: (\d+\.\d+)", text(map_cell))])
    source = dict(file=name, source=BASE+name, bytes=len(data), sha256=expected, revision=REV)
    if archive:
        source = mirror_original(path, "notebooks/"+name, source, GCS)
    return row, source


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--archive-public-originals", action="store_true")
    args = p.parse_args()
    if args.output.exists():
        p.error("Use a new output path")
    with ThreadPoolExecutor(2) as pool:
        values = list(pool.map(lambda s: inspect(args.directory, s, args.archive_public_originals), FILES))
    save(args.output, dict(paper="P094", doi="10.1038/s41588-026-02748-y", revision=REV,
                           sections=[v[0] for v in values], original_notebooks=[v[1] for v in values]))
