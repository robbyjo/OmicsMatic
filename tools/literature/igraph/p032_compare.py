"""Compare the published P032 directed graph inputs to igraph and the packaged Java command."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import posixpath
import re
import subprocess
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET
from zipfile import ZipFile

from p032_sources import BOOKS

DOI = "10.1038/s41586-024-08314-y"
FIG3 = "41586_2024_8314_MOESM5_ESM.xlsx"
FIG4 = "41586_2024_8314_MOESM6_ESM.xlsx"
VERTICES = "Main_3b-3c_PB_Teff_node"
EDGES3 = "Main_3b-3c_PB_Teff_edges"
EDGES4 = "Main_fig4d_bulk_RNA_edges"
ANOMALY = {"header_cell": "D1", "cached_error": "#NAME?", "original_excel_formula": "-LOG10(padj)"}


def table(path, sheet):
    if (path.stat().st_size, hashlib.sha256(path.read_bytes()).hexdigest()) != BOOKS[path.name]:
        raise ValueError("The public workbook has changed: " + path.name)
    with ZipFile(path) as z:
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        meta, = [s for s in wb.findall(".//{*}sheet") if s.get("name") == sheet]
        relid, = [v for k, v in meta.attrib.items() if k.endswith("}id")]
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        rel, = [r for r in rels if r.get("Id") == relid]
        target = rel.attrib["Target"]
        member = target.lstrip("/") if target.startswith("/") else posixpath.normpath(posixpath.join("xl", target))
        if not member.startswith("xl/worksheets/"):
            raise ValueError("Unexpected worksheet part: " + member)
        strings = ["".join(t.text or "" for t in si.iterfind(".//{*}t"))
                   for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("{*}si")]
        rows = []
        for row in ET.fromstring(z.read(member)).findall(".//{*}sheetData/{*}row"):
            fields = []
            for i, cell in enumerate(row.findall("{*}c")):
                if cell.get("r") != chr(ord("A") + i) + row.attrib["r"]:
                    raise ValueError("Worksheet contains a noncontiguous row")
                value = cell.findtext("{*}v")
                if cell.get("t") == "s":
                    value = strings[int(value)]
                elif cell.get("t") == "e":
                    if not (sheet == EDGES3 and cell.get("r") == ANOMALY["header_cell"]
                            and value == ANOMALY["cached_error"] and cell.findtext("{*}f") == ANOMALY["original_excel_formula"]):
                        raise ValueError("Unexpected Excel error cell")
                elif cell.get("t", "n") != "n":
                    raise ValueError("Unexpected workbook cell type")
                # Preserve the released lexical representations, including lossless numeric strings.
                if value is not None and re.search(r"[\\\t\r\n]", value):
                    raise ValueError("Published fixture has an unexpected escape or control")
                fields.append("\\N" if value is None else value)
            rows.append(fields)
    if not rows or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("Ragged or missing workbook table")
    return rows


def write_tsv(path, rows):
    with path.open("x", encoding="utf-8", newline="\n") as f:
        for row in rows:
            f.write("\t".join(row) + "\n")


def sections(inputs):
    n3 = table(inputs / FIG3, VERTICES)
    e3 = table(inputs / FIG3, EDGES3)
    e4 = table(inputs / FIG4, EDGES4)
    if n3[0] != ["sg_target", "regulation_direction", "plot"] or e3[0] != ["from", "to", "log2FoldChange", "#NAME?", "type", "plot"]:
        raise ValueError("Figure 3 source headers changed")
    if e4[0] != ["KO", "gene_name", "log2FoldChange", "padj", "assay", "condition"]:
        raise ValueError("Figure 4 source headers changed")
    for figure, edges, nodes in [(3, e3, n3), (4, e4, None)]:
        groups = list(dict.fromkeys(row[-1] for row in edges[1:]))
        if len(groups) != {3: 2, 4: 3}[figure]:
            raise ValueError("The released graph groupings changed")
        for index, group in enumerate(groups, 1):
            e = [["from", "to", *edges[0][2:]], *(r for r in edges[1:] if r[-1] == group)]
            v = None if nodes is None else [["name", *nodes[0][1:]], *(r for r in nodes[1:] if r[-1] == group)]
            yield f"fig{figure}-panel{index}", e, v


def compare(args):
    if args.out.exists():
        raise FileExistsError(args.out)
    args.out.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".p032-compare-", dir=args.out.parent) as staging:
        root = Path(staging) / "verified"
        root.mkdir(mode=0o700)
        checks = []
        for name, edges, vertices in sections(args.inputs):
            panel = root / name
            panel.mkdir()
            orig, java = panel / "R", panel / "Java"
            orig.mkdir()
            edgefile, vertexfile = panel / "source-edges.tsv", panel / "source-vertices.tsv"
            write_tsv(edgefile, edges)
            command = ["java", "-jar", str(args.jar), "igraph", "edges", "--edges", str(edgefile), "--directed", "true", "--out", str(java)]
            if vertices is not None:
                write_tsv(vertexfile, vertices)
                command.extend(["--vertices", str(vertexfile)])
            subprocess.run([args.rscript, "--vanilla", str(Path(__file__).with_name("p032_original.R")), str(edgefile),
                            str(vertexfile) if vertices is not None else "-", str(orig)], check=True, capture_output=True)
            run = subprocess.run(command, capture_output=True, text=True)
            if run.returncode:
                raise RuntimeError("Packaged graph failed in " + name + ": " + run.stderr)
            rr = (orig / "original-version.txt").read_text().strip()
            if rr != args.original_version:
                raise ValueError("R igraph version differed: " + rr)
            for product in ("edges.tsv", "vertices.tsv", "degree.tsv"):
                if (orig / product).read_bytes() != (java / product).read_bytes():
                    raise ValueError(name + ": original and packaged " + product + " differ")
            checks.append(dict(panel=name, input_vertex_table=vertices is not None, original_igraph=rr,
                               all_edge_rows_and_attributes_identical=True, all_vertex_rows_and_attributes_identical=True,
                               all_in_out_total_degrees_identical=True, verified_bytewise=True))
        with args.jar.open("rb") as f:
            jar_sha = hashlib.file_digest(f, "sha256").hexdigest()
        result = dict(paper="P032", doi=DOI, comparison_igraph_version=args.original_version, reported_igraph_version=None,
                      packaged_jar_sha256=jar_sha, source_error_preserved=ANOMALY, cases=checks,
                      scope="Read the released panel tables and compare directed graph construction plus edge, vertex and degree output. Attribute values retain their published spreadsheet serialization.")
        (root / "technical-check.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        os.rename(root, args.out)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--inputs", type=Path, required=True)
    cli.add_argument("--jar", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--rscript", default="Rscript")
    cli.add_argument("--original-version", default="2.3.1")
    compare(cli.parse_args())
