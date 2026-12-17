"""Check CORNETO plotting against the published notebook, wheel and actual Graphviz binaries."""
import argparse
import ast
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
import zipfile

import pandas as pd


NOTE = "3.CausalPaths.ipynb"
CN = "corneto-0.9.1a5-py3-none-any.whl"
GV = "graphviz-0.20.1-py3-none-any.whl"
PINS = {
    NOTE: "d4c610033d2708582ad457aee6d911daf29b2fa36e5218c625974f653238ec9c",
    CN: "f1326125bbd1ccef0ffd9002e9f3a8bfda29d028fcab0c59afc0a4ae54bb4732",
    GV: "587c58a223b51611c0cf461132da386edd896a029524ca61a1462b880bf97977",
}
COLUMNS = ["source","target","edge_pred_val","target_pred_val","source_pred_val",
           "source_type","target_type","edge_type"]
VALUE = COLUMNS + ["occurrence"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reference(source):
    for name, h in PINS.items():
        assert sha(source / name) == h, name
    sys.path.insert(0, str(source / GV))
    import graphviz
    assert graphviz.__version__ == "0.20.1" and GV in graphviz.__file__
    # Isolate just the three original renderer functions, avoiding solver imports.
    with zipfile.ZipFile(source / CN) as z:
        raw = z.read("corneto/methods/carnival.py").decode()
    module = ast.parse(raw)
    names = {"_get_node_props", "_check_graphviz", "visualize_network"}
    module.body = [n for n in module.body if isinstance(n, ast.FunctionDef) and n.name in names]
    assert len(module.body) == 3
    ns = {}
    exec(compile(module, "corneto/methods/carnival.py", "exec"), ns)
    cells = json.loads((source / NOTE).read_text(encoding="utf8"))["cells"]
    assert "cn.methods.carnival.visualize_network(df.dropna())" in "".join(cells[31]["source"])
    return ns["visualize_network"], cells


def attributes(svg):
    tree = ET.fromstring(svg)
    nodes, edges = {}, {}
    for g in tree.findall('.//{*}g[@class="node"]'):
        key = g[0].text
        shape = g[1]
        if shape.tag.endswith("ellipse"):
            kind = "unmeasured"
        else:
            count = len(set(shape.attrib["points"].split()))
            kind = {3: "input", 4: "output"}[count]
        nodes[key] = (kind, shape.get("fill"), shape.get("stroke"), shape.get("stroke-width"))
    for g in tree.findall('.//{*}g[@class="edge"]'):
        edges[g[0].text] = (g[1].get("stroke"), g[1].get("stroke-width"), g[2].get("fill"))
    return nodes, edges


def notebook(cells, data, *indices):
    ns = {"pd": pd, **data}
    for i in indices:
        exec("".join(cells[i]["source"]), ns)
    return ns


def check(args, root, dot):
    plot, cells = reference(args.source)
    results = {}

    def command(name, mode, profile, path, renderer=dot, expected=0):
        out = root / name
        cmd = [args.java, "-jar", args.jar, "corneto", mode, "--profile", profile,
               "--input", path, "--out", out, "--no-config", "--no-log"]
        if mode == "plot":
            cmd.extend(["--dot", renderer])
        r = subprocess.run(cmd, capture_output=True, timeout=370, cwd=root)
        assert r.returncode == expected, (name, r.stderr[-800:])
        assert json.loads((out/"analysis-status.json").read_text())["exit_code"] == expected
        if expected:
            assert ("SKIP3" if expected == 3 else "FAIL2") in r.stderr.decode(errors="replace")
            assert set(p.name for p in out.iterdir()) == {"analysis-status.json","WARNINGS.md","manifest.yaml"}
        return out

    def compare(name, df, history, path, profile):
        expected = plot(df.dropna()).source
        out = command(name, "plot", profile, path)
        dotfile = out / "network.dot"
        actual = dotfile.read_text(encoding="utf8")
        if expected != actual:
            import difflib
            raise AssertionError("\n".join(list(difflib.unified_diff(expected.splitlines(),actual.splitlines()))[:25]))
        ref = root / (name + ".dot")
        ref.write_bytes(expected.encode())
        refsvg = subprocess.run([dot, "-Tsvg", ref], capture_output=True, cwd=root,
                                timeout=60, check=True).stdout
        svg = (out/"network.svg").read_bytes()
        assert refsvg == svg
        assert (out/"network.pdf").read_bytes().startswith(b"%PDF-")
        expected_tables = notebook(cells, {"df": df}, 34, 35)
        for table in ("nodes","edges"):
            got = pd.read_csv(out/(table+".tsv"), sep="\t")
            pd.testing.assert_frame_equal(got, expected_tables[table].reset_index(drop=True),check_dtype=False)
        network = pd.read_csv(out/"network.tsv", sep="\t")
        pd.testing.assert_frame_equal(network[VALUE], df.dropna()[VALUE].reset_index(drop=True),check_dtype=False)
        results[name] = {"rows": len(network), "export_nodes": len(expected_tables["nodes"]),
                         "export_edges": len(expected_tables["edges"]), "drawn": int(network["drawn"].sum()),
                         "dot_equal": True, "svg_equal_same_renderer": True, "pdf_created": True}
        assert results[name]["drawn"] == expected.count(" -> ")
        if history:
            assert attributes(svg) == history
        return out

    # The notebook exposes a five-row head. Check its syntax, values and sequence.
    head = pd.DataFrame([
        ("ABL2","NFKBIB",1,1,1,"unmeasured","output",1,1),
        ("APEX1","RELB",1,1,1,"unmeasured","output",1,1),
        ("APEX1","STAT3",1,1,1,"unmeasured","output",1,0.11),
        ("ATM","EP300",1,1,1,"unmeasured","unmeasured",1,0.08),
        ("CREBBP","NFKB1",1,1,1,"unmeasured","output",1,1)
    ],columns=VALUE)
    raw = "".join(cells[30]["outputs"][0]["data"]["text/html"])
    html = ET.fromstring(raw[raw.index("<table"):raw.index("</table>")+8])
    published_rows = [[v.text for v in row.findall("td")] for row in html.findall(".//tbody/tr")]
    assert len(published_rows) == 5
    for row, refrow in zip(head.values, published_rows):
        assert len(refrow) == len(row)
        for got, known in zip(row,refrow):
            assert got == (known if isinstance(got,str) else float(known))
    path = root/"head.csv"
    head.to_csv(path)
    compare("head", head, None, path, "study")

    # Recover visible topology and styles from the embedded SVG as a round-trip test.
    # No solver values, edge frequencies or unshown rows can be inferred from this.
    archive = attributes("".join(cells[32]["outputs"][1]["data"]["image/svg+xml"]))
    nodes, edges = archive
    assert len(nodes)==27 and len(edges)==40
    assert set(v[1:] for v in nodes.values()) == {("lightcoral","red","2")}
    assert set(edges.values()) == {("red","2","red")}
    reconstructed = []
    for pair in edges:
        a,b = pair.split("->")
        reconstructed.append((a,b,1,1,1,nodes[a][0],nodes[b][0],1,1))
    art = pd.DataFrame(reconstructed, columns=VALUE)
    path = root/"roundtrip.tsv"
    art.to_csv(path, sep="\t",index=False)
    compare("svg_roundtrip",art,archive,path,"network")

    # Exercise the published 100-key aggregation, pre-plot row copying and table export.
    dfs = {}
    for i in range(100):
        rows = [("TFF3","B",1,1,1,"input","unmeasured",1),
                ("A_aux","B",1,1,1,"input","unmeasured",1),
                ("B","C-1",-1,-1,1,"unmeasured","output",-1)]
        if i<23:
            rows.append(("B","D",0.5,0.25,1,"unmeasured","output",0))
        if i<7:
            rows.append(("X","F",0,0,-1,"input_ligand","output",0))
        if i==1:
            rows.extend([rows[2],("X","C-1",1,0,1,"input","output",1),
                         ("X","Y",1,None,1,"input","output",1)])
        dfs[i] = pd.DataFrame(rows,columns=COLUMNS)
    grouped = notebook(cells,{"dfs":dfs},23,25,26)
    path = root/"seeds.tsv"
    pd.concat([f.assign(seed=i) for i,f in dfs.items()]).to_csv(path,sep="\t",index=False)
    expected = notebook(cells,{"df":grouped["df"].copy()},29)["df"]
    out = compare("seeded",expected,None,path,"seeds")
    assert "above one" in (out/"WARNINGS.md").read_text(encoding="utf8")
    grouped["df"].to_csv(root/"aggregates.csv")
    same = command("aggregate","graph","study",root/"aggregates.csv")
    assert (out/"network.dot").read_bytes() == (same/"network.dot").read_bytes()

    native = pd.DataFrame([
        ("TFF3","B",-1,1,1,"input","unmeasured",-1,1),
        ("_hidden","B",1,1,1,"input","unmeasured",1,1),
        ("B","node",1,-1,1,"unmeasured","output",-1,0.5),
        ("B","C-X",-1,1,1,"unmeasured","input",1,0.7),
        ("B","C-X",1,-1,1,"unmeasured","input",1,0.3),
        ("A_B","C-X",0,0,1,"unmeasured","input",0,1),
        ("X","C-X",0,0,0,"input_ligand","input",0,1),
        ("Y","Z",1,None,1,"unmeasured","input",1,0.1),
    ],columns=VALUE)
    path = root/"network.csv"
    native.to_csv(path,index=False)
    compare("mixed",native,None,path,"network")
    command("absent","plot","network",path,root/"missing",3)
    command("wrong_profile","graph","seeds",path,expected=2)
    return dict(results=results,missing_renderer_exit=3,bad_header_exit=2,
                archive_nodes=27,archive_edges=40,study_head_values=45,seed_tables=100)


def main():
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("source","java","jar","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--dot",type=Path)
    args=parser.parse_args()
    args.java=args.java.resolve()
    args.jar=args.jar.resolve()
    args.source=args.source.resolve()
    dot=args.dot or next((args.source/"gv").rglob("dot.exe"))
    with tempfile.TemporaryDirectory() as temp:
        report=check(args,Path(temp),dot.resolve())
    report.update(source_sha256=PINS,jar_sha256=sha(args.jar),renderer_sha256=sha(dot))
    with args.out.open("x",encoding="utf8") as f:
        json.dump(report,f,indent=2)
        f.write("\n")
    print(report["results"])


if __name__=="__main__":
    main()
