"""Independent, in-memory checks of the public R046 monocyte graph. Python 3.11+.

The three inputs are pinned to the same PanGIAtlas commit. Read only saved
notebook output. Never execute a notebook cell or infer unseen solver fits.
"""
import ast
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import math
import re
import urllib.request
import xml.etree.ElementTree as ET


BASE = ("https://raw.githubusercontent.com/Teichlab/PanGIAtlas/"
        "55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/"
        "9_Cell_cell_Communication_analysis/3_LIANA%2B/")
NOTEBOOK = "3.CausalPaths.ipynb"
PPI = "data/ppis.csv"
HELPER = "scripts/utils.py"
SHA256 = {
    HELPER: "3b3b5c7260779ae6104dcb48ba6e6d03c0943bc21681ef7c7d2b12341b02546c",
    NOTEBOOK: "d4c610033d2708582ad457aee6d911daf29b2fa36e5218c625974f653238ec9c",
    PPI: "73e89d024034d8bab3ec7a6f58f6bc290c11f63d5b50d9122dcbe41e20abe16c",
}


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _fetch(name):
    with urllib.request.urlopen(BASE + name, timeout=45) as response:
        data = response.read(256 * 1024)
    _check(hashlib.sha256(data).hexdigest() == SHA256[name], f"Unexpected contents of {name}")
    return data


def _closure(adjacency, starts):
    seen = set(starts)
    pending = list(seen)
    while pending:
        for node in adjacency.get(pending.pop(), ()):
            if node not in seen:
                seen.add(node)
                pending.append(node)
    return seen


def _prior(ppi, additions):
    reader = csv.reader(io.StringIO(ppi.decode("utf8"), newline=""), strict=True)
    _check(next(reader) == ["", "source", "mor", "target"], "Unexpected PPI columns")
    triples = [(s, int(m), t) for _, s, m, t in reader]
    _check(len(triples) == 8931 and all(s and t and s != t and m in (-1, 1) for s, m, t in triples),
           "Invalid PPI graph")
    # Cells 9, 11 and 12 sort the original PPI rows before appending two LR links.
    triples.sort(key=lambda edge: (edge[0], edge[2], edge[1]))
    rows = [line.split() for line in additions.splitlines() if line.strip()]
    _check(rows[0] == ["source", "target", "mor"], "Unexpected cell 11 columns")
    links = [(s, int(m), t) for _, s, t, m in rows[1:]]
    _check(links == [("TFF2", 1, "CXCR4"), ("TFF3", 1, "CXCR4")], "Unexpected added links")
    combined = triples + links
    network = list(dict.fromkeys(combined))
    return network, len(combined) - len(network)


def _display(cells):
    image, = [o["data"]["image/svg+xml"] for o in cells[32]["outputs"]
              if "image/svg+xml" in o.get("data", {})]
    svg = ET.fromstring("".join(image))
    pairs = []
    for group in svg.findall(".//{*}g"):
        if group.get("class") == "edge":
            source, target = group.findtext("{*}title", "").split("->")
            pairs.append((source, target))
    return pairs


def _check_loader(source, cells):
    """Check cache handling statically. This cannot establish the authors' local file state."""
    functions = {f.name: f for f in ast.parse(source).body if isinstance(f, ast.FunctionDef)}
    _check([ast.unparse(d) for d in functions["get_ppi"].decorator_list] == ["check_file_exists"],
           "Unexpected PPI loader decorator")
    wrapper, result = functions["check_file_exists"].body
    _check(wrapper.name == "wrapper" and ast.unparse(result) == "return wrapper",
           "Unexpected PPI wrapper")
    assign, _, branch = wrapper.body
    _check(ast.unparse(assign) == "path = kwargs.pop('path', None)"
           and ast.unparse(branch.test) == "not os.path.exists(path)"
           and [ast.unparse(s) for s in branch.body] == ["data = func(*args, **kwargs)",
                                                         "data.to_csv(path)", "return data"]
           and [ast.unparse(s) for s in branch.orelse] == ["return pd.read_csv(path, index_col=0)"],
           "Unexpected behavior for an existing PPI file")
    _check('get_ppi(path=os.path.join("data", "ppis.csv"))' in "".join(cells[9]["source"]),
           "Unexpected cell 9 PPI path")


def _preview(cells, retained, display, inputs, outputs):
    """Cell 30 shows just five rows, in table order rather than SVG order."""
    data = cells[30]["outputs"][0]["data"]
    html = "".join(data["text/html"])
    table = ET.fromstring(html[html.index("<table"):html.index("</table>") + len("</table>")])
    names = [th.text for th in table.findall("thead/tr/th")][1:]
    _check(names == ["source", "target", "edge_pred_val", "target_pred_val", "source_pred_val",
                     "source_type", "target_type", "edge_type", "occurrence"], "Unexpected preview columns")
    preview = [dict(zip(names, [td.text for td in tr.findall("td")], strict=True))
               for tr in table.findall("tbody/tr")]
    # Compare the separate pandas text output, including the exact printed frequencies.
    blocks = "".join(data["text/plain"]).strip().split("\n\n")
    left, right = [block.splitlines()[1:] for block in blocks]
    for index, (row, first, second) in enumerate(zip(preview, left, right, strict=True)):
        a, b = first.split(), second.split()
        _check(a[0] == b[0] == str(index) and list(row.values()) == a[1:] + b[1:],
               "Preview values differ between notebook formats")
        source, target = row["source"], row["target"]
        _check((source, target) in display and (source, int(row["edge_type"]), target) in retained,
               "Preview edge missing from retained graph or display")
        for end in ("source", "target"):
            node = row[end]
            role = "input" if node in inputs else "output" if node in outputs else "unmeasured"
            _check(row[end + "_type"] == role and row[end + "_pred_val"] == "1.0",
                   "Unexpected preview role or sign")
        _check(row["edge_pred_val"] == "1.0" and row["edge_type"] == "1", "Unexpected preview edge sign")
    _check([(r["source"], r["target"], r["occurrence"]) for r in preview] == [
        ("ABL2", "NFKBIB", "1.00"), ("APEX1", "RELB", "1.00"), ("APEX1", "STAT3", "0.11"),
        ("ATM", "EP300", "0.08"), ("CREBBP", "NFKB1", "1.00")], "Unexpected preview frequencies")
    return preview


def reference():
    """Return the signed prior, directed intersection, scores and saved plot in original order."""
    notebook = _fetch(NOTEBOOK)
    ppi = _fetch(PPI)
    cells = json.loads(notebook)["cells"]
    _check_loader(_fetch(HELPER), cells)

    def plain(index):
        output, = cells[index]["outputs"]
        return "".join(output["data"]["text/plain"])

    network, duplicates = _prior(ppi, plain(11))
    _check("".join(cells[18]["source"]).strip() == "input_scores = {'TFF3': 1}", "Unexpected input")
    inputs = {"TFF3": 1.0}
    outputs = ast.literal_eval(plain(20))
    _check(len(outputs) == 11 and all(isinstance(k, str) and math.isfinite(v) and v > 0
                                      for k, v in outputs.items()), "Unexpected saved output scores")

    successors, predecessors = defaultdict(set), defaultdict(set)
    for source, _, target in network:
        successors[source].add(target)
        predecessors[target].add(source)
    all_nodes = set(successors) | set(predecessors)
    forward = _closure(successors, all_nodes.intersection(inputs))
    reverse = _closure(predecessors, all_nodes.intersection(outputs))
    nodes = forward & reverse
    retained = [(s, m, t) for s, m, t in network if s in nodes and t in nodes]
    _check(duplicates == 54 and len(forward) == 2082 and len(reverse) == 1572, "Unexpected reachability")
    _check(outputs.keys() - all_nodes == {"NFKB"} and (outputs.keys() & all_nodes) - nodes == {"NFKB2", "REL"},
           "Unexpected output attrition")

    # Match both the fixed study metrics and the saved LIANA+ log, cell 21.
    measured = (len(all_nodes), len(network), len(all_nodes.intersection(inputs)), len(inputs),
                len(all_nodes.intersection(outputs)), len(outputs),
                len(nodes.intersection(inputs)), len(all_nodes.intersection(inputs)),
                len(nodes.intersection(outputs)), len(all_nodes.intersection(outputs)),
                len(nodes), len(retained))
    log = "".join(cells[21]["outputs"][0]["text"])
    _check(measured == (4026, 8879, 1, 1, 10, 11, 1, 1, 8, 10, 746, 3103)
           == tuple(map(int, re.findall(r"\d+", log))), "Prior graph differs from the notebook")

    # The SVG contains only displayed edges. Keep all occurrences, including cell 29's copy.
    display = _display(cells)
    copied = [(s, t) for s, t in display if s == "TFF2"]
    original = [(s, t) for s, t in display if s != "TFF2"]
    prior_pairs = {(s, t) for s, _, t in retained}
    _check(len(display) == 40 and len(original) == 39 and set(original) <= prior_pairs,
           "Unexpected saved edge membership")
    _check(copied == [("TFF2", "CXCR4")] and "TFF2" not in nodes and
           Counter(t for _, t in copied) == Counter(t for s, t in original if s == "TFF3"),
           "Unexpected post-fit display copy")

    preview = _preview(cells, retained, display, inputs, outputs)
    return dict(preview=preview, network=network, inputs=inputs, outputs=outputs, nodes=nodes, retained=retained,
                forward=forward, reverse=reverse, duplicates=duplicates, display=display,
                display_copy=copied, sha256=SHA256.copy(), notebook=notebook, ppi=ppi)
