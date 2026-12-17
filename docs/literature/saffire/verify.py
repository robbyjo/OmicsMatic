"""Check SafFire SVG geometry against the study-era plotting functions and D3."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
import urllib.request
import xml.etree.ElementTree as ET

REVISION = "585f5ba5b471b783237121da138afe7851f3bccf"
BASE = "https://raw.githubusercontent.com/vollgerlab/SafFire/" + REVISION + "/"
SOURCES = {
    "SafFire.js": (BASE + "SafFire.js", "2a5882c192844995f2deff50483430a130dfda8c7a75533d0a23e26ddebe5371"),
    "setup.js": (BASE + "setup.js", "c45269bfd3da904b5c746adb3a00a31329bef01089297ee8f403d787a4d1375e"),
    "lib.js": (BASE + "lib.js", "c17e225e54c4e14678c6f3286958080febe15b42e96d7b2c525dbad93fa51869"),
    "summary.tbl": (BASE + "datasets/alignment-tables/GRCh38_to_CHM13_v1.1.tbl",
                    "ca9d912e2ff8669f55147ddd80b2b60e643b7bd0362c008c3b0b7b9c9f0bb077"),
    "d3.min.js": ("https://cdn.jsdelivr.net/npm/d3@7.9.0/dist/d3.min.js",
                  "f2094bbf6141b359722c4fe454eb6c4b0f0e42cc10cc7af921fc158fceb86539")
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def prepare(source, tmp):
    for name, (url, sha) in SOURCES.items():
        if (source / name).is_file():
            body = (source / name).read_bytes()
        else:
            with urllib.request.urlopen(url, timeout=60) as response:
                body = response.read(1_000_000)
        require(hashlib.sha256(body).hexdigest() == sha, f"Source check failed for {name}")
        (tmp / name).write_bytes(body)


def browser_functions(tmp):
    # Use only hash-checked numeric sections. Replace DOM writes with an attribute recorder.
    def lines(name, start, end):
        source = (tmp / (name + ".js")).read_text(encoding="utf8").splitlines()
        return "\n".join(source[start - 1:end])

    return "\n".join([
        """
        const d3 = require("./d3.min.js")
        console.log = () => {}
        let data = d3.tsvParse(require("fs").readFileSync("summary.tbl", "utf8"))
        const args = process.argv.slice(2)
        let t_name = args[0], q_name = args[1], captures = []
        let container = {append() {
            let item = {}
            captures.push(item)
            return {attr(k,v){item[k] = String(v); return this}, on(){return this}}
        }}
        """,
        lines("setup", 8, 15), lines("setup", 26, 26), lines("setup", 61, 72),
        lines("lib", 2, 8), lines("lib", 79, 101), lines("lib", 114, 134),
        lines("lib", 145, 159), lines("lib", 188, 210), "function display(data) {",
        lines("SafFire", 10, 19), lines("SafFire", 42, 89),
        lines("SafFire", 111, 224),
        """
        let st = 0, en = aln_data[0].c1_len
        if (args.length > 2) {
            st = Number(args[2])
            en = Number(args[3])
            xz = xscale.copy().domain([st, en])
        }
        """,
        lines("SafFire", 380, 384),
        """
        zoom_data.forEach(draw_alignment)
        const tracks = make_start_end_dict(zoom_data)
        const order = q_names.filter(key => Object.hasOwn(tracks, key))
        const lanes = order.map(key =>
            [key.substring(6), yscale_d(key), c2_offset[key], tracks[key].start, tracks[key].end, tracks[key].len])
        process.stdout.write(JSON.stringify({lanes, paths:captures.filter(x => x.fill || x.stroke)}))
        }
        display(l_aln_data)
        """
    ])


def tsv(path):
    with path.open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(opts, tmp, js, index, ref, query="All", bounds=None):
    selected = [ref, query]
    args = ["--reference", ref]
    if query != "All":
        args += ["--query", query[6:]]
    if bounds:
        selected.extend(map(str, bounds))
        args += ["--from", selected[2], "--to", selected[3]]
    upstream = subprocess.run([opts.node, "-", *selected], input=js, cwd=tmp, text=True,
                              encoding="utf8", capture_output=True, timeout=45)
    require(upstream.returncode == 0, upstream.stderr[-1600:])
    expected = json.loads(upstream.stdout)
    dest = tmp / f"view{index}"
    cmd = [opts.java, "-jar", opts.jar.resolve(), "saffire", "plot", "--input", tmp / "summary.tbl",
           *args, "--out", dest, "--no-log", "--no-config"]
    p = subprocess.run(cmd, cwd=tmp, capture_output=True, timeout=60)
    require(p.returncode == 0, p.stderr[-600:])
    state = json.loads((dest / "analysis-status.json").read_text(encoding="utf8"))
    require(state["exit_code"] == 0, state)
    doc = ET.parse(dest / "plot.svg")
    actual = [x for x in doc.iter("{http://www.w3.org/2000/svg}path") if x.get("class") in {"band", "identity"}]
    summary, = tsv(dest / "summary.tsv")
    require(len(actual) == len(expected["paths"]) == 2 * int(summary["drawn"]) > 0, ref)
    errors = []

    def check(a, b):
        delta = abs(float(a) - float(b))
        require(math.isfinite(delta) and delta < 1e-8, (ref, a, b))
        errors.append(delta)

    tracks = tsv(dest / "tracks.tsv")
    require(len(tracks) == len(expected["lanes"]), ref)
    for row, lane in zip(tracks, expected["lanes"]):
        require(row["query"] == lane[0], row)
        for key, number in zip(("y", "offset", "start", "end", "length"), lane[1:]):
            check(row[key], number)
    reverse = 0
    for element, path in zip(actual, expected["paths"]):
        if "fill" in path:
            require(element.get("class") == "band" and element.get("fill") == path["fill"], path)
            reverse += int(path["fill"] == "#f99820")
            check(element.get("opacity"), path["opacity"])
        else:
            require(element.get("class") == "identity" and element.get("stroke") == path["stroke"], path)
        a, b = element.get("d"), path["d"]
        require(re.findall("[MLCZ]", a) == re.findall("[MLCZ]", b), (a, b))
        number_pattern = r"[-+]?\d+(?:\.\d+)?(?:[Ee][-+]?\d+)?"
        va, vb = (re.findall(number_pattern, x) for x in [a, b])
        require(len(va) == len(vb), path)
        for x, y in zip(va, vb):
            check(x, y)
    return dict(selection=selected, tracks=len(tracks), ribbons=len(actual)//2, reverse=reverse,
                numbers=len(errors), maximum_absolute_error=max(errors))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "jar", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--node", default="node")
    opts = parser.parse_args()
    with tempfile.TemporaryDirectory() as name:
        tmp = Path(name).resolve()
        prepare(opts.source, tmp)
        js = browser_functions(tmp)
        rows = tsv(tmp / "summary.tbl")
        refs = sorted({r["#reference_name"] for r in rows})
        views = [compare(opts, tmp, js, i, ref) for i, ref in enumerate(refs)]
        single = compare(opts, tmp, js, "named", "chr11", "Query:chr11")
        zoom = compare(opts, tmp, js, "zoom", "chr11", "All", (1_000_000, 14_000_000))
        total = sum(v["ribbons"] for v in views)
        require(len(refs) == 24 and len(rows) == 1745 and total > 0, "Unexpected public summary")
        all_views = [*views, single, zoom]
        report = dict(jar_sha256=hashlib.sha256(opts.jar.read_bytes()).hexdigest(),
                      upstream_sha256={k: v[1] for k, v in SOURCES.items()}, revision=REVISION,
                      public_rows=len(rows), public_ribbons=total, views=views, single=single, zoom=zoom,
                      public_reverse=sum(v["reverse"] for v in views),
                      numbers=sum(v["numbers"] for v in all_views),
                      maximum_absolute_error=max(v["maximum_absolute_error"] for v in all_views),
                      scope="Public human SafFire example. No original P235 cohort plots.")
    with opts.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
