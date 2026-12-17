"""Compare study-plot against two upstream releases, R set tools and published numeric tables."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paired_data
import overlap_data

LOCUS = "https://raw.githubusercontent.com/boxiangliu/locuscomparer/"
MASTER = LOCUS+"1951bd0cc32f67a3504a74488657d4a2cd487b5c/inst/extdata/"
FIXED = {
    "locus1.R": (LOCUS+"bef6594628f4f3e6b67cd23ad81366fe9c524723/R/locuscompare.R",
                 "ee5da2bbaf6ef20547c5f1b23bc5a0d66bcb416118949bf86968571d15b2db96"),
    "locus11.R": (LOCUS+"ad2c687d84ac0e2939f34c9137b0df35ca3451bb/R/locuscompare.R",
                  "f550a04f6142b438fdf78cee35959bdab8220f4001bd8f3a92ba0cb78bed7ce9"),
    "gwas.tsv": (MASTER+"gwas.tsv", "3f243fc954334617f9c963343a559cf8ca528f250edf195f214cc9edd0ddb128"),
    "eqtl.tsv": (MASTER+"eqtl.tsv", "e85d6902dc9696da476d179bf884c5a426b41c547f1f471d6246ec3ae661bda2"),
    "Figure5F.R": ("https://raw.githubusercontent.com/boxiangliulab/AIDA_phase1_sQTL/81c54ad947c843d78255ba8ac623f79a6863df43/Figures/Figure5/Figure5F.R",
                    "3c01094fe775dde6c8d84d55ecbd85979f2e67b3901e93c6b42442f8232125cb")
}


def sources():
    files = {**FIXED, **overlap_data.R030, **overlap_data.P013}
    for _, ver, name, _, sha in paired_data._WORKBOOKS.values():
        files[name] = (overlap_data.PMC+ver+"/"+name, sha)
    return files


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(p, names, rows):
    with p.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(names.split())
        w.writerows(rows)


def read(p):
    with p.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fixtures(d):
    left = [("b", .07, 16), ("a", .00002, 12), ("c", .000001, 16)]
    left += [(letter, .4, n*2+100) for n, letter in enumerate("defghij")]
    write(d/"left.tsv", "id p chr pos", [(k, v, 1, bp) for k, v, bp in left])
    write(d/"right.tsv", "id p", [(k, .04 if k == "b" else .2) for k, _, _ in left])
    write(d/"ld.tsv", "SNP_A SNP_B R2", [("b", k, v) for k, v in zip("acdefghi", (0, .2, .21, .4, .6, .8, .81, 1))])
    write(d/"extreme.tsv", "rsid z", list(enumerate([0, .5, -1.96, 4, 15, -40, 100], 1)))
    write(d/"logs.tsv", "rsid logp", list(enumerate([0, 1, 1.5, 4, 15, 400, 520], 1)))


def compare_locus(d, source, run):
    a = run("locus", "example", source/"gwas.tsv", "--second", source/"eqtl.tsv")
    matches = read(a/"matched.tsv")
    require(len(matches) == 4872, "package row count")
    actual = sorted((r["id"], float(r["logp1"]), float(r["logp2"]), r["lead"]) for r in matches)
    errors = []
    colors = read(run("locus", "colors", d/"left.tsv", "--second", d/"right.tsv",
                      "--ld", d/"ld.tsv")/"matched.tsv")
    for release in ("1", "11"):
        ref = read(d/("locus"+release+".ref"))
        expected = sorted((r["rsid"], float(r["logp1"]), float(r["logp2"]), r["lead"]) for r in ref)
        for (marker, x, y, lead), (key, u, v, flag) in zip(actual, expected, strict=True):
            require((marker, lead) == (key, flag), (release, marker, key))
            errors.extend((abs(x-u), abs(y-v)))
        require([(x["id"], x["color"]) for x in colors] ==
                [(x["id"], x["color"]) for x in read(d/("color"+release+".ref"))], "LD colors")
    require(max(errors) < 1e-11, max(errors))
    figure = run("locus", "figure", d/"left.tsv", "--second", d/"right.tsv", "--profile", "figure5f")
    require([(r["id"], r["lead"]) for r in read(figure/"matched.tsv")] ==
            [(r["id"], r["lead"]) for r in read(d/"figure.ref")], "product and position rule")
    tails = run("locus", "tails", d/"extreme.tsv", "--second", d/"logs.tsv",
                "--metric1", "z", "--metric2", "logp")
    for x, y in zip(read(tails/"matched.tsv"), read(d/"tails.ref"), strict=True):
        require(x["id"] == y["rsid"] and abs(float(x["logp1"])-float(y["z"])) < 1e-10 and
                float(x["logp2"]) == float(y["logp"]), ("tails", x))
    result = dict(rows=len(matches), distinct_ids=len({r["id"] for r in matches}),
                  lead=sorted({r["id"] for r in matches if r["lead"] == "1"}),
                  max_log_error=max(errors), comparisons=len(errors), releases=["1.0.0", "1.1.0"],
                  ld_checks=len(colors), tail_checks=7, figure_fixture=len(read(d/"figure.ref")))
    for name, prepare in [("P072", paired_data.prepare), ("P073", paired_data.prepare_p073),
                          ("P102", paired_data.prepare_p102)]:
        first, second = d/(name+"1.tsv"), d/(name+"2.tsv")
        paper = prepare(source, first, second)
        path = run("locus", name, first, "--second", second, "--title1", paper["first_label"],
                   "--title2", paper["second_label"])
        left, right = ({r["id"]: r for r in read(p)} for p in (first, second))
        rows = read(path/"matched.tsv")
        require(len(rows) == paper["expected_intersection"] and
                {r["id"] for r in rows} == left.keys() == right.keys(), name)
        lead = min(sorted(left), key=lambda k: float(left[k]["p"])+float(right[k]["p"]))
        for r in rows:
            marker = r["id"]
            require(int(r["lead"]) == int(marker == lead), (name, "lead"))
            for j, table in enumerate((left, right), 1):
                e = abs(float(r[f"logp{j}"])+math.log10(float(table[marker]["p"])))
                require(e < 1e-11, (name, "logp", e))
            require(r["pos"] == left[marker].get("pos", "NA") and
                    r["chr"] == left[marker].get("chr", "NA"), (name, "position"))
        root = ET.parse(path/"plot.svg").getroot()
        require(len(root.findall(".//{*}title")) == 1 + len(rows)*(3 if name=="P072" else 1), name)
        result[name] = dict(paper, paired=len(rows), selected=lead)
    return result


def compare_sets(d, name, summary, run, with_r):
    gg = name == "R030"
    mode = "ggupset-degree-reverse" if gg else "frequency"
    path = run("upset", name, d/(name+".tsv"), "--limit", "100", "--order", mode)
    rows = read(path/"intersections.tsv")
    sizes = {r["set"]: int(r["count"]) for r in read(path/"sets.tsv")}
    require(list(sizes) == summary["sets"] and sizes == summary["set_sizes"], (name, sizes))
    require(len(rows) == summary["n_intersections"] and all(r["displayed"] == "1" for r in rows), name)
    bins = summary["intersections"]
    observed = {r["key"]: int(r["count"]) for r in rows}
    require(observed == bins and sum(observed.values()) == summary["rows"], (name, "frequencies"))
    if with_r:
        refs = {a["key"]: a for a in read(d/(name+"_counts.ref"))}
        require(refs.keys() == bins.keys(), name)
    for r in rows:
        mask = int(r["key"], 2)
        inclusive = sum(n for k, n in bins.items() if int(k, 2) & mask == mask)
        union = sum(n for k, n in bins.items() if int(k, 2) & mask)
        require((int(r["inclusive"]), int(r["union"])) == (inclusive, union), (name, r))
        if with_r:
            ref = refs[r["key"]]
            require(ref["exclusive"] == r["count"] and
                    all(r[k] == ref[k] for k in ("count", "inclusive", "union")), (name, r, ref))
    if gg:
        ref = read(d/"ggupset.ref")
        require([(r["key"],r["count"]) for r in rows] == [(r["key"],r["count"]) for r in ref],
                "ggupset order or counts")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source", "jar", "out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    source = args.source.resolve(strict=True)
    result = dict(jar_sha256=digest(jar), inputs={}, plots={})
    for name, (url, sha) in sources().items():
        require(digest(source/name) == sha, "Changed file "+name)
        result["inputs"][name] = dict(url=url, sha256=sha, bytes=(source/name).stat().st_size)
    with tempfile.TemporaryDirectory() as directory:
        d = Path(directory)

        def run(mode, label, file, *flags):
            dest = d/("out-"+label)
            subprocess.run([args.java, "-jar", jar, "study-plot", mode, "--input", file, "--out", dest,
                            *flags, "--no-config", "--no-log"], check=True, cwd=d)
            require(json.loads((dest/"analysis-status.json").read_text())["exit_code"] == 0, label)
            svg = dest/"plot.svg"
            root = ET.parse(svg).getroot()
            require(root.tag == "{http://www.w3.org/2000/svg}svg" and not root.findall(".//{*}script"), label)
            result["plots"][label] = digest(svg)
            return dest

        fixtures(d)
        methods = overlap_data.prepare(source, d/"R030.tsv")
        counts = overlap_data.prepare_p013(source, d/"P013.tsv")
        subprocess.run([args.rscript, "--vanilla", HERE/"reference.R", source], check=True, cwd=d)
        result["runtime"] = (d/"runtime.txt").read_text().splitlines()
        result["locus"] = compare_locus(d, source, run)
        result["R030"] = compare_sets(d, "R030", methods, run, True)
        result["P013"] = compare_sets(d, "P013", counts, run, True)
        other = {}
        for name in ("OSKM48hr_open", "OSKM48hr_closed", "GETM48hr_open20", "GETM48hr_closed",
                     "GETMR48hr_open", "GETMR48hr_closed20", "BSGM48hr_closed20"):
            data = overlap_data.prepare_p013(source, d/(name+".tsv"), name)
            compare_sets(d, name, data, run, False)
            other[name] = dict(rows=data["rows"], combinations=data["n_intersections"])
        result["other_counts"] = other
    require(digest(jar) == result["jar_sha256"], "JAR changed")
    with args.out.open("x", encoding="utf8") as f:
        json.dump(result, f, allow_nan=False, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
