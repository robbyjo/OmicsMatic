"""Check the P040 categorical views against dittoSeq source functions on synthetic cells."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

COMMIT = "7727ea80a10d9c20e0ed43d2cadd189d14f5cccd"
PIN = {
    "utils-getters.R": "32f6af026571f792e3dfeb12891a74f294d69c86cba8714fc147854e3cbc0a92",
    "utils-data-edit.R": "e8ee55f8e897737135efdb517d3b69ce3a28c592d607f138e2cc63b4df57d677",
    "dittoBarPlot.R": "e2e5d818b2439ade9dbf86331e43c7a59fe40e58f2529965be74ef3c12ac08e3",
    "DittoDimPlot.R": "681a434835eb24187217d494cddc91b4981ebd380d3d4aac37c0f61cf0d03d2d",
    "DittoScatterPlot.R": "9f3c4507a3320843fbd059b5f8d5ae76ebf7c7cf07ee35235b268753a919e6ed",
    "dittoColors.R": "23532b718b4dc7e0756c98396513d36e968a2e6e47cd952e909e858604bf4e84",
}


def check(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def fixture(path):
    with path.open("w",newline="",encoding="utf8") as stream:
        rows=csv.writer(stream,delimiter="\t",lineterminator="\n")
        rows.writerow(["cell","Group","Location","celltype_level2","Patient.ID","UMAP1","UMAP2"])
        for i in range(192):
            group = ["Control","Relapse","Other"][i%3]
            loc = ["Medulla","Paracortex","Cortex"][(i*5+i//7)%3] if i%3 else "Cortex"
            rows.writerow([f"c{i:04d}",group,loc,"Type"+str(i%40).zfill(2),
                           "P"+str(i%16).zfill(2),((i*73)%107-53)/8,((i*31)%119-59)/8])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["java", "jar", "rscript", "source", "work", "receipt"]:
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    source = args.source.resolve()
    for file, expected in PIN.items():
        check(sha(source / file) == expected, "Use the exact upstream source for " + file)
    work = args.work.resolve()
    work.mkdir()
    cells = work / "cells.tsv"
    fixture(cells)
    script = Path(__file__).resolve().with_name("reference.R")
    subprocess.run([args.rscript, "--vanilla", script, source, work], check=True)

    def execute(name, mode, *opts, path=cells, code=0):
        output = work / name
        p = subprocess.run([args.java, "-jar", args.jar, "ditto-seq", mode,
                            "--input", path, *opts, "--out", output, "--no-config", "--no-log"],
                           capture_output=True, timeout=180)
        if p.returncode != code:
            raise RuntimeError(p.stderr.decode("utf8", errors="replace"))
        status = json.loads((output / "analysis-status.json").read_text())
        check(status["exit_code"] == code, "Status mismatch")
        if code:
            notice = "SKIP3" if code == 3 else "FAIL2"
            check(notice in (output / "WARNINGS.md").read_text() and notice.encode() in p.stderr,
                  name + " missing diagnostics")
            check(not any(output.glob("*.svg")) and not any(output.glob("*.tsv")), "Partial output")
        return output

    colors = [r["hex"] for r in read(work / "colors.tsv")]
    max_error = 0
    expected_order = []
    for name in ["celltype_level2", "Patient.ID", "Location"]:
        optional = ["--seed", "121", "--opacity", "0.3"] if name != "celltype_level2" else []
        output = execute("view-" + name, "embedding", "--label", name, *optional)
        obs = read(output / "points.tsv")
        ref = read(work / (name + "-points.tsv"))
        check(len(obs) == len(ref) == 192, name + " row count")
        palette = {p["label"]: p["hex"] for p in read(output / "colors.tsv")}
        check(list(palette.values()) == colors[:len(palette)], "Unexpected color order")
        svg = ET.parse(output / "embedding.svg")
        points = svg.findall(".//{*}circle")
        check(len(points) == 192, "Omitted SVG points")
        for a, b, circle in zip(obs, ref, points):
            check(a["cell"] == b["cell"] and a["color"] == b["color"], name + " identity or draw order")
            check(all(float(a[k]) == float(b[k]) for k in ["X", "Y"]), "Coordinate change")
            check(circle.get("fill") == palette[b["color"]], "Wrong point color")
            expected_order.append(a["cell"])

    zeroes = 0
    for name, group in [("Group", "Location"), ("Location", "Group")]:
        ref = read(work / (name + "-reference.tsv"))
        for scale in ["percent", "count"]:
            dst = execute(name + scale, "bars", "--label", name, "--group", group, "--scale", scale)
            obs = read(dst / "bars.tsv")
            check(len(obs) == len(ref) == 9, "Incomplete contingency table")
            bars = [r for r in ET.parse(dst / "bars.svg").findall(".//{*}rect")
                    if r.find("{*}title") is not None]
            check(len(bars) == 9, "Missing bar marks")
            maximum = max(int(r["label.count.total.per.facet"]) for r in ref)
            for a, b, bar in zip(obs, ref, bars):
                for col in ["label", "grouping", "count", "label.count.total.per.facet"]:
                    check(a[col] == b[col], name + " disagreement in " + col)
                if scale == "percent" and b["count"] == "0":
                    zeroes += 1
                difference = abs(float(a["percent"]) - float(b["percent"]))
                max_error = max(max_error, difference)
                check(difference < 1e-14, "Incorrect denominator")
                height = float(b["percent"]) if scale == "percent" else int(b["count"]) / maximum
                check(math.isclose(float(bar.get("height")), height*480, abs_tol=1e-10), "Wrong height")
    check(zeroes == 4, "Unexpected empty pairs")
    execute("missing", "embedding", "--label", "Group", path=work / "absent.tsv", code=3)
    execute("invalid", "embedding", "--label", "Group", "--opacity", "NaN", code=2)
    result = dict(jar_sha256=sha(args.jar), source_revision=COMMIT, fixture="synthetic",
                  verifier_sha256=sha(Path(__file__)), reference_sha256=sha(script),
                  observations=len(expected_order), embedding_views=3, tables=2,
                  group_pairs=18, zero_combinations=zeroes, colors=len(colors),
                  max_fraction_error=max_error, exit_codes=[0, 2, 3])
    with args.receipt.open("x", encoding="utf8") as output:
        json.dump(result, output, indent=2)
        output.write("\n")
    print(result)


if __name__ == "__main__":
    main()
