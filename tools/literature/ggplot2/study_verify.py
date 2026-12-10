"""Run both packaged backends against five released study tables and direct ggplot2 layers."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

PANELS = ("p064-2a", "p129-1b", "p129-1c", "p129-2b", "p129-2c")


def table(path):
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def flags(panel, prepared):
    if panel == "p064-2a":
        return ["--geom","tile","--x","gene","--y","class","--fill","expression",
                "--x-levels",",".join(prepared["retina_gene_order"]),
                "--y-levels",",".join(prepared["retina_human_class_order"]),
                "--fill-type","numeric","--fill-low","#FFFFFF","--fill-high","#447241","--tile-border","#FFFFFF"]
    if panel == "p129-1b":
        return ["--geom","point","--x","median.recall","--y","median.precision","--colour","method.level",
                "--colour-levels","ASCAT,FACETS,JaBbA v0,JaBbA v1,TITAN,sequenza",
                "--colour-values","#F8766D,#B79F00,#00BA38,#00BFC4,#619CFF,#F564E3",
                "--xmin","recall.lower","--xmax","recall.upper","--ymin","precision.lower","--ymax","precision.upper",
                "--x-limits","0,1","--y-limits","0,1"]
    if panel == "p129-1c":
        return ["--geom","point","--x","x","--y","y"]
    if panel == "p129-1c-smooth":
        return ["--geom","smooth","--smooth-method","lm","--x","x","--y","y"]
    if panel == "p129-2b":
        return ["--geom","line","--x","x","--y","y","--colour","series","--colour-levels","loose,random","--colour-values","#F8766D,#00BFC4",
                "--x-limits","-25,25","--y-limits","0,3"]
    return ["--geom","line","--x","x","--y","y","--colour","series","--facet","facet","--colour-levels","normal,tumor","--colour-values","#F8766D,#00BFC4"]


def colour(value):
    aliases = {"white":"#FFFFFF", "black":"#000000"}
    value = aliases.get(value.lower(), value.lstrip().upper())
    if len(value) != 7 or value[0] != "#":
        raise ValueError(f"Unexpected colour {value}")
    return tuple(int(value[i:i+2], 16) for i in (1,3,5))


def compare(panel, out, direct):
    kind = {"p064-2a":"tile", "p129-1b":"point", "p129-1c":"point", "p129-1c-smooth":"smooth",
            "p129-2b":"line", "p129-2c":"line"}[panel]
    source = "p129-1c" if kind == "smooth" else panel
    benchmark = table(direct / f"{source}-{kind}.tsv")
    actual = table(out / "layer.tsv")
    if len(actual) != len(benchmark) or not actual:
        raise ValueError(f"{panel} reference/observation size mismatch")
    # Order discrete panels and series, then physical coordinates. Identical duplicate
    # observed points keep their multiplicity. Their original sheet has no sample IDs.
    use_colour = panel in ("p129-1b","p129-2b","p129-2c")
    def key(r):
        return (int(r["PANEL"]), colour(r["colour"]) if use_colour else (),
                float(r["x"]), float(r["y"]))
    benchmark.sort(key=key)
    actual.sort(key=key)
    numeric = ["x","y"]
    if kind == "tile":
        numeric += ["xmin","xmax","ymin","ymax"]
    if kind == "smooth":
        numeric += ["ymin","ymax","se"]
    errors = {k:0. for k in numeric}
    channel_delta = 0
    nonidentical_fills = 0
    for a,b in zip(actual,benchmark):
        if int(a["PANEL"]) != int(b["PANEL"]) or (use_colour and colour(a["colour"]) != colour(b["colour"])):
            raise ValueError(f"{panel} group/facet mapping changed")
        for k in numeric:
            value = abs(float(a[k])-float(b[k]))
            if not math.isfinite(value) or value > 1e-10:
                raise ValueError(f"{panel} {k} {a[k]} differs from {b[k]}")
            errors[k] = max(errors[k], value)
        if kind == "tile":
            if colour(a["colour"]) != colour(b["colour"]):
                raise ValueError("Tile border differs")
            delta = max(abs(x-y) for x,y in zip(colour(a["fill"]),colour(b["fill"])))
            channel_delta = max(channel_delta, delta)
            nonidentical_fills += delta != 0
            if delta > 1:
                raise ValueError("Tile gradient differs by more than one 8-bit channel level")
    result = {"rows":len(actual),"panels":len({r["PANEL"] for r in actual}),
              "max_abs":errors,"layer_sha256":digest(out/"layer.tsv")}
    if use_colour:
        result["colour_and_panel_assignments_equal"] = True
    if kind == "tile":
        result.update(nonidentical_fills=nonidentical_fills, max_8bit_fill_difference=channel_delta,
                      all_borders_equal=True)
    if panel == "p129-1b":
        # The author draws capped IQR bars. Both generalized point adapters expose
        # each bar's central interval as a segment, one per method and axis.
        for i,(axis,label) in enumerate((("x","horizontal"),("y","vertical")),2):
            bars = table(direct / f"p129-1b-{label}.tsv")
            seg = table(out/f"layer-{i}.tsv")
            if seg and "colour" not in seg[0]:
                row_colours = {r["input_row"]:r["colour"] for r in actual}
                for r in seg:
                    r["colour"] = row_colours[r["input_row"]]
            bars.sort(key=lambda r: colour(r["colour"]))
            seg.sort(key=lambda r: colour(r["colour"]))
            maximum = 0.
            if len(seg) != 6:
                raise ValueError("Expected six intervals")
            other = "y" if axis == "x" else "x"
            for a,b in zip(seg,bars):
                if colour(a["colour"]) != colour(b["colour"]):
                    raise ValueError("Interval labels changed")
                for field,expected in ((axis,axis+"min"),(axis+"end",axis+"max"),(other,other),(other+"end",other)):
                    maximum = max(maximum,abs(float(a[field])-float(b[expected])))
            if maximum > 1e-10:
                raise ValueError(f"{axis} interval mismatch {maximum}")
            result[label+"_intervals"] = {"count":len(seg),"max_abs":maximum}
    image = out / "figure.png"
    if image.read_bytes()[:8] != bytes.fromhex("89504e470d0a1a0a"):
        raise ValueError("Figure PNG missing")
    return result


def raw_counts(stage, source_receipt):
    original = table(stage/"p129-1c.tsv")
    target = stage/"p129-1c-raw-counts.tsv"
    transformed_errors = []
    xs, ys = [], []
    for row in original:
        x, y = 2*int(row["junctions"]), int(row["loose"])
        xs.append(x)
        ys.append(y)
        transformed_errors += [abs(math.log1p(x)-float(row["x"])), abs(math.log1p(y)-float(row["y"]))]
    if min(xs+ys) < 0 or len(xs) != 1015 or max(transformed_errors) > 1e-12:
        raise ValueError("Unexpected observed counts or earlier log coordinates")
    data = "junction_breakends\tloose_ends\n" + "".join(f"{x}\t{y}\n" for x,y in zip(xs,ys))
    expected = data.encode()
    if target.exists():
        if target.read_bytes() != expected:
            raise ValueError("A different raw figure input already exists")
    else:
        with target.open("xb") as out:
            out.write(expected)
    return target, {"columns":["junction_breakends","loose_ends"],"source_workbook_rows":len(xs),
                    "first_qualification_sha256":digest(source_receipt),"raw_tsv_sha256":digest(target),
                    "x_zero":xs.count(0),"y_zero":ys.count(0),"x_positive":sum(x>0 for x in xs),
                    "y_positive":sum(y>0 for y in ys),"x_negative":0,"y_negative":0,
                    "x_range":[min(xs),max(xs)],"y_range":[min(ys),max(ys)],
                    "max_abs_log1p_vs_saved_coordinates":max(transformed_errors)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("stage","jar","rscript342","library342","rscript403","out"):
        p.add_argument(name,type=Path)
    p.add_argument("--resume", action="store_true", help="Recheck complete runs made with the same JAR.")
    p.add_argument("--first-qualification",type=Path,help="Recheck the historical study inputs and send untransformed Fig 1c counts to the new CLI.")
    a = p.parse_args()
    stage = a.stage.resolve()
    a.out.mkdir(exist_ok=a.resume)
    prepared = json.loads((stage/"prepared.json").read_bytes())
    receipt = {"status":"PASS","jar_sha256":digest(a.jar),"preparation":prepared,
               "harmonized_tsv_sha256":{n:digest(stage/(n+".tsv")) for n in PANELS},"releases":{}}
    raw = None
    if a.first_qualification:
        old = json.loads(a.first_qualification.read_bytes())
        if old["harmonized_tsv_sha256"] != receipt["harmonized_tsv_sha256"] or old["preparation"] != prepared:
            raise ValueError("The prepared study inputs differ from the first qualification")
        raw,receipt["raw_log1p"] = raw_counts(stage,a.first_qualification)
        receipt["previous_jar_sha256"] = old["jar_sha256"]
    owner = a.out/"jar.sha256"
    if owner.exists() and owner.read_text().strip() != receipt["jar_sha256"]:
        raise ValueError("Resume directory has a different JAR")
    owner.write_text(receipt["jar_sha256"]+"\n")
    for version,suffix,rscript in [("3.4.2","342",a.rscript342),("4.0.3","403",a.rscript403)]:
        direct = stage/("direct-"+suffix)
        group = {"runtime":table(direct/"runtime.tsv")[0]}
        receipt["releases"][version] = group
        for engine in ("render","render-original"):
            results = {}
            group[engine] = results
            panels = PANELS + (("p129-1c-smooth",) if engine == "render-original" else ())
            for panel in panels:
                folder = a.out / (suffix+"-"+engine+"-"+panel)
                infile = stage / (("p129-1c" if panel.endswith("-smooth") else panel)+".tsv")
                if raw is not None and panel.startswith("p129-1c"):
                    infile = raw
                cmd = ["java","-Xmx1g","-jar",str(a.jar),"ggplot2",engine,"--input",str(infile)]
                options = flags(panel,prepared)
                if raw is not None and panel.startswith("p129-1c"):
                    options[options.index("--x")+1] = "junction_breakends"
                    options[options.index("--y")+1] = "loose_ends"
                    options += ["--x-transform","log1p","--y-transform","log1p"]
                cmd += options + ["--out",str(folder)]
                if engine == "render":
                    cmd += ["--stat-version",version]
                else:
                    cmd += ["--require-version",version,"--rscript",str(rscript)]
                    if version == "3.4.2":
                        cmd += ["--library",str(a.library342)]
                if not a.resume or not (folder/"figure.png").is_file():
                    with (a.out/(folder.name+".log")).open("w") as log:
                        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True,
                                       env={**os.environ, "LC_ALL":"C"})
                results[panel] = compare(panel, folder, direct)
                results[panel]["mapping_options"] = options
    output_name = "STUDY-FIGURES-FINAL.json" if raw is not None else "STUDY-FIGURES.json"
    (a.out/output_name).write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")

if __name__ == "__main__":
    main()
